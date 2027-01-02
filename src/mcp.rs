//! MCP over stdio, tools only. Serves both the stateless 2026-07-28 protocol, where every request
//! carries its version in `_meta`, and older clients that open with `initialize`.
use crate::{args, tools};
use serde_json::{Value, json};
use std::collections::HashMap;
use std::io::{BufRead, Read, Write};
use std::sync::{Arc, Condvar, Mutex};
use std::time::Duration;

const MODERN: &str = "2026-07-28";
const LEGACY: [&str; 4] = ["2025-11-25", "2025-06-18", "2025-03-26", "2024-11-05"];
const VERSION_KEY: &str = "io.modelcontextprotocol/protocolVersion";
const CAPS_KEY: &str = "io.modelcontextprotocol/clientCapabilities";

/// The largest message taken, bytes. Parsed it takes some 20 times as much memory.
const MOST: usize = 32_000_000;
/// The most calls at once.
const CALLS: usize = 100;

struct RpcError(i64, String, Option<Value>);

fn err(code: i64, msg: impl Into<String>) -> RpcError {
    RpcError(code, msg.into(), None)
}

fn server_info() -> Value {
    json!({"name": "yaems", "version": env!("CARGO_PKG_VERSION")})
}

/// Is this a stateless-era request? Checks the fields that era requires.
fn modern(params: &Value) -> Result<bool, RpcError> {
    let meta = &params["_meta"];
    let Some(v) = meta.get(VERSION_KEY) else { return Ok(false) };
    if v != MODERN {
        return Err(RpcError(-32022, "Unsupported protocol version".into(), Some(json!({"supported": [MODERN], "requested": v}))));
    }
    if !meta.get(CAPS_KEY).is_some_and(Value::is_object) {
        return Err(err(-32602, format!("_meta must include {CAPS_KEY}")));
    }
    Ok(true)
}

fn initialize(params: &Value) -> Value {
    let asked = params["protocolVersion"].as_str().unwrap_or("");
    let version = LEGACY.iter().find(|v| **v == asked).unwrap_or(&LEGACY[0]);
    json!({"protocolVersion": version, "capabilities": {"tools": {}}, "serverInfo": server_info(), "instructions": tools::instructions()})
}

/// `twice` is a name the message gives twice in one object, if any.
fn dispatch(method: &str, params: &Value, twice: Option<&str>, initialized: bool, stop: tools::Stop) -> Result<Value, RpcError> {
    let modern = modern(params)?;
    match method {
        "initialize" => return Ok(initialize(params)),
        "ping" => return Ok(json!({})),
        _ if !modern && !initialized => {
            return Err(err(-32602, format!("send initialize first, or include {VERSION_KEY} ({MODERN}) and {CAPS_KEY} in _meta")));
        }
        _ => {}
    }
    let mut result = match method {
        "server/discover" => json!({
            "supportedVersions": [MODERN], "capabilities": {"tools": {}}, "instructions": tools::instructions(),
            "_meta": {"io.modelcontextprotocol/serverInfo": server_info()}
        }),
        "tools/list" => json!({"tools": tools::list()}),
        "tools/call" => {
            let name = params["name"].as_str().ok_or_else(|| err(-32602, "name must be a string"))?;
            let empty = json!({});
            let given = params.get("arguments").unwrap_or(&empty);
            let out = if let Some(k) = twice { Some(Err(args::again(k))) } else { std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| tools::call(name, given, stop))).unwrap_or_else(|_| Some(Err("internal error, a fault of this program; `yaems report <design>` writes a file that shows it, and a simpler layout may get around it".into()))) };
            let out = out.ok_or_else(|| err(-32602, format!("Unknown tool: {name}")))?;
            let bad = out.is_err();
            json!({"content": [{"type": "text", "text": out.unwrap_or_else(|e| e)}], "isError": bad})
        }
        _ => return Err(err(-32601, format!("Method not found: {method}"))),
    };
    if modern {
        result["resultType"] = "complete".into();
        if method != "tools/call" {
            result["ttlMs"] = 3_600_000.into();
            result["cacheScope"] = "public".into();
        }
    }
    Ok(result)
}

fn send(v: &Value) {
    let mut out = std::io::stdout().lock();
    let _ = writeln!(out, "{v}").and_then(|_| out.flush());
}

fn reply(id: Value, r: Result<Value, RpcError>) {
    send(&match r {
        Ok(result) => json!({"jsonrpc": "2.0", "id": id, "result": result}),
        Err(RpcError(code, message, data)) => {
            let mut e = json!({"code": code, "message": message});
            if let Some(d) = data {
                e["data"] = d;
            }
            json!({"jsonrpc": "2.0", "id": id, "error": e})
        }
    });
}

#[derive(Default)]
struct Active {
    /// Request id -> cancelled.
    jobs: Mutex<HashMap<String, bool>>,
    done: Condvar,
}

pub fn serve() {
    std::thread::spawn(crate::store::tidy);
    let active = Arc::new(Active::default());
    let mut initialized = false;
    let mut input = std::io::stdin().lock();
    let mut line = Vec::new();
    loop {
        line.clear();
        match input.by_ref().take(MOST as u64).read_until(b'\n', &mut line) {
            Ok(0) | Err(_) => break,
            Ok(MOST) if line.last() != Some(&b'\n') => {
                // Drop the rest, piece by piece.
                loop {
                    line.clear();
                    match input.by_ref().take(1 << 16).read_until(b'\n', &mut line) {
                        Ok(n) if n > 0 && line.last() != Some(&b'\n') => {}
                        _ => break,
                    }
                }
                reply(Value::Null, Err(err(-32600, format!("message over {} MB; save a large design as a file and give its path", MOST / 1_000_000))));
                continue;
            }
            Ok(_) if line.iter().all(u8::is_ascii_whitespace) => continue,
            Ok(_) => {}
        }
        let Ok((msg, twice)) = args::parse(&line) else {
            reply(Value::Null, Err(err(-32700, "Parse error")));
            continue;
        };
        // Clients of 2025-03-26 may send several at once. Each gets its answer when it is done.
        let list = match msg {
            Value::Array(l) if !l.is_empty() => l,
            m => vec![m],
        };
        for msg in list {
            let params = msg.get("params").cloned().unwrap_or_else(|| json!({}));
            let id = msg.get("id").filter(|i| i.is_string() || i.is_number()).cloned();
            match (id, msg["method"].as_str().map(str::to_owned)) {
                (Some(id), Some(method)) if method == "tools/call" => {
                    let name = id.to_string();
                    let mut jobs = active.jobs.lock().unwrap();
                    if jobs.len() >= CALLS {
                        drop(jobs);
                        reply(id, Err(err(-32000, format!("more than {CALLS} calls at once; wait for some to finish"))));
                        continue;
                    }
                    jobs.insert(name.clone(), false);
                    drop(jobs);
                    let (all, again, twice) = (active.clone(), id.clone(), twice.clone());
                    let started = std::thread::Builder::new().spawn(move || {
                        let active = all;
                        let stop = || active.jobs.lock().unwrap().get(&id.to_string()) == Some(&true);
                        let r = dispatch(&method, &params, twice.as_deref(), initialized, &stop);
                        let mut jobs = active.jobs.lock().unwrap();
                        if jobs.remove(&id.to_string()) == Some(false) {
                            reply(id, r);
                        }
                        active.done.notify_all();
                        drop(jobs);
                        crate::store::tidy();
                    });
                    if let Err(e) = started {
                        active.jobs.lock().unwrap().remove(&name);
                        reply(again, Err(err(-32000, format!("cannot start another call: {e}; wait for some to finish"))));
                    }
                }
                (Some(id), Some(method)) => {
                    initialized |= method == "initialize";
                    reply(id, dispatch(&method, &params, twice.as_deref(), initialized, &|| false));
                }
                (None, Some(method)) if msg.get("id").is_none() => {
                    if method == "notifications/cancelled"
                        && let Some(c) = active.jobs.lock().unwrap().get_mut(&params["requestId"].to_string())
                    {
                        *c = true;
                    }
                }
                // Responses to requests we never sent.
                (_, None) if msg.get("result").is_some() || msg.get("error").is_some() => {}
                _ => reply(Value::Null, Err(err(-32600, "Invalid request"))),
            }
        }
    }
    // Input closed: let short work finish, abandon the rest. Whoever still listens hears of it.
    let jobs = active.jobs.lock().unwrap();
    let (mut jobs, _) = active.done.wait_timeout_while(jobs, Duration::from_secs(2), |j| !j.is_empty()).unwrap();
    for (id, _) in jobs.drain().filter(|j| !j.1) {
        reply(serde_json::from_str(&id).unwrap_or(Value::Null), Err(err(-32000, "stopped before it was done, as the input was closed; keep that open until the answer is there")));
    }
}
