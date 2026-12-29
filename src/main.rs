mod antenna;
#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
mod apple;
mod args;
mod bessel;
mod compute;
#[cfg(any(target_os = "linux", windows))]
mod cuda;
mod dc;
mod design;
mod expr;
mod factor;
mod far;
mod fill;
mod gpu;
mod green;
mod known;
mod line;
mod loops;
mod materials;
mod mcp;
mod mesh;
#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
mod metal;
mod mom;
mod near;
mod optimize;
#[cfg(target_os = "macos")]
mod pages;
mod report;
mod results;
mod sim;
mod product;
mod solve;
mod spare;
mod stack;
mod store;
mod tools;
mod wiring;

use std::io::Read;
use std::process::ExitCode;

const USAGE: &str = "yaems: RF simulation for PCBs, built for agents

  yaems mcp                 serve MCP over stdio
  yaems check design.json   validate a design (--json prints resolved geometry)
  yaems <tool> [args.json]  run line, simulate, optimize, query or dc; reads stdin without a file
  yaems simulate board.json the same with a bare design instead of arguments; also for dc
  yaems <tool> --help       what it does and which arguments it takes
  yaems format              the full guide to designs and arguments
  yaems report <design.json, d_... or r_...> \"what went wrong\"
                            write a file that lets others repeat a problem; sends nothing";

fn main() -> ExitCode {
    if let Err(e) = compute::limit() {
        eprintln!("{e}");
        return ExitCode::FAILURE;
    }
    let args: Vec<String> = std::env::args().skip(1).collect();
    let out = match args.iter().map(String::as_str).collect::<Vec<_>>()[..] {
        ["mcp"] => {
            mcp::serve();
            return ExitCode::SUCCESS;
        }
        [] | ["help" | "-h" | "--help"] => Ok(USAGE.into()),
        ["format"] => Ok(include_str!("../docs/FORMAT.md").trim_end().into()),
        ["version" | "-V" | "--version"] => Ok(format!("yaems {}, solver {}", env!("CARGO_PKG_VERSION"), tools::SOLVER)),
        [tool, "help" | "-h" | "--help"] => usage(tool),
        ["report", what] => report::report(what, ""),
        ["report", what, ref note @ ..] => report::report(what, &note.join(" ")),
        ["check", path, ref rest @ ..] => design::check(path, rest == ["--json"]),
        [tool, ref rest @ ..] if rest.len() < 2 => run_tool(tool, rest.first().copied()),
        _ => Err(USAGE.into()),
    };
    match out {
        Ok(s) => {
            println!("{s}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}

fn usage(name: &str) -> Result<String, String> {
    let all = tools::list();
    let Some(t) = all.as_array().unwrap().iter().find(|t| t["name"] == name) else { return Err(USAGE.into()) };
    let need = t["inputSchema"]["required"].as_array().cloned().unwrap_or_default();
    let mut out = format!("{}\n", t["description"].as_str().unwrap_or(""));
    for (k, v) in t["inputSchema"]["properties"].as_object().unwrap() {
        out += &format!("\n{k}{}: {}", if need.contains(&k.as_str().into()) { " (needed)" } else { "" }, v["description"].as_str().unwrap_or(""));
        if let Some(e) = v["enum"].as_array() {
            out += &format!(" [{}]", e.iter().filter_map(|x| x.as_str()).collect::<Vec<_>>().join(", "));
        }
    }
    Ok(out + "\n\nArguments come as one JSON object, in a file or on stdin. More from yaems format.")
}

fn run_tool(name: &str, path: Option<&str>) -> Result<String, String> {
    if !tools::list().as_array().unwrap().iter().any(|t| t["name"] == name) {
        return Err(USAGE.into());
    }
    let args = match path {
        // A bare design will do.
        Some(p) => match design::read(p)? {
            d if d.get("design").is_none() && d.get("copper").is_some() => serde_json::json!({"design": p}),
            args => args,
        },
        None => {
            let mut text = String::new();
            std::io::stdin().read_to_string(&mut text).map_err(|e| format!("stdin: {e}"))?;
            args::parse_once(&text).map_err(|e| format!("stdin: {e}"))?
        }
    };
    let out = tools::call(name, &args, &|| false).unwrap();
    store::tidy();
    if let Some(w) = store::lost() {
        eprintln!("{w}");
    }
    out
}
