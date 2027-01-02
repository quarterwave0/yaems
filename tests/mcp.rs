//! Drives the real binary over stdio in both protocol eras.
use serde_json::{Value, json};
use std::io::{BufRead, BufReader, Write};
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};

struct Server(Child, ChildStdin, BufReader<ChildStdout>);

impl Server {
    fn start() -> Self {
        let mut c = Command::new(env!("CARGO_BIN_EXE_yaems")).arg("mcp").env("YAEMS_CACHE", env!("CARGO_TARGET_TMPDIR")).stdin(Stdio::piped()).stdout(Stdio::piped()).spawn().unwrap();
        let (i, o) = (c.stdin.take().unwrap(), BufReader::new(c.stdout.take().unwrap()));
        Self(c, i, o)
    }
    fn raw(&mut self, s: &str) -> Value {
        writeln!(self.1, "{s}").unwrap();
        let mut l = String::new();
        self.2.read_line(&mut l).unwrap();
        serde_json::from_str(&l).unwrap()
    }
    fn ask(&mut self, method: &str, params: Value) -> Value {
        let r = self.raw(&json!({"jsonrpc": "2.0", "id": 7, "method": method, "params": params}).to_string());
        assert_eq!((&r["jsonrpc"], &r["id"]), (&json!("2.0"), &json!(7)));
        r
    }
}

fn meta() -> Value {
    json!({"io.modelcontextprotocol/protocolVersion": "2026-07-28", "io.modelcontextprotocol/clientCapabilities": {}})
}

fn line_args() -> Value {
    json!({"stackup": [{"copper":"top"},{"er":4.3,"tand":0.02,"h":0.2},{"copper":"gnd","plane":true}], "f_ghz": 2.4,
        "lines": [{"layer":"top","z0":50}, {"name":"usb","layer":"top","s":0.15,"zdiff":90,"len":20}]})
}

#[test]
fn legacy_client() {
    let mut s = Server::start();
    assert_eq!(s.ask("tools/list", json!({}))["error"]["code"], -32602);
    let r = s.ask("initialize", json!({"protocolVersion": "2025-06-18", "capabilities": {}, "clientInfo": {"name": "t", "version": "0"}}));
    assert_eq!(r["result"]["protocolVersion"], "2025-06-18");
    // Claude Code cuts it off at 2 KB. The command in it must be one that works;
    // on Windows a path may have slashes of both kinds.
    let guide = r["result"]["instructions"].as_str().unwrap();
    assert!(guide.len() < 2000 && guide.contains("tscircuit") && guide.replace('\\', "/").contains(&env!("CARGO_BIN_EXE_yaems").replace('\\', "/")) && !guide.contains('{'), "{guide}");
    assert_eq!(s.ask("ping", json!({}))["result"], json!({}));
    writeln!(s.1, "{}", json!({"jsonrpc": "2.0", "method": "notifications/initialized"})).unwrap();
    let r = s.ask("tools/list", json!({}));
    assert_eq!(r["result"]["tools"][0]["name"], "line");
    assert!(r["result"].get("resultType").is_none());
    let r = s.ask("tools/call", json!({"name": "line", "arguments": line_args()}));
    let text = r["result"]["content"][0]["text"].as_str().unwrap().to_owned();
    assert!(text.contains("Z0 50.0") && text.contains("Zdiff 90.0"), "{text}");
    // The handle stands in for the stackup.
    let handle = text.split([' ', ',']).nth(1).unwrap();
    let mut again = line_args();
    again["stackup"] = handle.into();
    assert_eq!(s.ask("tools/call", json!({"name": "line", "arguments": again}))["result"]["content"][0]["text"], text);
    let r = s.ask("tools/call", json!({"name": "line", "arguments": {"stackup": "s_00000000", "f_ghz": 1, "lines": []}}));
    assert_eq!(r["result"]["isError"], true);
    assert_eq!(s.ask("tools/call", json!({"name": "nope"}))["error"]["code"], -32602);
    assert_eq!(s.ask("nope", json!({}))["error"]["code"], -32601);
    assert_eq!(s.raw("{oops")["error"]["code"], -32700);
    drop(s.1);
    assert!(s.0.wait().unwrap().success());
}

#[test]
fn stateless_client() {
    let mut s = Server::start();
    let r = s.ask("server/discover", json!({"_meta": meta()}));
    assert_eq!(r["result"]["supportedVersions"], json!(["2026-07-28"]));
    for method in ["server/discover", "tools/list"] {
        let r = s.ask(method, json!({"_meta": meta()}));
        assert_eq!(r["result"]["resultType"], "complete");
        assert!(r["result"]["ttlMs"].is_number() && r["result"]["cacheScope"] == "public");
    }
    let r = s.ask("tools/call", json!({"_meta": meta(), "name": "line", "arguments": line_args()}));
    assert_eq!((&r["result"]["resultType"], &r["result"]["isError"]), (&json!("complete"), &json!(false)));
    let mut m = meta();
    m["io.modelcontextprotocol/protocolVersion"] = "2030-01-01".into();
    let r = s.ask("tools/list", json!({"_meta": m}));
    assert_eq!((&r["error"]["code"], &r["error"]["data"]["supported"]), (&json!(-32022), &json!(["2026-07-28"])));
    let mut m = meta();
    m.as_object_mut().unwrap().remove("io.modelcontextprotocol/clientCapabilities");
    assert_eq!(s.ask("tools/list", json!({"_meta": m}))["error"]["code"], -32602);
}

#[test]
fn simulate_then_iterate_by_handle() {
    let mut s = Server::start();
    s.ask("initialize", json!({"protocolVersion": "2025-11-25", "capabilities": {}, "clientInfo": {"name": "t", "version": "0"}}));
    let mut call = |name: &str, args: Value| {
        let r = s.ask("tools/call", json!({"name": name, "arguments": args}));
        (r["result"]["content"][0]["text"].as_str().unwrap().to_owned(), r["result"]["isError"] == true)
    };
    let word = |t: &str, p: &str| t.split(|c: char| !c.is_alphanumeric() && c != '_').find(|w| w.starts_with(p)).unwrap().to_owned();
    let design = json!({"params": {"w": 1.5, "L": 20}, "stackup": [{"copper":"top"},{"er":4.3,"tand":0.02,"h":0.8},{"copper":"gnd","plane":true}],
        "copper": [{"layer":"top","path":[[0,0],["L",0]],"width":"w"}],
        "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":["L",0],"layer":"top","ref":"gnd"}], "sweep": {"from_ghz":1,"to_ghz":3}});
    let goals = json!([{"s":"S11","max_db":-20}, {"s":"S21","min_db":-0.5}]);
    let (t, bad) = call("simulate", json!({"design": design, "goals": goals}));
    assert!(!bad && t.contains("goals: 2/2 pass") && t.contains("w=1.5"), "{t}");
    let (d, r) = (word(&t, "d_"), word(&t, "r_"));
    // Goals stay with the handle; expressions see the old value.
    let (t, bad) = call("simulate", json!({"design": d, "set": {"w": "w*3"}}));
    assert!(!bad && t.contains("w=4.5") && t.contains("S11 1-3 GHz <= -20 dB: FAIL"), "{t}");
    let (t, _) = call("simulate", json!({"design": d, "set": [{"w": 1.4}, {"w": 1.6}, {"x": 1}]}));
    assert!(t.lines().filter(|l| l.contains("2/2 pass")).count() == 2 && t.contains("no param"), "{t}");
    let (t, _) = call("query", json!({"result": r, "at_ghz": [2], "s": ["S21", "S11"], "format": "db_deg"}));
    assert_eq!(t.lines().count(), 2, "{t}");
    let file = format!("{}/line.s2p", env!("CARGO_TARGET_TMPDIR"));
    let (t, bad) = call("query", json!({"result": r, "export": file}));
    assert!(!bad && std::fs::read_to_string(&file).unwrap().lines().count() == 404, "{t}");
    assert!(call("query", json!({"result": r, "at_ghz": [9]})).1);
}

/// A loop far too small for its frequency: nearly all is reflected, yet it is an antenna.
#[test]
fn badly_matched_antenna_keeps_its_pattern() {
    let mut s = Server::start();
    s.ask("initialize", json!({"protocolVersion": "2025-11-25", "capabilities": {}, "clientInfo": {"name": "t", "version": "0"}}));
    let mut call = |name: &str, args: Value| s.ask("tools/call", json!({"name": name, "arguments": args}))["result"]["content"][0]["text"].as_str().unwrap().to_owned();
    let handle = |t: &str| t.split([' ', ',']).nth(1).unwrap().to_owned();
    let line = json!({"stackup": [{"copper":"top"},{"er":4.3,"tand":0.02,"h":0.8},{"copper":"gnd","plane":true}], "copper": [{"layer":"top","path":[[0,0],[20,0]],"width":1.5}],
        "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[20,0],"layer":"top","ref":"gnd"}]});
    let t = call("simulate", json!({"design": line, "from_ghz": 0.1, "to_ghz": 3, "fidelity": "sketch"}));
    assert!(!t.contains("antenna") && t.contains("(w 1.5 mm)"), "{t}");
    let ring = json!({"stackup": [{"copper":"top"},{"er":4.3,"tand":0.02,"h":1}], "copper": [{"layer":"top","path":[[-0.5,-20],[-20,-20],[-20,20],[20,20],[20,-20],[0.5,-20]],"width":1}],
        "ports": [{"id":1,"at":[-0.5,-20],"layer":"top","to":[0.5,-20]}]});
    let t = call("simulate", json!({"design": ring, "from_ghz": 0.4, "to_ghz": 0.46, "goals": [{"s":"Gain1","min_db":0}]}));
    assert!(t.contains("antenna port 1 at 0.46 GHz") && !t.contains("-100"), "{t}");

    // Two patches driven together: the same port twice is refused, and no more goes out than in.
    let two = json!({"stackup": [{"copper":"top"},{"er":2.2,"tand":0.001,"h":1.6},{"copper":"gnd","plane":true}],
        "copper": [{"layer":"top","rect":[0,0,16.5,20]},{"layer":"top","rect":[30,0,46.5,20]}],
        "ports": [{"id":1,"at":[0,10],"layer":"top","ref":"gnd"},{"id":2,"at":[30,10],"layer":"top","ref":"gnd"}]});
    let r = handle(&call("simulate", json!({"design": two, "from_ghz": 5.5, "to_ghz": 6, "fidelity": "sketch"})));
    let t = call("query", json!({"result": r, "pattern": {"at_ghz": 5.8, "drive": [[1, 1, 0], [1, 1, 0]]}}));
    assert!(t.contains("lists port 1 again"), "{t}");
    let t = call("query", json!({"result": r, "pattern": {"at_ghz": 5.8, "drive": [[1, 1, 0], [2, 1, 0]]}}));
    let eff: f64 = t.split("Eff ").nth(1).unwrap().split('%').next().unwrap().parse().unwrap();
    assert!((80.0..100.0).contains(&eff) && !t.contains("warning"), "{t}");
}

/// Terminals stay with the design handle, which simulate takes too.
#[test]
fn voltage_drop_by_handle() {
    let mut s = Server::start();
    s.ask("initialize", json!({"protocolVersion": "2025-11-25", "capabilities": {}, "clientInfo": {"name": "t", "version": "0"}}));
    let mut call = |name: &str, args: Value| {
        let r = s.ask("tools/call", json!({"name": name, "arguments": args}));
        (r["result"]["content"][0]["text"].as_str().unwrap().to_owned(), r["result"]["isError"] == true)
    };
    let design = json!({"params": {"w": 1, "L": 30}, "stackup": [{"copper":"top"},{"er":4.3,"h":0.2},{"copper":"gnd","plane":true}], "copper": [{"layer":"top","path":[[0,0],["L",0]],"width":"w"}]});
    let terminals = json!([{"name":"IN","at":[0,0],"layer":"top","v":5,"size":[2,2]}, {"name":"OUT","at":["L",0],"layer":"top","a":2,"size":[2,2]}]);
    let (t, bad) = call("dc", json!({"design": design, "terminals": terminals}));
    assert!(!bad && t.contains("OUT 2 A: 4.9724 V, drop 27.6 mV"), "{t}");
    let handle = t.split([' ', ',']).nth(1).unwrap();
    let (t, bad) = call("dc", json!({"design": handle, "set": {"w": "w*2"}, "max_drop_mv": 10}));
    assert!(!bad && t.contains("w=2") && t.contains("drop 13.8 mV") && t.contains("FAIL, over at OUT by 3.79 mV"), "{t}");
    assert!(call("simulate", json!({"design": handle, "from_ghz": 1, "to_ghz": 2})).0.contains("port"));
}

/// The cache drops its oldest results, but no designs and nothing that is not its own.
#[test]
fn cache_stays_small() {
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("prune");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    // Dropping the pattern alone would do, but would leave a result without its own.
    let names = ["f_00000001.json", "r_00000001.json", "d_00000001.json", "notes.json", "r_00000002.json"];
    for (n, size) in names.into_iter().zip([900_000, 10_000, 400_000, 400_000, 400_000]) {
        std::fs::write(dir.join(n), vec![b' '; size]).unwrap();
        std::thread::sleep(std::time::Duration::from_millis(20));
    }
    let mut c = Command::new(env!("CARGO_BIN_EXE_yaems")).arg("mcp").env("YAEMS_CACHE", &dir).env("YAEMS_CACHE_MB", "1").stdin(Stdio::piped()).spawn().unwrap();
    let gone = |n: &str| !dir.join(n).exists();
    for _ in 0..200 {
        if gone(names[1]) {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(20));
    }
    c.kill().unwrap();
    c.wait().unwrap();
    assert_eq!(names.map(gone), [true, true, false, false, false]);
}

/// What docs/USING.md tells newcomers to try.
#[test]
fn examples_run_as_bare_designs() {
    let cache = format!("{}/examples", env!("CARGO_TARGET_TMPDIR"));
    let ask = |tool: &str, input: &str, stdin: bool| {
        let mut c = Command::new(env!("CARGO_BIN_EXE_yaems"));
        c.arg(tool).env("YAEMS_CACHE", &cache).stdin(Stdio::piped()).stdout(Stdio::piped());
        if !stdin {
            c.arg(input);
        }
        let mut c = c.spawn().unwrap();
        let mut i = c.stdin.take().unwrap();
        if stdin {
            i.write_all(input.as_bytes()).unwrap();
        }
        drop(i);
        let out = c.wait_with_output().unwrap();
        assert!(out.status.success(), "{tool} {input}");
        String::from_utf8(out.stdout).unwrap()
    };
    assert!(ask("simulate", "examples/patch.json", false).contains("goals: 1/2 pass"));
    assert!(ask("simulate", "examples/hairpin.json", false).contains("goals: 2/4 pass"));
    assert!(ask("dc", "examples/rail.json", false).contains("FAIL"));
    let r = ask("optimize", r#"{"design":"examples/patch.json","vary":["L","inset"]}"#, true);
    assert!(r.contains("goals: 2/2 pass"), "{r}");
    // The way out: the tuned design as a file, which runs like any other.
    let id = r.split("design ").nth(1).unwrap().split([' ', '\n']).next().unwrap();
    let file = format!("{cache}/tuned.json");
    ask("query", &json!({"result": id, "export": file}).to_string(), true);
    assert!(std::fs::read_to_string(&file).unwrap().contains("\n  \"stackup\": [\n    {"));
    assert!(ask("simulate", &file, false).contains("goals: 2/2 pass"));
    assert!(ask("format", "", true).contains("**stackup**") && ask("optimize", "--help", false).contains("vary (needed)"));
}

/// The server outlives what it cannot take, and says so.
#[test]
fn sizes_have_limits() {
    let mut s = Server::start();
    s.ask("initialize", json!({"protocolVersion": "2025-11-25", "capabilities": {}, "clientInfo": {"name": "t", "version": "0"}}));
    let r = s.raw(&format!("{{\"id\": 1, \"x\": \"{}\"}}", " ".repeat(33_000_000)));
    assert!(r["error"]["message"].as_str().unwrap().starts_with("message over 32 MB"), "{r}");
    let mut text = |name: &str, args: Value| {
        let r = s.ask("tools/call", json!({"name": name, "arguments": args}));
        r["result"]["content"][0]["text"].as_str().unwrap().to_owned()
    };
    let line = json!({"stackup": line_args()["stackup"], "copper": [{"layer":"top","path":[[0,0],[9,0]],"width":0.4}],
        "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[9,0],"layer":"top","ref":"gnd"}], "sweep": {"from_ghz":1,"to_ghz":2}});
    // JSON within a string is taken as meant.
    let out = text("simulate", json!({"design": line.to_string(), "fidelity": "sketch"}));
    assert!(out.starts_with("result r_"), "{out}");
    let id = &out[7..17];
    for (args, want) in [
        (json!({"result": id, "s": vec!["S11"; 100], "at_ghz": vec![1.5; 100]}), "a table of 10000 values is too long"),
        (json!({"result": id, "points": 100_000_000, "export": "/nowhere/x"}), "a file of 100000000 points for 2 ports would be too large"),
        (json!({"result": id, "points": 500, "format": "db"}), "a table has at most 101 points"),
    ] {
        let out = text("query", args);
        assert!(out.starts_with(want), "{out}");
    }
    // One entry of a design may stand for very many.
    for (key, entry, want) in [
        ("vias", json!([{"along":[[-9000,9],[9000,9]],"pitch":1.0,"drill":0.1},{"along":[[-9000,8],[9000,8]],"pitch":1.0,"drill":0.1}]), "too many vias"),
        ("copper", json!([{"layer":vec!["top"; 9999],"circle":[0,0,1]}]), "twice"),
        ("copper", Value::Array((0..300).map(|i| json!({"layer":"top","net":format!("N{i}"),"circle":[0,0,1]})).collect()), " more errors"),
    ] {
        let mut d = line.clone();
        d[key] = entry;
        let out = text("simulate", json!({"design": d}));
        assert!(out.contains(want) && out.len() < 3000, "{out}");
    }
}

#[test]
fn many_calls_at_once() {
    let mut s = Server::start();
    s.ask("initialize", json!({"protocolVersion": "2025-11-25", "capabilities": {}, "clientInfo": {"name": "t", "version": "0"}}));
    for i in 0..300 {
        writeln!(s.1, "{}", json!({"jsonrpc": "2.0", "id": i, "method": "tools/call", "params": {"name": "line", "arguments": line_args()}})).unwrap();
    }
    let mut done = 0;
    for _ in 0..300 {
        let mut l = String::new();
        s.2.read_line(&mut l).unwrap();
        let r: Value = serde_json::from_str(&l).unwrap();
        done += usize::from(r["result"]["isError"] == false);
        assert!(r["result"]["isError"] == false || r["error"]["code"] == -32000, "{r}");
    }
    assert!(done >= 100, "{done}");
}

/// Input that cannot mean what it says is refused, with what to write instead.
#[test]
fn nonsense_is_refused() {
    let mut s = Server::start();
    s.ask("initialize", json!({"protocolVersion": "2025-11-25", "capabilities": {}, "clientInfo": {"name": "t", "version": "0"}}));
    let line = json!({"stackup": [{"copper":"top"},{"er":4.3,"tand":0.02,"h":0.8,"at_ghz":1},{"copper":"gnd","plane":true}], "copper": [{"layer":"top","path":[[0,0],[9,0]],"width":1.5}],
        "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[9,0],"layer":"top","ref":"gnd"}], "sweep": {"from_ghz":1,"to_ghz":2}});
    let mut text = |name: &str, args: Value| {
        let r = s.ask("tools/call", json!({"name": name, "arguments": args}));
        r["result"]["content"][0]["text"].as_str().unwrap().to_owned()
    };
    let goal = |g: Value| json!({"design": line, "fidelity": "sketch", "goals": [g]});
    for (g, want) in [
        (json!({"s":"S11","max_db":10}), "goal S11: max_db 10 is always met, as S-parameters are 0 dB at most; write -10"),
        (json!({"s":"S11","max_db":0}), "write a negative number"),
        (json!({"s":"S21","min_db":1}), "min_db 1 is never met"),
        (json!({"s":"Eff1","min_pct":0.5}), "min_pct is 0.5, but goes from 1 to 100; write half as 50"),
        (json!({"s":"S21","min_pct":50}), "goal S21: give max_db or min_db"),
    ] {
        let t = text("simulate", goal(g));
        assert!(t.contains(want), "{t}");
    }
    let t = text("optimize", json!({"design": {"params": {"w": 1.5}, "stackup": line["stackup"], "copper": [{"layer":"top","path":[[0,0],[9,0]],"width":"w"}], "ports": line["ports"], "sweep": line["sweep"]},
        "vary": ["w"], "goals": [{"s":"S11","from_ghz":1.5,"to_ghz":3,"max_db":-10}]}));
    assert!(t.contains("goal S11 reaches outside the band, 1 to 2 GHz"), "{t}");
    let mut hz = line.clone();
    hz["stackup"][1]["at_ghz"] = json!(1000);
    assert!(text("simulate", json!({"design": hz})).contains("stackup[1].at_ghz is 1000, but must be 0.000001 to 200"));
    let mut wide = line.clone();
    (wide["copper"][0]["width"], wide["copper"][0]["path"]) = (json!(400), json!([[0,0],[2,0]]));
    wide["ports"][1]["at"] = json!([2, 0]);
    wide["sweep"]["to_ghz"] = json!(20);
    let t = text("simulate", json!({"design": wide, "max_s": 5}));
    assert!(t.contains("too large"), "{t}");
    // Handles in the wrong place.
    let r = text("simulate", json!({"design": line, "fidelity": "sketch"}));
    let (r, d) = (r[7..17].to_owned(), r.split("design ").nth(1).unwrap()[..10].to_owned());
    assert!(text("simulate", json!({"design": r})).contains("is the handle of a result"));
    assert!(text("line", json!({"stackup": d, "f_ghz": 2, "lines": [{"layer":"top","z0":50}]})).contains("line 1:"));
    assert!(text("query", json!({"result": "r_00000000"})).contains("simulate the design again"));
    assert!(text("query", json!({"result": r, "at_ghz": [1.5], "points": 5})).contains("were ignored"));
    // One of two lists of the same name would be lost.
    let twice = r#"{"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"simulate","arguments":{"design":{"vias":[1],"vias":[]}}}}"#;
    let t = s.raw(twice);
    assert!(t["id"] == 3 && t["result"]["isError"] == true && t["result"]["content"][0]["text"].as_str().unwrap().starts_with("\"vias\" is given twice"), "{t}");
    // Several requests in one message, as in 2025-03-26.
    let first = s.raw(r#"[{"jsonrpc":"2.0","id":1,"method":"ping"},{"jsonrpc":"2.0","id":2,"method":"ping"}]"#);
    let mut second = String::new();
    s.2.read_line(&mut second).unwrap();
    assert!(first["id"] == 1 && second.contains("\"id\":2"), "{first} {second}");
}

/// Mistakes on the command line get an answer that names them, and none is taken for something else.
#[test]
fn the_command_line_says_what_is_wrong() {
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("shell");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("sub")).unwrap();
    let run = |args: &[&str], input: &str| {
        let mut c = Command::new(env!("CARGO_BIN_EXE_yaems")).args(args).env("YAEMS_CACHE", dir.join("cache")).current_dir(&dir).stdin(Stdio::piped()).stdout(Stdio::piped()).stderr(Stdio::piped()).spawn().unwrap();
        // It may end without reading this.
        let _ = c.stdin.take().unwrap().write_all(input.as_bytes());
        let o = c.wait_with_output().unwrap();
        (o.status.success(), String::from_utf8(o.stdout).unwrap(), String::from_utf8(o.stderr).unwrap())
    };
    for (args, want) in [
        (&["simulat", "a.json"][..], "unknown command \"simulat\""),
        (&["simulate", "--fast"], "unknown option --fast"),
        (&["simulate", "a.json", "b.json"], "what is \"b.json\""),
        (&["check"], "name a design file"),
        (&["check", "a.json", "--jsn"], "unknown option --jsn"),
        (&["simulate"], "no arguments"),
        (&["mcp", "now"], "takes no \"now\""),
        (&["simulate", "nothing.json"], "shell"),
    ] {
        let (ok, _, e) = run(args, "");
        assert!(!ok && e.contains(want), "{args:?}: {e}");
    }
    for args in [&["check", "--help"][..], &["mcp", "--help"], &["help", "query"], &["simulate", "--help"], &["version"]] {
        let (ok, o, e) = run(args, "");
        assert!(ok && !o.is_empty() && e.is_empty(), "{args:?}: {e}");
    }
    let d = json!({"params": {"L": 9}, "stackup": [{"copper":"top"},{"er":4.3,"h":0.8},{"copper":"gnd","plane":true}], "copper": [{"layer":"top","net":"A","path":[[0,0],["L",0]],"width":1.5}],
        "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":["L",0],"layer":"top","ref":"gnd"}], "sweep": {"from_ghz":1,"to_ghz":2}, "goals": [{"s":"S11","max_db":-10}]});
    std::fs::write(dir.join("a.json"), d.to_string()).unwrap();
    // A bare design, from a file or stdin, and its result by handle.
    let (ok, o, e) = run(&["simulate", "-"], &d.to_string());
    assert!(ok && o.contains("goals: 1/1 pass"), "{o}{e}");
    let (r, id) = (o[7..17].to_owned(), o.split("design ").nth(1).unwrap()[..10].to_owned());
    assert!(run(&["query", &r], "").1.contains("S21"));
    // One with a mistake is still one, and `check` finds what a simulation would.
    let mut bad = d.clone();
    bad["coper"] = bad["copper"].take();
    assert!(run(&["simulate"], &bad.to_string()).2.contains("unknown field \"coper\""));
    let mut via = d.clone();
    via["vias"] = json!([{"at": [4, 0], "drill": 0.3}]);
    std::fs::write(dir.join("via.json"), via.to_string()).unwrap();
    let (ok, _, e) = run(&["check", "via.json"], "");
    assert!(!ok && e.contains("runs into plane"), "{e}");
    let (ok, o, _) = run(&["check", "a.json"], "");
    assert!(ok && o.contains("\nsimulation: "), "{o}");
    // What it lacks, goals out of its band, and arguments around a design with mistakes of their own.
    let look = |args: Value, want: &str| {
        std::fs::write(dir.join("c.json"), args.to_string()).unwrap();
        let (ok, o, e) = run(&["check", "c.json"], "");
        assert!((o + &e).contains(want) && ok == want.starts_with(' '), "{want}: {e}");
    };
    let with = |k: &str, v: Value| { let mut d = d.clone(); d[k] = v; d };
    look(with("ports", json!([])), " for lack of ports");
    look({ let mut d = d.clone(); d.as_object_mut().unwrap().remove("sweep"); d }, " for lack of a band");
    look(with("goals", json!([{"s":"S11","from_ghz":7,"to_ghz":8,"max_db":-10}])), " would not be checked: S11");
    look(json!({"design": "a.json", "set": {"L": 5}}), " unknowns");
    look(json!({"design": "a.json", "vary": ["L"]}), " already simulated");
    look(json!({"design": "a.json", "vary": ["Q"]}), "no param \"Q\"");
    look(json!({"design": "a.json", "golas": []}), "unknown field `golas`");
    look(json!({"design": "a.json", "goals": [{"s":"S99","max_db":-10}]}), "S99");
    let (ok, _, e) = run(&["simulate"], &with("ports", json!([])).to_string());
    assert!(!ok && e.contains("no ports"), "{e}");
    // The stackup beside the arguments comes before one in the current folder, for all commands alike, and is named.
    let layers = |h: f64| json!([{"copper":"top"},{"er":4.3,"h":h},{"copper":"gnd","plane":true}]).to_string();
    std::fs::write(dir.join("fab.json"), layers(0.2)).unwrap();
    std::fs::write(dir.join("sub/fab.json"), layers(0.8)).unwrap();
    let of = |args: Value, tool: &str| {
        std::fs::write(dir.join("sub/args.json"), args.to_string()).unwrap();
        let (ok, o, e) = run(&[tool, "sub/args.json"], "");
        assert!(ok && o.lines().any(|l| l.starts_with("stackup from ") && l.ends_with("fab.json") && l.contains("sub")), "{tool}: {o}{e}");
        o
    };
    let whole = json!({"design": with("stackup", json!("fab.json"))});
    of(whole.clone(), "check");
    assert!(of(whole, "simulate").contains(&r));
    of(with("stackup", json!("fab.json")), "simulate");
    of(json!({"stackup": "fab.json", "f_ghz": 2, "lines": [{"layer": "top", "w": 1.5}]}), "line");
    // Files: whole paths, a word when one is replaced, no hidden ones, and the band asked for.
    let query = |a: Value| run(&["query"], &a.to_string());
    let (ok, o, e) = query(json!({"result": r, "export": "x.s4p", "from_ghz": 1.5, "to_ghz": 2, "points": 3}));
    let text = std::fs::read_to_string(dir.join("x.s2p")).unwrap();
    assert!(ok && o.contains("wrote ") && o.contains("shell") && text.lines().filter(|l| !l.starts_with(['!', '#'])).map(|l| l.split(' ').next().unwrap()).eq(["1500000000", "1750000000", "2000000000"]), "{o}{e}{text}");
    assert!(query(json!({"result": r, "export": "x"})).1.contains("replaced "));
    for bad in ["sub/", "", "sub"] {
        let a = json!({"result": id, "export": if bad == "sub" { "sub/.json/".into() } else { format!("{bad}.json/") }});
        assert!(!query(a).0);
        assert!(bad == "sub" || !query(json!({"result": r, "export": bad})).0);
    }
    assert!(query(json!({"result": r, "export": "r.json"})).1.contains("export the design handle"));
    assert!(query(json!({"result": id, "export": "d.json"})).0 && std::fs::read_to_string(dir.join("d.json")).unwrap().contains("goals"));
}

/// A client that closes the input still learns that its call came to nothing.
#[test]
fn a_call_cut_off_gets_an_answer() {
    let mut s = Server::start();
    s.ask("initialize", json!({"protocolVersion": "2025-11-25", "capabilities": {}, "clientInfo": {"name": "t", "version": "0"}}));
    let long = json!({"design": "examples/hairpin.json", "vary": ["arm", "s12", "s23", "t"], "from_ghz": 0.5, "to_ghz": 11.3, "goals": [{"s":"S11","max_db":-60}], "max_s": 500});
    writeln!(s.1, "{}", json!({"jsonrpc": "2.0", "id": "x", "method": "tools/call", "params": {"name": "optimize", "arguments": long}})).unwrap();
    drop(s.1);
    let mut l = String::new();
    s.2.read_line(&mut l).unwrap();
    assert!(l.contains("\"id\":\"x\"") && l.contains("input was closed"), "{l}");
    assert!(s.0.wait().unwrap().success());
}

/// Limits someone set but that cannot be read must not be passed over, and reports keep each other.
#[test]
fn settings_and_reports() {
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("reports");
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let run = |args: &[&str], var: (&str, &str)| {
        let o = Command::new(env!("CARGO_BIN_EXE_yaems")).args(args).env("YAEMS_CACHE", dir.join("cache")).env(var.0, var.1).current_dir(&dir).output().unwrap();
        (o.status.success(), String::from_utf8(o.stdout).unwrap() + &String::from_utf8(o.stderr).unwrap())
    };
    for (k, v) in [("YAEMS_MEMORY", "1GB"), ("YAEMS_THREADS", "two"), ("YAEMS_GPU", "maybe")] {
        let (ok, t) = run(&["version"], (k, v));
        assert!(!ok && t.starts_with(k), "{t}");
    }
    assert!([("YAEMS_MEMORY", "1.5"), ("YAEMS_THREADS", "2"), ("YAEMS_GPU", "false"), ("YAEMS_GPU", "")].iter().all(|v| run(&["version"], *v).0));
    let good = r#"{"stackup": [{"copper":"top"},{"er":4.3,"h":0.8},{"copper":"gnd","plane":true}], "copper": [{"layer":"top","path":[[0,0],[9,0]],"width":1.5}],
        "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"}], "goals": [{"s":"S11","max_db":-10}]}"#;
    let none = ("YAEMS_GPU", "0");
    std::fs::write(dir.join("a.json"), format!("\u{feff}{good}")).unwrap();
    assert!(run(&["check", "a.json"], none).0);
    assert!(run(&["report", "a.json", "one"], none).0 && run(&["report", "a.json", "two"], none).0);
    let notes = std::fs::read_dir(&dir).unwrap().filter(|f| f.as_ref().unwrap().file_name().to_str().unwrap().starts_with("yaems-report-")).count();
    assert_eq!(notes, 2);
    // What `check` passes, simulate and dc must not refuse for its goals, pairs or terminals.
    for (from, to, want) in [("-10", "10", "always met"), ("\"goals\"", "\"pairs\": [[1, 7]], \"goals\"", "port 7 does not exist"), ("\"goals\"", "\"dc\": {\"terminals\": [{\"layer\": \"top\"}]}, \"goals\"", "dc: ")] {
        std::fs::write(dir.join("b.json"), good.replace(from, to)).unwrap();
        let (ok, t) = run(&["check", "b.json"], none);
        assert!(!ok && t.contains(want), "{t}");
    }
}
