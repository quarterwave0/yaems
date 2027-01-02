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
mod import;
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
mod verdict;
mod wiring;

use std::io::{IsTerminal, Read, Write};
use std::process::ExitCode;

const USAGE: &str = "yaems: RF simulation for PCBs, built for agents

  yaems mcp                 serve MCP over stdio
  yaems check design.json   validate a design (--json prints resolved geometry)
  yaems <tool> [args.json]  run line, simulate, optimize, query or dc; reads stdin without a file
  yaems simulate board.json the same with a bare design instead of arguments; also for dc
  yaems <tool> --help       what it does and which arguments it takes
  yaems import board ...    make a design of a KiCad or tscircuit board; alone it tells more
  yaems format              the full guide to designs and arguments
  yaems report <design.json, d_... or r_...> \"what went wrong\"
                            write a file that lets others repeat a problem; sends nothing

The exit code is 0 when there is an answer, be it that a goal is missed, and 1 after an error.";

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
        ["import", ref rest @ ..] => match import::import(rest) {
            Ok(code) => return code,
            Err(e) => Err(e),
        },
        ["help", "import"] => import::import(&[]).map(|_| String::new()),
        [] | ["help" | "-h" | "--help"] => Ok(USAGE.into()),
        [what, "help" | "-h" | "--help"] | ["help", what] => usage(what),
        ["format"] => Ok(include_str!("../docs/FORMAT.md").trim_end().into()),
        ["version" | "-V" | "--version"] => Ok(format!("yaems {}, solver {}", env!("CARGO_PKG_VERSION"), tools::SOLVER)),
        ["report"] => Err("report: name a design file, or the handle d_... or r_... of what went wrong".into()),
        ["report", what] => report::report(what, ""),
        ["report", what, ref note @ ..] => report::report(what, &note.join(" ")),
        ["check", ref rest @ ..] => check(rest),
        ["mcp" | "format" | "version" | "-V" | "--version", extra, ..] => Err(format!("\"{}\" takes no \"{extra}\"", args[0])),
        [tool, ..] if !is_tool(tool) => Err(unknown(tool)),
        [_, option, ..] if option.len() > 1 && option.starts_with('-') => Err(format!("unknown option {option}; what a tool should do goes into its JSON arguments, see yaems {} --help", args[0])),
        [tool] => run_tool(tool, None),
        [tool, path] => run_tool(tool, Some(path)),
        [tool, _, extra, ..] => Err(format!("yaems {tool} takes one file, so what is \"{extra}\"?")),
    };
    // Whoever reads this may have seen enough, as `head` has.
    match out {
        Ok(s) => {
            let _ = writeln!(std::io::stdout(), "{s}");
            ExitCode::SUCCESS
        }
        Err(e) => {
            let _ = writeln!(std::io::stderr(), "{e}");
            ExitCode::FAILURE
        }
    }
}

fn is_tool(name: &str) -> bool {
    tools::list().as_array().unwrap().iter().any(|t| t["name"] == name)
}

fn unknown(name: &str) -> String {
    format!("unknown command \"{name}\"; there are mcp, check, import, line, simulate, optimize, query, dc, format, report and version, and yaems help tells more")
}

fn check(args: &[&str]) -> Result<String, String> {
    if let Some(o) = args.iter().find(|a| a.starts_with("--") && **a != "--json") {
        return Err(format!("unknown option {o}; check takes --json only"));
    }
    let files: Vec<&&str> = args.iter().filter(|a| !a.starts_with("--")).collect();
    let [path] = files[..] else { return Err(if files.is_empty() { "check: name a design file".into() } else { "check takes one design at a time".into() }) };
    design::check(path, args.len() > 1)
}

fn usage(name: &str) -> Result<String, String> {
    let all = tools::list();
    let Some(t) = all.as_array().unwrap().iter().find(|t| t["name"] == name) else {
        return if ["mcp", "check", "format", "report", "version", "help"].contains(&name) { Ok(USAGE.into()) } else { Err(unknown(name)) };
    };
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
    // Not arguments but a bare design, which will do for all that take one. It may well be one with
    // a mistake, so any of its fields tells.
    let takes = ["simulate", "optimize", "dc"].contains(&name);
    let bare = |v: &serde_json::Value| takes && v.get("design").is_none() && ["stackup", "copper", "ports", "params"].iter().any(|k| v.get(k).is_some());
    let args = match path.filter(|p| *p != "-") {
        // A handle is a design too, or a result to look into.
        Some(p) if takes && store::is_id(p, 'd') => serde_json::json!({"design": p}),
        Some(p) if name == "query" && store::kind(p).is_some() => serde_json::json!({"result": p}),
        Some(p) => match design::read(p)? {
            d if bare(&d) => serde_json::json!({"design": p}),
            mut args => {
                tools::settle_stackup(&mut args, p)?;
                args
            }
        },
        None => {
            let mut stdin = std::io::stdin();
            if stdin.is_terminal() {
                eprintln!("type the arguments as JSON and end with {}, or name a file", if cfg!(windows) { "Ctrl-Z and Enter" } else { "Ctrl-D" });
            }
            let mut text = String::new();
            stdin.read_to_string(&mut text).map_err(|e| format!("stdin: {e}"))?;
            if text.trim().is_empty() {
                return Err(format!("no arguments: name a JSON file or send them on stdin; yaems {name} --help lists them"));
            }
            match args::parse_once(&text).map_err(|e| format!("stdin: {e}"))? {
                d if bare(&d) => serde_json::json!({"design": d}),
                args => args,
            }
        }
    };
    let out = tools::call(name, &args, &|| false).unwrap();
    store::tidy();
    if let Some(w) = store::lost() {
        eprintln!("{w}");
    }
    out
}
