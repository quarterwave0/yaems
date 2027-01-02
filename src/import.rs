//! Boards of other programs, by the scripts in importers/. They are in the program, as most people
//! install nothing but that, and run with the Python of the system.
use std::io::Write;
use std::process::{Command, ExitCode, Stdio};

const HELP: &str = "yaems import board [nets] [options]: turn a part of a board into a design

  yaems import board.kicad_pcb                       list the nets of a KiCad board
  yaems import board.circuit.json                    the same for tscircuit, after tsci export board.tsx -o board.circuit.json
  yaems import board.kicad_pcb RF_IN ANT -o rf.json  cut out two nets
  yaems import board.kicad_pcb --help                all options; some names differ for .circuit.json

It needs Python 3.8 or newer, and never changes the board.";

/// Both scripts as modules, and the one that is asked for. Python reads this from its standard input, so no file
/// is left anywhere, and none beside the board gets in the way.
fn program(script: &str) -> String {
    let text = |s: &str| serde_json::Value::from(s).to_string();
    format!(
        "import sys, types
for name, code in (('kicad', {}), ('tscircuit', {})):
    m = types.ModuleType(name)
    m.__file__ = name + '.py'
    sys.modules[name] = m
    exec(compile(code, name + '.py', 'exec'), m.__dict__)
sys.argv[0] = 'yaems import'
import kicad, tscircuit
doc = {script}.__doc__.replace('importers/{script}.py', 'yaems import').replace(' and kicad.py beside it', '')
kicad.run(doc, {script}.read, {})
",
        text(include_str!("../importers/kicad.py")),
        text(include_str!("../importers/tscircuit.py")),
        text(if script == "kicad" { "KiCad" } else { "tscircuit" }),
    )
}

/// On Windows, `python3` may be a stub that opens a shop.
fn python() -> Option<Command> {
    let names: &[&[&str]] = if cfg!(windows) { &[&["py", "-3"], &["python"], &["python3"]] } else { &[&["python3"], &["python"]] };
    names.iter().find_map(|n| {
        let call = || {
            let mut c = Command::new(n[0]);
            c.args(&n[1..]).args(["-I", "-X", "utf8"]);
            c
        };
        let new = call().args(["-c", "import sys; sys.exit(sys.version_info < (3, 8))"]).stdin(Stdio::null()).stdout(Stdio::null()).stderr(Stdio::null()).status();
        new.is_ok_and(|s| s.success()).then(call)
    })
}

pub fn import(args: &[&str]) -> Result<ExitCode, String> {
    if args.iter().all(|a| a.starts_with('-')) {
        println!("{HELP}");
        return Ok(ExitCode::SUCCESS);
    }
    let script = if args.iter().any(|a| a.to_lowercase().ends_with(".kicad_pcb")) { "kicad" } else { "tscircuit" };
    let mut run = python().ok_or("import needs Python 3.8 or newer, and found none as python3 or python: install it from python.org, then run this again")?;
    let mut child = run.arg("-").args(args).stdin(Stdio::piped()).spawn().map_err(|e| format!("cannot start Python: {e}"))?;
    // Python may stop early; its exit code says so.
    let _ = child.stdin.take().map(|mut i| i.write_all(program(script).as_bytes()));
    let code = child.wait().map_err(|e| format!("Python: {e}"))?.code();
    Ok(ExitCode::from(code.and_then(|c| u8::try_from(c).ok()).unwrap_or(1)))
}
