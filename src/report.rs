//! One file with all it takes to repeat a problem. It stays on this machine until someone sends it.
use crate::{compute, design, gpu, store, tools};
use serde_json::{Value, json};
use std::io::Write;

/// `what` is a design file, or the handle of a design or result; `note` is what went wrong.
pub fn report(what: &str, note: &str) -> Result<String, String> {
    let result = store::is_id(what, 'r').then(|| store::get(what)).transpose()?;
    let design = match &result {
        Some(r) => store::get(r["design"].as_str().unwrap_or(""))?,
        None if store::is_id(what, 'd') => store::get(what)?,
        None => {
            let mut d = design::read(what)?;
            tools::fill_stackup(&mut d, Some(what))?;
            d
        }
    };
    let handle = store::id('d', &design);
    let all = json!({
        "yaems": env!("CARGO_PKG_VERSION"),
        "solver": tools::SOLVER,
        "system": format!("{} {}", std::env::consts::OS, std::env::consts::ARCH),
        "threads": compute::threads(),
        "gpu": gpu::device().is_some(),
        "note": note,
        "design": design,
        "result": result.unwrap_or(Value::Null),
    });
    // An earlier one may hold another note.
    let mut n = 1;
    let path = loop {
        let path = format!("yaems-report-{}{}.json", &handle[2..], if n == 1 { String::new() } else { format!("-{n}") });
        match std::fs::File::create_new(&path) {
            Ok(mut f) => {
                f.write_all(serde_json::to_string_pretty(&all).unwrap().as_bytes()).map_err(|e| format!("{path}: {e}"))?;
                break path;
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists && n < 1000 => n += 1,
            Err(e) => return Err(format!("{path}: {e}")),
        }
    };
    Ok(format!("wrote {path}. Nothing was sent. It holds your layout, the version, and the kind of system{}; look it over, then pass it on", if all["result"].is_null() { ", but no result: name an r_... handle to include one" } else { ". Goals and pairs are not kept with a result; if they matter, add them to the note" }))
}
