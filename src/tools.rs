//! The tools an agent sees. Each takes JSON arguments and returns short text.
use crate::line::{self, Geometry, Line, Mode, Modes, Var};
use crate::stack::{Layer, Stack};
use crate::design::Design;
use crate::results::{self, Goal, Results, Trace};
use crate::sim::{Fidelity, Model};
use crate::optimize::{Point, Search};
use crate::verdict::{Verdict, Worst};
use crate::{antenna, args, dc as conduction, design, store};
use rayon::prelude::*;
use serde::Deserialize;
use serde_json::{Map, Value, json};
use std::fmt::Write;

#[path = "fab.rs"]
mod fab;

pub type ToolResult = Result<String, String>;

/// What an agent is told on connecting. Claude Code cuts this off at 2 KB, so the first lines matter most.
const GUIDE: &str = "\
RF simulator for PCBs: flat copper on stacked layers, joined by vias. line: trace width and impedance. simulate: S-parameters, antennas. optimize: tunes params. query: details of a result. dc: voltage drop.

KiCad or tscircuit board: do not copy its layout by hand, import it. The program is also a command; in a shell write {yaems} where it says yaems:
  yaems import board.kicad_pcb
lists the nets, and
  yaems import board.kicad_pcb RF_IN ANT --band 2,3 -o rf.json
writes the copper, ports, R, L and C of two of them as a design to simulate, in which L1 is a param with the value of L1. Name the nets on both sides of a series part. For tscircuit, import the file that `tsci export board.tsx -o board.circuit.json` makes. Read the guesses it prints. The board stays as it is: put what you find into its source, and import again to check.

New layout: first run yaems format, the guide to designs. Give sizes names in params, so that set and optimize can change them, and state goals with limits.

Stackup: results depend on it, so use that of the fab and say so if you had to guess. Keep it in one file: \"stackup\": \"/full/path/fab.json\" in designs and line, --stackup fab.json in an import.

Steps: simulate with goals; then send the handle d_... with set, not the design again. A list in set compares versions. If goals fail, optimize the few params that matter. Before boards are ordered, simulate with fidelity signoff and vary_fab.

Lengths are mm, files need full paths. Read the warnings and pass on what matters. Laminate has no edge here, so antennas at a board edge really resonate 2 to 3% higher. R, L and C are ideal. Connectors, enclosures, wires, chip antennas and active parts cannot be modelled: say so.";

/// `GUIDE` with the command that starts this very program.
pub fn instructions() -> String {
    let exe = std::env::current_exe().map(|p| p.to_string_lossy().into_owned()).unwrap_or_default();
    GUIDE.replace("{yaems}", &command(&exe))
}

/// How to start the program at this path in a shell.
fn command(exe: &str) -> String {
    if exe.is_empty() {
        "yaems".into()
    } else if exe.split(['/', '\\']).any(|d| d == "node_modules") {
        // npx keeps it in a folder that no one would recognize, and may clear it.
        concat!("npx -y @remdemango/yaems@", env!("CARGO_PKG_VERSION")).into()
    } else if exe.contains(|c: char| !c.is_alphanumeric() && !"/\\:._-".contains(c)) {
        format!("\"{exe}\"")
    } else {
        exe.into()
    }
}

pub fn list() -> Value {
    serde_json::from_str(include_str!("../schema/tools.json")).expect("schema/tools.json is valid")
}

/// Says whether the caller has given up; asked from several threads.
pub type Stop<'a> = &'a (dyn Fn() -> bool + Sync);

/// `stop` is polled during long work and says whether the caller has given up.
pub fn call(name: &str, args: &Value, stop: Stop) -> Option<ToolResult> {
    let out = tool(name, args, stop)?;
    // Another file of the same name may lie elsewhere.
    Some(out.map(|t| stackup_file(args).map_or(t.clone(), |f| format!("{}\nstackup from {f}", t.trim_end()))))
}

fn tool(name: &str, args: &Value, stop: Stop) -> Option<ToolResult> {
    match name {
        "line" => Some(line_tool(args, stop)),
        "simulate" => Some(simulate(args, stop)),
        "optimize" => Some(optimize(args, stop)),
        "query" => Some(query(args)),
        "dc" => Some(dc(args, stop)),
        _ => None,
    }
}

/// `"?"` marks the dimension to solve for.
#[derive(Clone, Copy, PartialEq)]
enum Dim {
    Known(f64),
    Solve,
}

impl<'de> Deserialize<'de> for Dim {
    fn deserialize<D: serde::Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        match Value::deserialize(d)? {
            Value::Number(n) => Ok(Dim::Known(n.as_f64().unwrap())),
            Value::String(s) if s == "?" => Ok(Dim::Solve),
            v => Err(serde::de::Error::custom(format!("expected a number, or \"?\" to solve for it, got {v}"))),
        }
    }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LineArgs {
    stackup: Value,
    f_ghz: f64,
    lines: Vec<Value>,
    units: Option<String>,
    min: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct LineSpec {
    name: Option<String>,
    layer: String,
    w: Option<Dim>,
    s: Option<Dim>,
    gap: Option<Dim>,
    #[serde(rename = "ref")]
    refs: Option<Vec<String>>,
    z0: Option<f64>,
    zdiff: Option<f64>,
    len: Option<f64>,
    /// Agents often put this here; it means the same as at the top level.
    min: Option<f64>,
}

/// The file that `at` means in the file `home`: one beside that, or else in the current folder.
fn beside(at: &str, home: Option<&str>) -> String {
    let near = home.and_then(|h| std::path::Path::new(h).parent()).map(|p| p.join(at)).filter(|p| p.is_file());
    near.and_then(|p| p.to_str().map(String::from)).unwrap_or_else(|| at.into())
}

/// Makes the stackup file that the arguments in the file `home` name, or the design in them, one that is
/// found from anywhere.
pub fn settle_stackup(args: &mut Value, home: &str) -> Result<(), String> {
    for o in ["", "/design"] {
        if let Some(Value::String(s)) = args.pointer_mut(o).and_then(|o| o.get_mut("stackup")) {
            kept_stackup(s, Some(home))?;
            *s = beside(s, Some(home));
        }
    }
    Ok(())
}

/// The layers behind a handle or in a file, which may name another one, the scale of their lengths, and the
/// file that they are in.
fn kept_stackup(at: &str, home: Option<&str>) -> Result<(Value, f64, Option<String>), String> {
    if at.is_empty() {
        return Err("stackup is empty text; give the layers, or the path of a file with them".into());
    }
    let mut file = beside(at, home);
    for _ in 0..8 {
        if store::is_id(&file, 's') {
            let v = store::get(&file)?;
            return Ok((v["layers"].clone(), v["scale"].as_f64().unwrap_or(1.0), None));
        }
        let d = design::read(&file).map_err(|e| {
            let near = home.and_then(|h| std::path::Path::new(h).parent()).filter(|p| file == at && !p.as_os_str().is_empty() && std::path::Path::new(at).is_relative());
            format!("stackup: {e}{}", near.map_or(String::new(), |p| format!(", nor is there one in {}", p.display())))
        })?;
        if let Some(Value::String(next)) = d.get("stackup") {
            file = beside(next, Some(&file));
            continue;
        }
        let wrong = |e: String| format!("{file}: {e}");
        let scale = design::scale_of(&d).map_err(wrong)?;
        let layers = d.get("stackup").cloned().unwrap_or(d);
        Stack::parse(&layers, scale).map_err(wrong)?;
        return Ok((layers, scale, Some(file)));
    }
    Err(format!("stackup: {at} only names other files, in a circle"))
}

/// The file that a design, or the arguments of `line`, take their stackup from.
pub fn stackup_file(args: &Value) -> Option<String> {
    let (holds, home) = match args.get("design") {
        Some(Value::String(d)) if store::kind(d).is_none() => (design::read(d).ok()?, Some(d.as_str())),
        Some(d) => (d.clone(), None),
        None => (args.clone(), None),
    };
    let file = kept_stackup(holds.get("stackup")?.as_str()?, home).ok()?.2?;
    Some(std::path::absolute(&file).map_or(file, |p| p.display().to_string()))
}

/// Puts the layers into a design that only names their file or handle, so that it holds all it takes to repeat it.
/// A file is looked for beside that of the design first.
pub fn fill_stackup(design: &mut Value, home: Option<&str>) -> Result<(), String> {
    let Some(Value::String(at)) = design.get("stackup") else { return Ok(()) };
    let (mut layers, scale, _) = kept_stackup(at, home)?;
    let by = scale / design::scale_of(design)?;
    if by != 1.0 {
        for l in layers.as_array_mut().into_iter().flatten() {
            for k in ["t", "h"] {
                if let Some(v) = l.get(k).and_then(Value::as_f64) {
                    l[k] = json!(v * by);
                }
            }
        }
    }
    design["stackup"] = layers;
    Ok(())
}

fn load_stackup(v: &Value, scale: f64) -> Result<(Stack, String), String> {
    // Handles and files carry their own units.
    let (layers, scale) = match v {
        Value::String(at) => kept_stackup(at, None).map(|k| (k.0, k.1))?,
        v => (v.clone(), scale),
    };
    let stack = Stack::parse(&layers, scale)?;
    Ok((stack, store::put('s', &json!({"layers": layers, "scale": scale}))))
}

fn line_tool(args: &Value, stop: Stop) -> ToolResult {
    let a: LineArgs = args::read(args)?;
    let scale = design::unit_scale(a.units.as_deref())?;
    let unit = a.units.as_deref().unwrap_or("mm");
    let (stack, handle) = load_stackup(&a.stackup, scale)?;
    if !(1e-3..=1000.0).contains(&a.f_ghz) {
        return Err(format!("f_ghz is {}, but must be 0.001 to 1000; it is in GHz", a.f_ghz));
    }
    if a.lines.is_empty() || a.lines.len() > 64 {
        return Err("lines must hold 1 to 64 entries".into());
    }
    let row = |(i, v): (usize, &Value)| -> Result<(String, Vec<String>), String> {
        if stop() {
            return Err("cancelled".into());
        }
        let spec = args::read::<LineSpec>(v).map_err(|e| format!("lines[{i}]: {e}"))?;
        let name = spec.name.clone().unwrap_or_else(|| format!("line {}", i + 1));
        one_line(&stack, &spec, a.f_ghz, scale, unit, a.min).map(|(row, notes)| (format!("{name}: {row}"), notes)).map_err(|e| format!("{name}: {e}"))
    };
    let mut rows: Vec<_> = a.lines.par_iter().enumerate().map(row).collect();
    // Lines of extreme shape may fit alone.
    for (i, r) in rows.iter_mut().enumerate() {
        if r.as_ref().is_err_and(|e| e.contains(line::FULL)) {
            *r = row((i, &a.lines[i]));
        }
    }
    let mut out = format!("stackup {handle}, {} GHz, {unit}\n", a.f_ghz);
    let mut notes: Vec<(String, Vec<usize>)> = vec![];
    for (i, r) in rows.iter().enumerate() {
        match r {
            Ok((row, n)) => {
                writeln!(out, "{row}").unwrap();
                for n in n {
                    match notes.iter_mut().find(|x| x.0 == *n) {
                        Some(x) => x.1.push(i + 1),
                        None => notes.push((n.clone(), vec![i + 1])),
                    }
                }
            }
            Err(e) => writeln!(out, "FAILED {e}").unwrap(),
        }
    }
    for d in stack.doubts(design::Unit::of(scale)) {
        writeln!(out, "warning: {d}").unwrap();
    }
    for (n, who) in &notes {
        let all = who.len() == rows.len();
        writeln!(out, "note{}: {n}", if all { String::new() } else { format!(" (line {})", who.iter().map(usize::to_string).collect::<Vec<_>>().join(", ")) }).unwrap();
    }
    if rows.iter().all(Result::is_err) { Err(out.trim_end().into()) } else { Ok(out.trim_end().into()) }
}

fn one_line(stack: &Stack, spec: &LineSpec, f_ghz: f64, scale: f64, unit: &str, min: Option<f64>) -> Result<(String, Vec<String>), String> {
    let f = f_ghz * 1e9;
    let min = spec.min.or(min).map_or(0.05, |m| m * scale);
    if !(min.is_finite() && min > 0.0) {
        return Err("min must be positive".into());
    }
    if stack.is_plane(stack.find(&spec.layer)?) {
        let free: Vec<&str> = (0..stack.0.len()).filter(|i| !stack.is_plane(*i) && matches!(stack.0[*i], Layer::Copper { .. })).map(|i| stack.name(i)).collect();
        return Err(format!("layer \"{}\" is a solid plane, so no trace can run on it; {}", spec.layer, if free.is_empty() { "add the trace's own layer to the stackup".into() } else { format!("layers for traces: {}", free.join(", ")) }));
    }
    let target = match (spec.z0, spec.zdiff, spec.s) {
        (Some(_), Some(_), _) => return Err("give z0 or zdiff, not both".into()),
        (Some(_), _, Some(_)) => return Err("s makes this a pair, so give zdiff instead of z0".into()),
        (_, Some(_), None) => return Err("zdiff needs a pair: give s (a spacing, or \"?\" to solve for it)".into()),
        (z0, zd, _) => z0.or(zd),
    };
    if target.is_some_and(|z| !(1.0..=1000.0).contains(&z)) {
        return Err("target impedance must be 1 to 1000 ohm".into());
    }
    let w = spec.w.or(target.map(|_| Dim::Solve)).ok_or("give w, or a target z0/zdiff to solve for w")?;
    let dims = [(Var::W, Some(w)), (Var::S, spec.s), (Var::Gap, spec.gap)];
    let unknown: Vec<Var> = dims.iter().filter(|d| d.1 == Some(Dim::Solve)).map(|d| d.0).collect();
    if unknown.len() > 1 {
        let names: Vec<_> = unknown.iter().map(|v| v.name()).collect();
        return Err(format!("only one dimension can be solved for; give a value for all but one of: {}", names.join(", ")));
    }
    let known = |d: Option<Dim>| d.map(|d| if let Dim::Known(v) = d { v * scale } else { min });
    let mut g = Geometry { layer: spec.layer.clone(), w: known(Some(w)).unwrap(), s: known(spec.s), gap: known(spec.gap), refs: spec.refs.clone(), aside: false };
    let mut notes = vec![];
    if let Some(&var) = unknown.first() {
        let z = target.ok_or(format!("{} is \"?\" but there is no target; give z0 or zdiff", var.name()))?;
        let hi = (30.0 * min).max(if var == Var::W { 15.0 } else { 5.0 });
        g = line::synthesize(stack, &g, f, var, z, (min, hi), design::Unit::of(scale)).map_err(|e| e + if var == Var::W { "" } else { "; w has the strongest effect" })?;
    }
    if unknown.is_empty() && let Some(z) = target {
        notes.push(format!("the {z} ohm target was not used, as every dimension is given; set one to \"?\" to solve for it"));
    }
    let l = line::analyze(stack, &g, f)?;
    notes.extend(l.notes.iter().cloned());
    let m = main_mode(&l);
    if m.zc.im.abs() > 0.15 * m.zc.re {
        notes.push(format!("at {f_ghz} GHz the resistance of the copper matters as much as its inductance. Impedance, loss and eeff are those of a line with little loss; the true impedance is {:.0} {} j{:.0} ohm", m.zc.re, if m.zc.im < 0.0 { "-" } else { "+" }, m.zc.im.abs()));
    }
    let mut row = String::new();
    write!(row, "w {}", num(g.w / scale)).unwrap();
    for (n, v) in [("s", g.s), ("gap", g.gap)] {
        if let Some(v) = v {
            write!(row, ", {n} {}", num(v / scale)).unwrap();
        }
    }
    describe(&mut row, &l, scale, unit, f_ghz);
    let mut slopes = vec![];
    for (var, v) in [(Var::W, Some(g.w)), (Var::S, g.s), (Var::Gap, g.gap)] {
        if v.is_some() {
            let k = line::slope(stack, &g, f, var)? * scale;
            // Two figures at least, as an ohm per um is much.
            let digits = if k == 0.0 { 0 } else { (1 - k.abs().log10().floor() as i32).clamp(0, 6) as usize };
            slopes.push(format!("d{} {k:+.digits$}", var.name()));
        }
    }
    write!(row, " | ohm/{unit}: {}", slopes.join(", ")).unwrap();
    if let Some(len) = spec.len {
        let len = len * scale;
        if !(len.is_finite() && len > 0.0) {
            return Err("len must be positive".into());
        }
        let m = main_mode(&l);
        let ps = m.eeff.sqrt() * len / 0.299792458;
        write!(row, " | len {}: {:.2} dB, {:.1} ps, {:.1} deg", num(len / scale), (m.loss_c + m.loss_d) * len, ps, ps * f_ghz * 0.36).unwrap();
        if g.s.is_some() {
            let (near, far) = line::crosstalk(stack, &g, f, len)?;
            write!(row, ", if used as two separate lines crosstalk up to {near:.0} dB near, {far:.0} dB far").unwrap();
        }
    }
    write!(row, " | ref {}", l.refs).unwrap();
    Ok((row, notes))
}

fn main_mode(l: &Line) -> Mode {
    match l.modes {
        Modes::Single(m) => m,
        Modes::Pair { odd, .. } => odd,
    }
}

fn describe(out: &mut String, l: &Line, scale: f64, unit: &str, f_ghz: f64) {
    match l.modes {
        Modes::Single(m) => write!(out, " -> Z0 {:.1}", m.z).unwrap(),
        Modes::Pair { odd, even } => write!(out, " -> Zdiff {:.1}, Zcm {:.1}, Zodd {:.1}, Zeven {:.1}", 2.0 * odd.z, even.z / 2.0, odd.z, even.z).unwrap(),
    }
    let m = main_mode(l);
    write!(out, " ohm +-{:.1}%", (l.err * 100.0).max(0.1)).unwrap();
    write!(
        out,
        " | eeff {:.3}, quarter-wave {} {unit} | loss {} dB/{unit} ({:.0}% copper)",
        m.eeff,
        num(299.792458 / f_ghz / m.eeff.sqrt() / 4.0 / scale),
        num((m.loss_c + m.loss_d) * scale),
        100.0 * m.loss_c / (m.loss_c + m.loss_d)
    )
    .unwrap();
}

#[derive(Clone, Deserialize)]
#[serde(untagged)]
enum Set {
    One(Map<String, Value>),
    Many(Vec<Map<String, Value>>),
}

#[derive(Clone, Deserialize)]
#[serde(deny_unknown_fields)]
struct SimArgs {
    design: Value,
    set: Option<Set>,
    from_ghz: Option<f64>,
    to_ghz: Option<f64>,
    fidelity: Option<Fidelity>,
    goals: Option<Vec<Goal>>,
    pairs: Option<Vec<[u32; 2]>>,
    #[serde(default)]
    dry_run: bool,
    max_s: Option<f64>,
    threads: Option<usize>,
    #[serde(default = "yes")]
    gpu: bool,
    vary_fab: Option<Value>,
    /// At signoff, one mesh will do: while searching, or for many versions.
    #[serde(skip)]
    once: bool,
    /// Memory for this and others that run at the same time has been set aside.
    #[serde(skip)]
    together: bool,
}

/// Bump when the solver's numbers change, so stored results are not reused.
pub const SOLVER: u32 = 33;
/// Below this many unknowns a simulation does not keep the machine busy, so several run at once.
const SMALL: usize = 3000;

fn yes() -> bool {
    true
}

/// A design without what is not part of the board, after a look at that.
pub fn bare(v: &Value) -> Result<Value, String> {
    let l = Loaded::new(v)?;
    l.check_goals()?;
    if l.json.get("dc").is_some() {
        conduction::check(&l.json).map_err(|e| format!("dc: {e}"))?;
    }
    Ok(l.json)
}

/// A design as stored behind a handle: the user's JSON plus the goals and pairs last used with it.
struct Loaded {
    json: Value,
    goals: Vec<Goal>,
    pairs: Vec<[u32; 2]>,
}

impl Loaded {
    fn new(v: &Value) -> Result<Self, String> {
        let mut json = match v {
            Value::String(s) if store::is_id(s, 'd') => store::get(s)?,
            Value::String(path) => design::read(path)?,
            v => v.clone(),
        };
        if !json.is_object() {
            return Err("a design is a JSON object".into());
        }
        fill_stackup(&mut json, v.as_str())?;
        let mut take = |k: &str| json.as_object_mut().and_then(|o| o.remove(k)).unwrap_or(json!([]));
        let goals = serde_json::from_value(take("goals")).map_err(|e: serde_json::Error| args::explain("goals", &e.to_string()))?;
        let pairs = serde_json::from_value(take("pairs")).map_err(|e: serde_json::Error| args::explain("pairs", &e.to_string()))?;
        Ok(Self { json, goals, pairs })
    }

    /// A design without a sweep keeps the first band it is given, or takes the one its goals cover
    /// with some room on both sides.
    fn settle_band(&mut self, from: Option<f64>, to: Option<f64>) {
        let ends = |k: fn(&Goal) -> Option<f64>| self.goals.iter().filter_map(k);
        let goals = (ends(|g| g.from_ghz).fold(f64::MAX, f64::min), ends(|g| g.to_ghz).fold(0.0, f64::max));
        let band = match (from, to) {
            (Some(a), Some(b)) => (a, b),
            _ if goals.0 <= goals.1 && goals.0 > 0.0 => (from.unwrap_or(goals.0 / 1.1), to.unwrap_or(goals.1 * 1.1)),
            _ => return,
        };
        if let Some(o) = self.json.as_object_mut().filter(|o| !o.contains_key("sweep")) {
            o.insert("sweep".into(), json!({"from_ghz": band.0, "to_ghz": band.1}));
        }
    }

    /// Said before anything else a simulation lacks. A design that cannot be read has other troubles.
    fn has_ports(&self) -> Result<(), String> {
        if !Design::parse(&self.json).is_ok_and(|d| d.ports.is_empty()) {
            return Ok(());
        }
        Err(format!("this design has no ports, and a simulation needs at least one{}", if self.json.get("dc").is_some() { ". For the voltage drop of its copper use dc" } else { "" }))
    }

    /// Mistakes in goals that need no simulation to see.
    fn check_goals(&self) -> Result<(), String> {
        let ports: Option<Vec<u32>> = self.json["ports"].as_array().and_then(|p| p.iter().map(|p| p["id"].as_u64().map(|i| i as u32)).collect());
        if self.goals.len() > 100 {
            return Err(format!("{} goals are too many; give at most 100", self.goals.len()));
        }
        if let Some(p) = &ports {
            results::check_pairs(p, &self.pairs)?;
        }
        for g in &self.goals {
            if let Some(p) = ports.as_ref().filter(|p| !p.is_empty()) {
                g.limits(results::find_trace(&g.s, p, &self.pairs).map_err(|e| format!("goal {e}"))?)?;
            }
            if g.max_db.or(g.min_db).or(g.min_pct).is_none() {
                return Err(format!("goal {}: give max_db or min_db, or min_pct for an efficiency", g.s));
            }
            if let Some(f) = [g.from_ghz, g.to_ghz].into_iter().flatten().find(|f| !(0.0..=200.0).contains(f)) {
                return Err(format!("goal {}: {f} GHz is outside 0 to 200 GHz; from_ghz and to_ghz are in GHz, so 2.4 GHz is 2.4", g.s));
            }
            if let Some((a, b)) = g.from_ghz.zip(g.to_ghz).filter(|(a, b)| a > b) {
                return Err(format!("goal {}: from_ghz ({}) must not be above to_ghz ({})", g.s, results::six(a), results::six(b)));
            }
        }
        Ok(())
    }

    /// Goals by name, with the band where a name is not enough.
    fn labels(&self) -> Vec<String> {
        self.goals.iter().map(|g| {
            let same = |k: fn(&Goal) -> [Option<f64>; 2]| self.goals.iter().filter(|x| x.s == g.s && k(x) == k(g)).count() > 1;
            if !same(|_| [None; 2]) {
                return g.s.clone();
            }
            let band = match (g.from_ghz.map(results::six), g.to_ghz.map(results::six)) {
                (Some(a), Some(b)) => format!("[{a}-{b}]"),
                (Some(a), None) => format!("[from {a}]"),
                (None, Some(b)) => format!("[to {b}]"),
                (None, None) => String::new(),
            };
            let limit = if same(|g| [g.from_ghz, g.to_ghz]) { g.max_db.map(|m| format!("<={}", num(m))).or(g.min_db.or(g.min_pct).map(|m| format!(">={}", num(m)))) } else { None };
            format!("{}{band}{}", g.s, limit.unwrap_or_default())
        }).collect()
    }

    /// Change params. An expression sees the values from before the change, so "L*0.97" works.
    fn set(&self, set: &Map<String, Value>) -> Result<Value, String> {
        let mut out = self.json.clone();
        if set.is_empty() {
            return Ok(out);
        }
        let old = design::resolve_params(self.json.get("params"))?;
        let p = out.get_mut("params").and_then(Value::as_object_mut).ok_or("set changes params, but this design has none")?;
        for (k, x) in set {
            if !p.contains_key(k) {
                return Err(format!("set: no param \"{k}\"; {}", self.params()));
            }
            let v = match x {
                Value::String(e) => json!(crate::expr::eval(e, &old).map_err(|e| format!("set {k}: {e}"))?),
                x => x.clone(),
            };
            p.insert(k.clone(), v);
        }
        Ok(out)
    }

    fn params(&self) -> String {
        let all = self.json.get("params").and_then(Value::as_object);
        let mut list: Vec<String> = all.into_iter().flatten().take(40).map(|(k, v)| format!("{k}={}", v.as_f64().map_or_else(|| v.as_str().unwrap_or("?").replace(' ', ""), num))).collect();
        if let Some(n) = all.map(|p| p.len()).filter(|n| *n > 40) {
            list.push(format!("and {} more", n - 40));
        }
        format!("params: {}", list.join(", "))
    }

    fn store(&self, json: &Value) -> String {
        let mut v = json.clone();
        if !self.goals.is_empty() {
            v["goals"] = serde_json::to_value(&self.goals).unwrap();
        }
        if !self.pairs.is_empty() {
            v["pairs"] = json!(self.pairs);
        }
        store::put('d', &v)
    }
}

enum Run {
    Done { r: Results, key: String, cached: bool },
    Dry(String),
}

/// `detail` is given for a single mesh at signoff, whose result says nothing about convergence.
fn result_key(v: &Value, band: (f64, f64), fidelity: Fidelity, detail: Option<f64>) -> String {
    // What 0.2.1 and before stored may count a part four times, have a pour touch a trace that turns back, or
    // have passed by the resonance of a coil and a capacitor.
    let any = |list: &str, k: &str| v[list].as_array().into_iter().flatten().any(|p| p.get(k).is_some());
    let look = any("parts", "from") || any("ports", "to") || any("copper", "pour");
    store::id('r', &if look { json!([SOLVER, v, band, fidelity, detail, "once"]) } else { json!([SOLVER, v, band, fidelity, detail]) })
}

fn band_of(sweep: Option<(f64, f64)>, a: &SimArgs) -> Result<(f64, f64), String> {
    let band = match (a.from_ghz, a.to_ghz, sweep) {
        (Some(a), Some(b), _) => (a * 1e9, b * 1e9),
        (a, b, Some(s)) => (a.map_or(s.0, |a| a * 1e9), b.map_or(s.1, |b| b * 1e9)),
        _ => return Err(NO_BAND.into()),
    };
    if band.0 > band.1 && a.from_ghz.is_some() != a.to_ghz.is_some() {
        let (have, give) = if a.from_ghz.is_some() { ("to_ghz", "from_ghz") } else { ("from_ghz", "to_ghz") };
        return Err(format!("{give} is {}, but the sweep of the design has {have} {}; give both", results::ghz(if have == "to_ghz" { band.0 } else { band.1 }), results::ghz(if have == "to_ghz" { band.1 } else { band.0 })));
    }
    design::check_band(band.0 / 1e9, band.1 / 1e9)?;
    Ok(band)
}

fn run(v: &Value, a: &SimArgs, left: f64, stop: Stop) -> Result<Run, String> {
    match a.fidelity {
        Some(Fidelity::Signoff) if a.dry_run => {
            // The first mesh alone may be stored, which is not the answer.
            let band = band_of(Design::parse(v)?.sweep, a)?;
            let key = result_key(v, band, Fidelity::Signoff, None);
            match store::get(&key).and_then(results::from_value).ok().filter(|r| r.design == store::name('d', v) && r.asked == band && r.whole()) {
                Some(r) => Ok(Run::Dry(known(&r, &key))),
                None => one(v, a, Some(1.0), left, stop),
            }
        }
        Some(Fidelity::Signoff) if !a.once => signoff(v, a, left, stop),
        Some(Fidelity::Signoff) => one(v, a, Some(1.0), left, stop),
        _ => one(v, a, None, left, stop),
    }
}

/// The answer to a dry run of what is stored.
fn known(r: &Results, key: &str) -> String {
    format!("valid, already simulated as {key}{}", r.notes.iter().map(|n| format!("\nwarning: {n}")).collect::<String>())
}

/// What the arguments of `simulate`, `optimize` or `dc` come to when the work is only prepared: an error,
/// or for a simulation time, memory and warnings, or what it lacks.
pub fn prepare(args: &Value) -> Result<String, String> {
    if ["terminals", "temp_c", "plating_um", "max_drop_mv", "board"].iter().any(|k| args.get(k).is_some()) {
        let (_, v) = rail(args)?;
        return conduction::check(&v).map(|_| String::new()).map_err(|e| format!("dc: {e}"));
    }
    let mut a: SimArgs = if args.get("vary").is_some() {
        let a: OptimizeArgs = args::read(args)?;
        Knob::all(&a.vary, &Loaded::new(&a.design)?)?;
        let sim = a.solve(a.design.clone());
        SimArgs { goals: a.goals, pairs: a.pairs, ..sim }
    } else {
        args::read(args)?
    };
    let (mut l, _) = ready(&mut a)?;
    let sets = match a.set.take() {
        Some(Set::One(m)) => vec![m],
        Some(Set::Many(l)) => l,
        None => vec![],
    };
    let all = sets.iter().map(|s| l.set(s)).collect::<Result<Vec<_>, _>>()?;
    if let Some(v) = all.into_iter().next() {
        l.json = v;
    }
    let sweep = match Design::parse(&l.json)? {
        // A rail needs none.
        d if d.ports.is_empty() => return Ok(if l.json.get("dc").is_some() { String::new() } else { "not as it is, for lack of ports".into() }),
        d => d.sweep,
    };
    if sweep.is_none() && (a.from_ghz.is_none() || a.to_ghz.is_none()) {
        return Ok(format!("not as it is, for lack of a band: {NO_BAND}"));
    }
    a.dry_run = true;
    match run(&l.json, &a, 1e9, &|| false).map_err(|e| format!("cannot be simulated: {e}"))? {
        Run::Dry(s) => Ok(s.trim_start_matches("valid: ").trim_start_matches("valid, ").to_owned() + &beyond(&l, &a)?),
        Run::Done { .. } => unreachable!("a dry run"),
    }
}

const NO_BAND: &str = "give from_ghz and to_ghz, a sweep in the design, or goals with a band";

/// The design with the goals, pairs and band of a call, looked over, and what the factory may vary.
fn ready(a: &mut SimArgs) -> Result<(Loaded, Option<fab::Fab>), String> {
    let mut l = Loaded::new(&a.design)?;
    if let Some(g) = a.goals.take() {
        l.goals = g;
    }
    if let Some(p) = a.pairs.take() {
        l.pairs = p;
    }
    l.check_goals()?;
    l.settle_band(a.from_ghz, a.to_ghz);
    let vary = a.vary_fab.take().map_or(Ok(None), |v| fab::Fab::read(&v))?;
    if vary.is_some() && l.goals.is_empty() {
        return Err("vary_fab needs goals to check, such as [{\"s\": \"S11\", \"from_ghz\": 2.4, \"to_ghz\": 2.5, \"max_db\": -10}]".into());
    }
    Ok((l, vary))
}

/// Goals that the band of a call leaves out.
fn beyond(l: &Loaded, a: &SimArgs) -> Result<String, String> {
    let band = band_of(Design::parse(&l.json)?.sweep, a)?;
    let out = |f: Option<f64>| f.is_some_and(|f| f * 1e9 < band.0 * (1.0 - 1e-9) || f * 1e9 > band.1 * (1.0 + 1e-9));
    let lost: Vec<&str> = l.goals.iter().filter(|g| out(g.from_ghz) || out(g.to_ghz)).map(|g| g.s.as_str()).collect();
    Ok(if lost.is_empty() { String::new() } else { format!("\nwarning: the band is {} to {} GHz, so a goal that reaches outside would not be checked: {}", results::ghz(band.0), results::ghz(band.1), lost.join(", ")) })
}

/// How the error of a solve begins that got no memory in time.
const BUSY: &str = "waited for memory";

/// How much finer than the usual mesh at signoff, step by step. Smaller steps change too little to
/// tell anything.
const LEVELS: [f64; 4] = [1.0, 1.4, 2.0, 2.8];

/// Refine the mesh until S stops moving, or time or size runs out.
fn signoff(v: &Value, a: &SimArgs, left: f64, stop: Stop) -> Result<Run, String> {
    let d = Design::parse(v)?;
    let band = band_of(d.sweep, a)?;
    let key = result_key(v, band, Fidelity::Signoff, None);
    if let Some(r) = store::get(&key).and_then(results::from_value).ok().filter(|r| r.design == store::name('d', v) && r.asked == band && r.whole()) {
        return Ok(Run::Done { r, key, cached: true });
    }
    let t = std::time::Instant::now();
    let mut last: Option<(Results, String)> = None;
    let mut why = String::new();
    const TIME: &str = "raise max_s for a finer mesh";
    // What YAEMS_MEMORY leaves out more memory free would not bring back.
    let size = if crate::compute::capped() { "a finer mesh would take more memory than YAEMS_MEMORY allows" } else { "a finer mesh would be too large for the memory free now" };
    for detail in LEVELS {
        let (mut r, at) = match one(v, a, Some(detail), left - t.elapsed().as_secs_f64(), stop) {
            Ok(Run::Done { r, key, .. }) => (r, key),
            Ok(Run::Dry(_)) => unreachable!("not a dry run"),
            Err(e) if last.is_none() || stop() => return Err(e),
            Err(e) => {
                why = match &e {
                    // Or of the way of a via through the planes, which the error names first.
                    e if e.contains("too large for the memory") => size.into(),
                    e if e.contains("needs about") || e.contains(BUSY) => TIME.into(),
                    e => format!("a finer mesh failed: {e}"),
                };
                break;
            }
        };
        // Half a sweep says nothing about convergence.
        if r.cut {
            why = TIME.into();
            if last.is_some() {
                break;
            }
        }
        if let Some((old, before)) = last.take() {
            if r.band.0 > old.band.0 * 1.001 {
                r.notes.push(format!("for results from {} GHz up, see the coarser mesh: {before}", results::ghz(old.band.0)));
            }
            r.check = Some(results::Check::new(&old, &r, before));
        }
        let done = r.cut || r.check.as_ref().is_some_and(results::Check::settled);
        last = Some((r, at));
        if done {
            break;
        }
    }
    let (mut r, _) = last.unwrap();
    r.seconds = t.elapsed().as_secs_f64();
    match &r.check {
        None => r.notes.push(format!("solved on one mesh only, so convergence is not checked: {why}")),
        Some(c) if !c.settled() && !why.is_empty() => r.notes.push(format!("not converged, and {why}")),
        _ => {}
    }
    // Short of time or memory is no lasting answer: the next call goes on from the meshes stored.
    let key = if why == TIME || why == size { result_key(v, band, Fidelity::Signoff, Some(0.0)) } else { key };
    store::put_as(key.clone(), &serde_json::to_value(&r).unwrap());
    Ok(Run::Done { r, key, cached: false })
}

/// How many simulations of `size` unknowns and GB go side by side in `gb` of memory.
fn abreast(size: (usize, f64), gb: f64) -> usize {
    if size.0 < SMALL { ((gb / size.1) as usize).max(1) } else { 1 }
}

/// Do this for each, as many side by side as solves of `size` unknowns and GB fit in memory, or one
/// after another when each keeps the machine busy by itself. Ends at the first error.
fn each<T: Sync, R: Send>(list: &[T], size: (usize, f64), a: &SimArgs, one: impl Fn(&T, &SimArgs) -> Result<R, String> + Sync) -> Result<Vec<R>, String> {
    let fit = abreast(size, crate::compute::memory().max(crate::compute::ALWAYS));
    let together = SimArgs { together: true, ..a.clone() };
    let mut out = vec![];
    for l in list.chunks(fit) {
        // Other calls may have taken the memory meanwhile.
        let room = if l.len() > 1 { crate::compute::reserve(size.1 * l.len() as f64, &|| true).ok() } else { None };
        out.extend(if room.is_some() { l.par_iter().map(|x| one(x, &together)).collect::<Result<Vec<R>, String>>() } else { l.iter().map(|x| one(x, a)).collect() }?);
    }
    Ok(out)
}

/// Errors of S from ports that radiate are worth a warning from here.
const PORT: f64 = 0.015;

/// Simulate one version of a design, or fetch it if this was done before.
fn one(v: &Value, a: &SimArgs, detail: Option<f64>, left: f64, stop: Stop) -> Result<Run, String> {
    let d = Design::parse(v)?;
    let (errors, mut notes) = d.problems();
    if !errors.is_empty() {
        return Err(errors.join("\n"));
    }
    let band = band_of(d.sweep, a)?;
    let fidelity = a.fidelity.unwrap_or(Fidelity::Design);
    let key = result_key(v, band, fidelity, detail);
    // Handles are short, so make sure this is the same question.
    let same = |r: &Results| r.design == store::name('d', v) && r.asked == band && r.whole();
    if let Some(r) = store::get(&key).and_then(results::from_value).ok().filter(|r| same(r) && !(a.dry_run && detail.is_some())) {
        return Ok(if a.dry_run { Run::Dry(known(&r, &key)) } else { Run::Done { r, key, cached: true } });
    }
    let t = std::time::Instant::now();
    let ports: Vec<(u32, f64)> = d.ports.iter().map(|p| (p.id, p.z0)).collect();
    let size = std::cell::Cell::new(None);
    let limits = std::cell::Cell::new((0.0, 0.0));
    let room = std::cell::Cell::new(None);
    let end = t + std::time::Duration::from_secs_f64(left.clamp(0.0, 1e6));
    let _until = crate::compute::until(Some(end));
    let across = d.shapes.iter().filter(|s| !s.cut).flat_map(|s| s.outline.polygon()).fold([f64::MAX, f64::MAX, f64::MIN, f64::MIN], |b, p| [b[0].min(p[0]), b[1].min(p[1]), b[2].max(p[0]), b[3].max(p[1])]);
    let across = (across[2] - across[0]).max(across[3] - across[1]);
    let _rest = crate::gpu::Rest;
    let low = |floor: f64| format!("results start at {} GHz, the lowest this layout can be simulated at", num(floor / 1e9));
    let thick = |port: f64| format!("{} radiate, and shift S by up to about {port:.2} at {} GHz", results::THICK, num(band.1 / 1e9));
    let m = Model::with(d, band, fidelity, detail.unwrap_or(1.0), stop, &|s| {
        if s.floor > band.1 {
            return Err(format!("this layout cannot be simulated below {} GHz; its details are too small for such long waves", num(s.floor / 1e9)));
        }
        limits.set((s.floor, s.port));
        size.set(Some((s.unknowns, s.simple, s.dropped, s.rough, s.seconds.max(size.get().map_or(0.0, |o: (_, _, _, _, f64, _)| o.4)), s.peak)));
        let needs = s.memory;
        let now = left - t.elapsed().as_secs_f64();
        let small = |has: f64| Err(format!("too large for the memory free now: {} unknowns need {needs:.1} GB, and {has:.1} GB may be used. {}, {}or leave out copper far from the ports", s.unknowns, if crate::compute::capped() { "Raise YAEMS_MEMORY, which sets this limit" } else { "Close other programs or wait for other simulations" }, if fidelity == Fidelity::Sketch { "" } else { "use fidelity \"sketch\", " }));
        if a.dry_run {
            if s.more { Ok(()) } else { Err(String::new()) }
        } else if s.seconds > now {
            Err(format!("needs about {} s ({} unknowns), over max_s ({} s left). Raise max_s, {}lower to_ghz", num(s.seconds.max(0.1).ceil()), s.unknowns, num((now.max(0.0) * 10.0).round() / 10.0), if fidelity == Fidelity::Sketch { "or " } else { "use fidelity \"sketch\", or " }))
        } else if a.together {
            // May still have grown since the first version.
            let has = crate::compute::memory();
            if needs > crate::compute::ALWAYS && needs > has { small(has) } else { Ok(()) }
        } else {
            // Each step in place of the one before it.
            drop(room.take());
            match crate::compute::reserve(needs, &|| stop() || t.elapsed().as_secs_f64() > left) {
                Ok(r) => { room.set(Some(r)); Ok(()) }
                Err(Some(has)) => small(has),
                Err(None) => Err(format!("{BUSY} until max_s ran out: this needs {needs:.1} GB beside other simulations. Raise max_s, or wait for them to finish")),
            }
        }
    });
    if let Some((unknowns, simple, dropped, rough, seconds, memory)) = size.get() {
        if simple {
            notes.push("too large for the usual mesh, so copper and vias away from the signals are simplified: expect errors of about 0.05 in S, more for narrow filters. For exact numbers cut out the part of the board that matters".into());
        }
        if dropped > 0 {
            notes.push(format!("left out {dropped} pieces of copper too far from the signal copper, and too short, to matter"));
        }
        if rough > 0 {
            notes.push(format!("{rough} vias end on a plane just behind another they pass; the clearance hole there is only modelled roughly"));
        }
        if a.dry_run {
            let (floor, port) = limits.get();
            if floor > band.0 {
                notes.push(low(floor));
            }
            if port > PORT {
                notes.push(thick(port));
            }
            notes.iter_mut().for_each(|n| n.insert_str(0, "\nwarning: "));
            // A finer mesh always follows at signoff, of about 1.6 times the size.
            let more = if fidelity == Fidelity::Signoff { " and up, as signoff repeats it on finer meshes until S settles" } else { "" };
            let n = crate::compute::threads();
            let with = format!("{n} thread{}{}, up to {} GB of memory", if n == 1 { "" } else { "s" }, if crate::gpu::device_for(unknowns).is_some() { " and the GPU" } else { "" }, about(memory.max(0.01)));
            let has = crate::compute::memory();
            if memory > crate::compute::ALWAYS && memory > has {
                notes.push(format!("\nwarning: only {has:.1} GB of memory may be used now{}, so this would be refused", if crate::compute::capped() { ", as YAEMS_MEMORY says" } else { "" }));
            }
            return Ok(Run::Dry(format!("valid: {unknowns} unknowns, about {} s{more}, with {with}{}", about(if fidelity == Fidelity::Signoff { 3.5 * seconds } else { seconds }.max(0.1)), notes.concat())));
        }
    }
    let gb = size.get().map_or(0.0, |s| s.5);
    let m = m.map_err(|e| if across < 0.5 && !e.is_empty() { format!("{e}. All copper lies within {} mm: lengths are in mm unless units says otherwise", num(across)) } else { e })?;
    let asked = band;
    let mut band = band;
    if m.floor > band.0 {
        band.0 = m.floor;
        notes.push(low(m.floor));
    }
    let s = m.sweep_until(band, stop, Some(end));
    let s = s?;
    let cut = s.err > m.tol && s.samples.len() < 120;
    // More time gives a better answer to the same question, so this one gets a handle of its own.
    let key = if cut { result_key(v, band, fidelity, Some(-detail.unwrap_or(1.0))) } else { key };
    if s.err > m.tol {
        let why = if !cut { "narrow the band" } else { "raise max_s or narrow the band" };
        notes.push(format!("the sweep stopped after {} points with S still uncertain by about {}{}; {why}", s.samples.len(), num(s.err), if s.err > 0.1 { ", so do not trust it between them" } else { "" }));
    }
    let seconds = t.elapsed().as_secs_f64();
    let port = m.port_error(band.1);
    let mut r = Results { design: store::name('d', v), fidelity: serde_json::to_value(fidelity).unwrap().as_str().unwrap().into(), band, asked, ports, fit: s.fit, samples: s.samples, err: s.err, cut, unknowns: m.unknowns, line: Some(m.largest).filter(|l| *l > m.unknowns), gb, seconds, notes, traces: m.traces, power: s.far.power.clone(), fields: None, shut: m.shut, cells: m.cells, check: None, loaded: Default::default() };
    r.fields = antenna::Pattern::new(&s.far, |p| r.radiates(p)).map(|p| store::put_as(key.replacen('r', "f", 1), &serde_json::to_value(p).unwrap()));
    if let Some((id, f, share)) = r.excess() {
        r.notes.push(format!("port {id} gives off {:.0}% of the power it takes in at {} GHz; do not trust its efficiency and gain", 100.0 * share, num(f / 1e9)));
    }
    let g = r.gain();
    if port > PORT && g < 1.005 + port {
        r.notes.push(thick(port));
    }
    if g > 1.005 + port {
        r.notes.push(format!("result creates power (largest gain {g:.3}); do not trust it"));
    }
    store::put('d', v);
    store::put_as(key.clone(), &serde_json::to_value(&r).unwrap());
    Ok(Run::Done { r, key, cached: false })
}

fn simulate(args: &Value, stop: Stop) -> ToolResult {
    let a: SimArgs = args::read(args)?;
    crate::compute::within(a.threads, a.gpu, || simulate_with(a, stop))?
}

fn simulate_with(mut a: SimArgs, stop: Stop) -> ToolResult {
    let (l, vary) = ready(&mut a)?;
    l.has_ports()?;
    let max_s = a.max_s.unwrap_or(120.0);
    let t = std::time::Instant::now();
    match a.set.take() {
        Some(Set::Many(v)) if v.len() != 1 => {
            if vary.is_some() {
                return Err("vary_fab checks one version: choose among the list first, then send one set".into());
            }
            a.once = true;
            variants(&l, &a, &v, max_s, stop)
        }
        set => {
            let set = match set {
                Some(Set::One(m)) => m,
                Some(Set::Many(mut v)) => v.remove(0),
                None => Map::new(),
            };
            let v = l.set(&set)?;
            let id = l.store(&v);
            let now = Loaded { json: v.clone(), goals: vec![], pairs: vec![] };
            let params = if now.json.get("params").is_some() { format!("\n{}", now.params()) } else { String::new() };
            match run(&v, &a, max_s, stop).map_err(|e| format!("design {id}: {e}"))? {
                Run::Dry(s) => {
                    let more = if vary.is_none() { "" } else if a.fidelity == Some(Fidelity::Signoff) { "\nvary_fab adds up to 15 solves at design level and mostly 1 to 8 at signoff, each about as long as this one" } else { "\nvary_fab adds up to 14 solves, each about as long" };
                    Ok(format!("design {id}: {s}{}{params}{more}", beyond(&l, &a)?))
                }
                Run::Done { r, key, cached } => {
                    let mut out = full_report(&l, &r, &key, &id, cached, &params)?;
                    if let Some(f) = vary {
                        match fab::check(&l, &v, &r, &f, &a, max_s - t.elapsed().as_secs_f64(), stop) {
                            Ok(s) => out += &s,
                            Err(e) if stop() => return Err(e),
                            // The board as drawn was solved all the same.
                            Err(e) => write!(out, "\nfactory variation NOT CHECKED: {e}").unwrap(),
                        }
                    } else if passes_signoff(&l, &r) {
                        write!(out, "\n{}", fab::UNCHECKED).unwrap();
                    }
                    Ok(out)
                }
            }
        }
    }
}

/// All goals met at signoff, where an agent may take the board for finished.
fn passes_signoff(l: &Loaded, r: &Results) -> bool {
    r.fidelity == "signoff" && !l.goals.is_empty() && l.goals.iter().all(|g| r.margin(g, &l.pairs).is_ok_and(|m| m.0 >= 0.0))
}

fn outside(g: &Goal) -> String {
    let f = |f: Option<f64>| f.map_or(String::new(), results::six);
    format!("{} {}-{} GHz: not checked, outside the simulated band; widen that with from_ghz and to_ghz", g.s, f(g.from_ghz), f(g.to_ghz))
}

fn full_report(l: &Loaded, r: &Results, key: &str, id: &str, cached: bool, params: &str) -> ToolResult {
    r.check_pairs(&l.pairs)?;
    let mut out = format!("result {key}, design {id} | {} to {} GHz, {}, ", results::ghz(r.band.0), results::ghz(r.band.1), r.fidelity);
    if cached {
        out += "cached";
    } else {
        write!(out, "{} unknowns, {} points, {} s", r.unknowns, r.samples.len(), num(r.seconds)).unwrap();
    }
    out += params;
    if let Some(c) = r.convergence() {
        write!(out, "\n{c}").unwrap();
    }
    if !r.traces.is_empty() {
        let unit = design::Unit::of(design::scale_of(&l.json)?);
        let list: Vec<String> = r.traces.iter().map(|(id, w, z)| format!("port {id} {z:.1} ohm (w {})", unit.fine(*w))).collect();
        write!(out, "\ntrace impedance: {}", list.join(", ")).unwrap();
    }
    if !l.goals.is_empty() {
        let (mut good, mut close, mut near) = (0, 0, 0);
        let mut lines = String::new();
        let (seen, unseen): (Vec<&Goal>, Vec<&Goal>) = l.goals.iter().partition(|g| r.covers(g));
        for g in &seen {
            match r.goal(g, &l.pairs) {
                Ok((line, is, by_less)) => {
                    good += usize::from(is == Verdict::Pass);
                    close += usize::from(is == Verdict::Close);
                    near += usize::from(is == Verdict::Pass && by_less);
                    write!(lines, "\n{line}").unwrap();
                }
                Err(e) => write!(lines, "\nERROR {e}").unwrap(),
            }
        }
        for g in &unseen {
            write!(lines, "\n{}", outside(g)).unwrap();
        }
        if seen.is_empty() {
            write!(out, "\ngoals: none checked{lines}").unwrap();
        } else {
            let mut rest = String::new();
            for (n, what) in [(close, "too close to call"), (unseen.len(), "not checked")] {
                if n > 0 {
                    write!(rest, ", {n} {what}").unwrap();
                }
            }
            if r.doubt(&l.goals) {
                rest += ", but do not trust that: see the warnings";
            } else if near > 0 {
                write!(rest, ", {near} of these by less than this mesh may be off: confirm with fidelity {}", if r.fidelity == "sketch" { "design" } else { "signoff" }).unwrap();
            } else if good > 0 && r.band.0 == r.band.1 && r.fidelity != "signoff" {
                rest += "; one frequency does not show how steep S is there, which decides how far this mesh may be off: sweep a little around it";
            }
            write!(out, "\ngoals: {good}/{} pass{rest}{lines}", l.goals.len()).unwrap();
        }
        if good < seen.len() && !params.is_empty() {
            write!(out, "\nto fix: optimize {{\"design\": \"{id}\", \"vary\": [params that matter]}}").unwrap();
        }
    }
    for t in overview(r, &l.pairs) {
        write!(out, "\n{}", r.shape(t, &l.pairs)).unwrap();
    }
    let antennas = r.antennas(&l.goals);
    for (p, f) in antennas.iter().take(4) {
        write!(out, "\n{}", r.radiation(*p, *f)).unwrap();
    }
    if let [(p, f), (q, _), ..] = antennas[..] {
        write!(out, "\neach port alone; for ports fed together (array, circular polarization) query pattern {{\"at_ghz\": {}, \"drive\": [[{}, 1, 0], [{}, 1, -90]]}} with your phases", num(f / 1e9), r.ports[p].0, r.ports[q].0).unwrap();
    }
    if !antennas.is_empty() && r.cells < 23.0 {
        write!(out, "\nresonances are good to about {}% in frequency on this mesh; leave that much margin or confirm with fidelity {}", if r.cells < 15.0 { "0.8" } else { "0.4" }, if r.cells < 15.0 { "design" } else { "signoff" }).unwrap();
    }
    for w in &r.notes {
        write!(out, "\nwarning: {w}").unwrap();
    }
    Ok(out)
}

/// Several versions side by side, a line each.
fn variants(l: &Loaded, a: &SimArgs, sets: &[Map<String, Value>], max_s: f64, stop: Stop) -> ToolResult {
    if sets.is_empty() || sets.len() > 40 {
        return Err("set takes 1 to 40 versions".into());
    }
    let labels = l.labels();
    let mut out = format!("{} versions of {}", sets.len(), l.params());
    if !l.goals.is_empty() {
        let list: Vec<String> = l.goals.iter().zip(&labels).map(|(g, n)| {
            let (max, min) = (g.max_db, g.min_db.or(g.min_pct));
            format!("{n}{}{}", max.map_or(String::new(), |m| format!(" <= {m}")), min.map_or(String::new(), |m| format!(" >= {m}")))
        }).collect();
        write!(out, "\ngoals: {}; shown is the worst value in the band and its frequency", list.join(", ")).unwrap();
    }
    if a.fidelity == Some(Fidelity::Signoff) && !a.dry_run {
        out += "\nsignoff on one mesh each, so whether it converges is not checked: simulate the one you choose by itself";
    }
    let t = std::time::Instant::now();
    let size = std::sync::Mutex::new((usize::MAX, 0.0));
    // Versions by their result, which rounding may change a little from one time to the next.
    type Same = (usize, crate::sim::Rational, std::collections::BTreeMap<String, String>);
    let same = std::sync::Mutex::new(Vec::<Same>::new());
    // What each version warns of.
    let notes = std::sync::Mutex::new(Vec::<(String, Vec<String>)>::new());
    let one = |s: &Map<String, Value>, a: &SimArgs| {
        let what: Vec<String> = s.iter().map(|(k, v)| format!("{k}={}", v.as_f64().map_or_else(|| v.as_str().unwrap_or("?").into(), num))).collect();
        let line = l.set(s).and_then(|v| {
            let id = l.store(&v);
            Ok(match run(&v, a, max_s - t.elapsed().as_secs_f64(), stop)? {
                Run::Dry(s) => format!(" {id}: {s}"),
                Run::Done { r, key, .. } => {
                    *size.lock().unwrap() = r.size();
                    r.check_pairs(&l.pairs)?;
                    let mut line = format!(" {id} {key}:");
                    let (mut good, mut list) = (0, vec![]);
                    for (g, name) in l.goals.iter().zip(&labels) {
                        if !r.covers(g) {
                            list.push(format!("{name} not checked, outside the band"));
                            continue;
                        }
                        let (margin, v, f) = r.margin(g, &l.pairs)?;
                        let is = Worst::new(&r, g, &l.pairs)?;
                        good += usize::from(is.verdict() == Verdict::Pass);
                        let word = match is.verdict() {
                            Verdict::Pass if is.near() => "ok, but close",
                            Verdict::Pass => "ok",
                            Verdict::Close => "too close to call",
                            Verdict::Fail => "FAIL",
                        };
                        list.push(if margin.is_finite() { format!("{name} {v:.1} at {} {word}", num(f / 1e9)) } else { format!("{name} nothing radiated {word}") });
                    }
                    if !l.goals.is_empty() {
                        write!(line, " {good}/{} pass{}: {};", l.goals.len(), if r.doubt(&l.goals) { ", but do not trust that" } else { "" }, list.join(", ")).unwrap();
                    }
                    let what = s.iter().map(|(k, v)| format!("{k}={}", v.as_f64().map_or_else(|| v.as_str().unwrap_or("?").into(), num))).collect::<Vec<_>>().join(" ");
                    {
                        let mut notes = notes.lock().unwrap();
                        for n in &r.notes {
                            match notes.iter_mut().find(|x| x.0 == *n) {
                                Some(x) => x.1.push(what.clone()),
                                None => notes.push((n.clone(), vec![what.clone()])),
                            }
                        }
                    }
                    let mut same = same.lock().unwrap();
                    let at = same.iter().position(|s| s.0 == r.unknowns && s.1.agrees(&r.fit)).unwrap_or_else(|| {
                        same.push((r.unknowns, r.fit.clone(), Default::default()));
                        same.len() - 1
                    });
                    same[at].2.entry(id.clone()).or_insert(what);
                    let t = overview(&r, &l.pairs);
                    write!(line, " {}", r.extremes(t[0], &l.pairs)).unwrap();
                    if let Some(x) = t.iter().find(|t| !t.reflects()) {
                        write!(line, "; {}", r.extremes(*x, &l.pairs)).unwrap();
                    }
                    for (p, f) in r.antennas(&l.goals).into_iter().take(1) {
                        let id = r.ports[p].0;
                        let v = r.table(&[r.trace(&format!("Eff{id}"), &[])?, r.trace(&format!("Gain{id}"), &[])?], &[], &[f], "db")?;
                        let v: Vec<&str> = v.lines().last().unwrap().split('\t').collect();
                        // A filter that leaks a little is no antenna.
                        if v[1].parse::<f64>().is_ok_and(|e| e > 5.0) || l.goals.iter().any(|g| matches!(r.trace(&g.s, &l.pairs), Ok(Trace::Far(..)))) {
                            write!(line, "; at {} Eff{id} {}%, Gain{id} {} dBi", v[0], v[1], v[2]).unwrap();
                            if let Some(s) = r.field(f, p).and_then(|e| e.sag()) {
                                write!(line, ", {s}").unwrap();
                            }
                        }
                    }
                    line
                }
            })
        });
        format!("\n{}{}", what.join(" "), line.unwrap_or_else(|e| format!(" NOT SIMULATED: {e}")))
    };
    // The first shows how large they are.
    let first = one(&sets[0], a);
    out += &first;
    let rest = &sets[1..];
    let size = *size.lock().unwrap();
    let lines = each(rest, size, a, |s, a| if stop() { Err("cancelled".into()) } else { Ok(one(s, a)) })?;
    if stop() {
        return Err("cancelled".into());
    }
    out += &lines.concat();
    let failed = std::iter::once(&first).chain(&lines).filter(|l| l.contains(" NOT SIMULATED: ")).count();
    let mut notes = notes.into_inner().unwrap();
    notes.sort();
    for (n, mut who) in notes {
        // The versions run side by side, in no fixed order.
        who.sort();
        write!(out, "\nwarning{}: {n}", if who.len() == sets.len() { String::new() } else { format!(" ({})", who.join(" | ")) }).unwrap();
    }
    let mut twins: Vec<String> = same.into_inner().unwrap().iter().filter(|s| s.2.len() > 1).map(|s| s.2.values().map(String::as_str).collect::<Vec<_>>().join(" | ")).collect();
    twins.sort_unstable();
    for v in twins {
        write!(out, "\nwarning: the same result: {v}. What differs has no effect here, as when a shape lies on copper already there (cut that away first), or is left out").unwrap();
    }
    if failed == sets.len() { Err(out) } else { Ok(out) }
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct OptimizeArgs {
    design: Value,
    vary: Value,
    goals: Option<Vec<Goal>>,
    pairs: Option<Vec<[u32; 2]>>,
    from_ghz: Option<f64>,
    to_ghz: Option<f64>,
    fidelity: Option<Fidelity>,
    max_s: Option<f64>,
    threads: Option<usize>,
    #[serde(default = "yes")]
    gpu: bool,
}

impl OptimizeArgs {
    /// How each version is solved.
    fn solve(&self, design: Value) -> SimArgs {
        SimArgs { design, set: None, from_ghz: self.from_ghz, to_ghz: self.to_ghz, fidelity: self.fidelity, goals: None, pairs: None, dry_run: false, max_s: None, threads: None, gpu: true, vary_fab: None, once: true, together: false }
    }
}

/// A param to vary: its name, starting value and bounds.
struct Knob {
    name: String,
    /// As the design has it, and where the search starts.
    was: f64,
    from: f64,
    bounds: (f64, f64),
}

impl Knob {
    fn all(vary: &Value, l: &Loaded) -> Result<Vec<Self>, String> {
        let shape = "vary: give a list of params, [\"L\", \"w\"], or bounds for each, {\"L\": [18, 22]}";
        let list: Vec<(String, Option<(f64, f64)>)> = match vary {
            Value::Array(a) => a.iter().map(|k| Some((k.as_str()?.to_owned(), None))).collect::<Option<_>>().ok_or(shape)?,
            Value::Object(o) => o.iter().map(|(k, b)| {
                let b = b.as_array().filter(|b| b.len() == 2).and_then(|b| Some((b[0].as_f64()?, b[1].as_f64()?)));
                Some((k.clone(), Some(b?)))
            }).collect::<Option<_>>().ok_or(shape)?,
            _ => return Err(shape.into()),
        };
        if list.is_empty() || list.len() > 12 {
            return Err(format!("vary takes 1 to 12 params; {}", l.params()));
        }
        if let Some((_, k)) = list.iter().enumerate().find(|(i, k)| list[..*i].iter().any(|o| o.0 == k.0)) {
            return Err(format!("vary lists {} twice", k.0));
        }
        list.into_iter().map(|(name, b)| {
            let v = l.json["params"].get(&name).ok_or_else(|| format!("vary: no param \"{name}\"; {}", l.params()))?;
            let from = v.as_f64().ok_or_else(|| format!("vary: {name} is the expression \"{}\"; vary the params it is made of", v.as_str().unwrap_or("?")))?;
            if b.is_none() && from == 0.0 {
                return Err(format!("vary: {name} is 0, so give its bounds, {{\"{name}\": [low, high]}}"));
            }
            let bounds = b.unwrap_or((from - 0.3 * from.abs(), from + 0.3 * from.abs()));
            if !(bounds.0 < bounds.1) {
                return Err(format!("vary: the bounds of {name} must be [low, high]"));
            }
            // Bounds that leave out the present value ask for another start.
            Ok(Self { name, was: from, from: from.clamp(bounds.0, bounds.1), bounds })
        }).collect()
    }

    /// What a change of 1 stands for.
    fn unit(&self) -> f64 {
        if self.from == 0.0 { self.bounds.1 - self.bounds.0 } else { self.from.abs() }
    }

    /// The param at a relative change, to four digits: finer than any fab.
    fn value(&self, d: f64) -> f64 {
        let v = self.from + d * self.unit();
        if v == 0.0 {
            return v;
        }
        let k = 10f64.powi(3 - v.abs().log10().floor() as i32);
        (v * k).round() / k
    }

    fn change(&self, v: f64) -> f64 {
        (v - self.from) / self.unit()
    }
}

fn optimize(args: &Value, stop: Stop) -> ToolResult {
    let a: OptimizeArgs = args::read(args)?;
    crate::compute::within(a.threads, a.gpu, || optimize_with(a, stop))?
}

fn optimize_with(a: OptimizeArgs, stop: Stop) -> ToolResult {
    let t = std::time::Instant::now();
    let sim = a.solve(Value::Null);
    let mut l = Loaded::new(&a.design)?;
    if let Some(g) = a.goals {
        l.goals = g;
    }
    if let Some(p) = a.pairs {
        l.pairs = p;
    }
    if l.goals.is_empty() {
        return Err("optimize needs goals to work towards, such as [{\"s\": \"S11\", \"from_ghz\": 2.4, \"to_ghz\": 2.5, \"max_db\": -10}]".into());
    }
    l.check_goals()?;
    l.has_ports()?;
    l.settle_band(a.from_ghz, a.to_ghz);
    let knobs = Knob::all(&a.vary, &l)?;
    let band = band_of(Design::parse(&l.json)?.sweep, &sim)?;
    let band = (band.0 / 1e9, band.1 / 1e9);
    if let Some(g) = l.goals.iter().find(|g| g.from_ghz.is_some_and(|f| f < band.0 * (1.0 - 1e-9) || f > band.1 * (1.0 + 1e-9)) || g.to_ghz.is_some_and(|f| f > band.1 * (1.0 + 1e-9) || f < band.0 * (1.0 - 1e-9))) {
        return Err(format!("goal {} reaches outside the band, {} to {} GHz. Widen from_ghz and to_ghz or the sweep, or send goals without it", g.s, results::six(band.0), results::six(band.1)));
    }
    let n = knobs.len();
    let max_s = a.max_s.unwrap_or(120.0);
    let left = || max_s - t.elapsed().as_secs_f64();
    let runs = std::sync::atomic::AtomicUsize::new(0);
    let build = |at: &[f64]| l.set(&knobs.iter().zip(at).map(|(k, d)| (k.name.clone(), json!(k.value(*d)))).collect());
    // Rounded as it will be simulated.
    let snap = |at: &[f64]| knobs.iter().zip(at).map(|(k, d)| k.change(k.value(*d))).collect::<Vec<f64>>();
    let try_at = |at: &[f64], sim: &SimArgs| -> Result<Results, String> {
        let Run::Done { r, cached, .. } = run(&build(at)?, sim, left(), stop)? else { unreachable!("not a dry run") };
        runs.fetch_add(usize::from(!cached), std::sync::atomic::Ordering::Relaxed);
        Ok(r)
    };
    let go = |at: &[f64]| try_at(at, &sim);

    let start = go(&vec![0.0; n])?;
    start.check_pairs(&l.pairs)?;
    let mut search = Search::new(&start, &l.goals, &l.pairs)?;
    let (once, size) = (start.seconds, start.size());
    let big = size.0 >= SMALL || size.1 * n as f64 > crate::compute::memory().max(crate::compute::ALWAYS);
    // Working on the worst miss may lose goals that were met. Without a full solution, the point
    // that meets most is worth more.
    let met = |r: &Results| l.goals.iter().filter(|g| r.margin(g, &l.pairs).is_ok_and(|m| m.0 >= 0.0)).count();
    let first = (met(&start), search.merit(&start));
    let mut best = search.point(vec![0.0; n], start);
    let bounds: Vec<(f64, f64)> = knobs.iter().map(|k| (k.change(k.bounds.0), k.change(k.bounds.1))).collect();
    let mut why = String::new();
    const SHORT: &str = "stopped by max_s; raise it, or send the design handle below to go on from here";
    // Nudge each param, whichever way there is room and the layout stays valid.
    let nudge = |from: &[f64], by: f64, i: usize, sim: &SimArgs| {
        let mut e = "its bounds leave no room".into();
        // Narrow bounds are no reason to give up.
        let by = by.min(0.7 * (bounds[i].1 - from[i]).max(from[i] - bounds[i].0));
        for by in [by, -by] {
            let mut at = from.to_vec();
            at[i] = (from[i] + by).clamp(bounds[i].0, bounds[i].1);
            let at = snap(&at);
            if (at[i] - from[i]).abs() < 0.3 * by.abs() {
                continue;
            }
            match try_at(&at, sim) {
                Ok(r) => return Ok((at[i] - from[i], r)),
                Err(x) => e = x,
            }
        }
        Err(format!("cannot change {}: {e}", knobs[i].name))
    };
    // One after another when each fills the machine by itself.
    let learn = |search: &mut Search, best: &Point, by: f64| -> Result<(), String> {
        let learned = each(&(0..n).collect::<Vec<_>>(), size, &sim, |i, sim| nudge(&best.at, by, *i, sim));
        search.forget();
        learned?.iter().for_each(|(step, r)| search.learn(best, r, *step));
        Ok(())
    };
    let late = |e: String| if stop() { Err(e) } else if e.contains("over max_s") || e.contains(BUSY) { Ok(SHORT.into()) } else { Ok(e) };
    // Large boards settle for less. By size and not by the clock, so that a slow or busy computer
    // ends with the same design.
    let enough = if size.0 < SMALL { 3.0 } else { 0.5 };
    let round = if once > 3.0 { once * n as f64 } else { 2.0 * once };
    let start = search.worst(&best);
    if start < enough {
        if round > left() {
            why = format!("{n} params need about {:.0} s to learn from; raise max_s, vary fewer or use fidelity \"sketch\"", round);
        } else if let Err(e) = learn(&mut search, &best, 0.02) {
            // What was found so far is worth reporting.
            why = late(e)?;
        }
    }
    let (mut reach, mut stuck, mut fresh) = (0.1, 0, true);
    let mut most = (met(&best.r), best.at.clone());
    while why.is_empty() && search.worst(&best) < enough {
        if stop() {
            return Err("cancelled".into());
        }
        let (at, expect) = search.propose(&best, reach, &bounds);
        let at = snap(&at);
        let (worst, more) = (search.worst(&best), expect - best.score);
        // Hardly anything to win, as far as the model knows.
        if worst >= 0.0 && more < 0.2 || more < 0.05 || at == best.at || stuck >= 3 {
            if fresh || worst >= 0.0 && big {
                break;
            }
            if left() < 2.0 * round {
                why = SHORT.into();
                break;
            }
            if let Err(e) = learn(&mut search, &best, 0.01) {
                why = late(e)?;
                break;
            }
            (reach, stuck, fresh) = (0.05, 0, true);
            continue;
        }
        if left() < 1.3 * once {
            why = SHORT.into();
            break;
        }
        let r = match go(&at) {
            Ok(r) => r,
            // Such as copper that now touches: stay closer.
            Err(e) if stop() => return Err(e),
            Err(e) if e.contains("over max_s") || e.contains(BUSY) => {
                why = SHORT.into();
                break;
            }
            Err(_) => {
                reach *= 0.4;
                stuck += 1;
                continue;
            }
        };
        search.correct(&best, &at, &r);
        let new = search.point(at, r);
        search.renew(&mut best);
        let now = met(&new.r);
        if now > most.0 || now == most.0 && new.score > best.score {
            most = (now, new.at.clone());
        }
        let won = new.score - best.score;
        reach *= if won > 0.6 * more { 1.6 } else if won > 0.2 * more { 1.0 } else { 0.4 };
        if won > 0.0 {
            (stuck, best, fresh) = (0, new, false);
        } else {
            stuck += 1;
        }
        // Small boards are nudged side by side, so learning afresh costs the time of one run.
        if won < 0.2 * more && !fresh && !big && left() > 2.0 * round {
            if let Err(e) = learn(&mut search, &best, 0.01) {
                why = late(e)?;
                break;
            }
            (reach, stuck, fresh) = (reach.clamp(0.03, 0.1), 0, true);
        }
    }
    if most.0 > met(&best.r) {
        // Stored, so this costs nothing.
        let r = go(&most.1)?;
        best = search.point(most.1, r);
    }
    if best.at.iter().any(|d| *d != 0.0) && (met(&best.r), search.merit(&best.r)) < first {
        let r = go(&vec![0.0; n])?;
        best = search.point(vec![0.0; n], r);
    }
    let short = l.goals.iter().filter_map(|g| Some((-best.r.margin(g, &l.pairs).ok()?.0, g))).filter(|x| x.0 > if x.1.min_pct.is_some() { 10.0 } else { 5.0 }).max_by(|a, b| a.0.total_cmp(&b.0));
    let changed: Vec<String> = knobs.iter().zip(&best.at).filter(|(k, d)| **d != 0.0 || k.from != k.was).map(|(k, d)| format!("{} {} -> {}", k.name, num(k.was), num(k.value(*d)))).collect();
    // The search does not look past the end of the sweep, where a goal may reach.
    let sure = l.goals.iter().all(|g| Worst::new(&best.r, g, &l.pairs).is_ok_and(|w| !w.near()));
    let mut out = format!("{} after {} simulations, {} s", if !changed.is_empty() { changed.join(", ") } else if start >= enough { format!("goals already met{}; nothing changed", if sure { " with room to spare" } else { ", but not surely, see below" }) } else { "nothing better found".into() }, runs.load(std::sync::atomic::Ordering::Relaxed), num(t.elapsed().as_secs_f64()));
    let at_edge: Vec<&str> = knobs.iter().zip(&best.at).zip(&bounds).filter(|((_, d), b)| (**d - b.0).min(b.1 - **d) < 2e-3).map(|((k, _), _)| k.name.as_str()).collect();
    if !at_edge.is_empty() && search.worst(&best) < 0.0 {
        write!(out, "\n{} reached its bound; widen it to go further", at_edge.join(", ")).unwrap();
    }
    if !why.is_empty() {
        write!(out, "\n{why}").unwrap();
    } else if let Some((by, g)) = short.filter(|_| at_edge.is_empty()) {
        write!(out, "\nthe goals are out of reach from here, {} by {by:.0} {}: change the layout itself, or look for a better start with simulate and a list of sets that are far apart", g.s, if g.min_pct.is_some() { "%" } else { "dB" }).unwrap();
    }
    if search.learned() == n {
        let labels = l.labels();
        write!(out, "\nmargin per +1%:").unwrap();
        for (i, k) in knobs.iter().enumerate() {
            let list: Vec<String> = search.sensitivity(&best, i).iter().zip(&labels).map(|((up, down), g)| format!("{g} {up:+.2}{}", down.map_or(String::new(), |d| format!(" ({d:+.2} at -1%)")))).collect();
            write!(out, "{} {} {}{}", if i == 0 { "" } else { ";" }, k.name, list.join(" "), if search.idle(i) { " (no effect at all: nothing that matters in the layout uses it)" } else { "" }).unwrap();
        }
    }
    let v = build(&best.at)?;
    let id = l.store(&v);
    let fidelity = a.fidelity.unwrap_or(Fidelity::Design);
    let key = result_key(&v, best.r.asked, fidelity, (fidelity == Fidelity::Signoff).then_some(1.0));
    write!(out, "\n{}", full_report(&l, &best.r, &key, &id, true, "")?).unwrap();
    if fidelity == Fidelity::Signoff {
        write!(out, "\nsignoff on one mesh, so whether it converges is not checked: simulate {id} with fidelity signoff for a verdict").unwrap();
    }
    Ok(out)
}

/// The traces worth a line by default: pairs if given, else reflections and forward paths.
fn overview(r: &Results, pairs: &[[u32; 2]]) -> Vec<Trace> {
    if !pairs.is_empty() {
        let n = pairs.len();
        let mut t: Vec<Trace> = (0..n).map(|i| Trace::Mixed(('d', i), ('d', i))).collect();
        for i in 1..n {
            t.push(Trace::Mixed(('d', i), ('d', 0)));
            t.push(Trace::Mixed(('c', i), ('d', 0)));
        }
        return t;
    }
    let n = r.ports.len();
    let mut t: Vec<Trace> = (0..n).map(|i| Trace::Single(i, i)).collect();
    let mut cross: Vec<Trace> = (0..n).flat_map(|j| (j + 1..n).map(move |i| Trace::Single(i, j))).collect();
    // With many ports show the strongest paths only.
    let mid = r.matrix(0.5 * (r.band.0 + r.band.1));
    cross.sort_by(|a, b| results::db(r.value(&mid, *b, &[])).total_cmp(&results::db(r.value(&mid, *a, &[]))));
    cross.truncate(6);
    cross.sort_by_key(|t| if let Trace::Single(i, j) = t { (*j, *i) } else { (0, 0) });
    t.truncate(6);
    t.extend(cross);
    t
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct QueryArgs {
    result: String,
    #[serde(default)]
    s: Vec<String>,
    #[serde(default)]
    at_ghz: Vec<f64>,
    from_ghz: Option<f64>,
    to_ghz: Option<f64>,
    points: Option<usize>,
    format: Option<String>,
    #[serde(default)]
    goals: Vec<Goal>,
    #[serde(default)]
    pairs: Vec<[u32; 2]>,
    export: Option<String>,
    pattern: Option<PatternArgs>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct PatternArgs {
    /// Port, or several with an amplitude and phase each.
    #[serde(default)]
    port: Option<u32>,
    #[serde(default)]
    drive: Vec<(u32, f64, f64)>,
    at_ghz: f64,
    #[serde(default)]
    phi: Vec<f64>,
    step: Option<f64>,
    export: Option<String>,
}

fn pattern(r: &Results, a: &PatternArgs) -> ToolResult {
    let f = r.clip(Some(a.at_ghz), Some(a.at_ghz))?.0;
    let find = |id: u32| r.ports.iter().position(|p| p.0 == id).ok_or(format!("no port {id}; ports are {:?}", r.ports.iter().map(|p| p.0).collect::<Vec<_>>()));
    let one = a.port.or(if a.drive.is_empty() { r.ports.first().map(|p| p.0) } else { None });
    if let Some((k, d)) = a.drive.iter().enumerate().take(r.ports.len() + 1).find(|(k, d)| a.drive[..*k].iter().any(|e| e.0 == d.0)) {
        return Err(format!("pattern: drive[{k}] lists port {} again; give each port once, as [port, amplitude, phase]", d.0));
    }
    let mut waves: Vec<(usize, faer::c64)> = match (one, a.drive.is_empty()) {
        (Some(p), true) => vec![(find(p)?, faer::c64::new(1.0, 0.0))],
        (None, false) => a.drive.iter().map(|(p, amp, deg)| Ok((find(*p)?, faer::c64::from_polar(*amp, deg.to_radians())))).collect::<Result<_, String>>()?,
        _ => return Err("pattern: give port or drive, not both".into()),
    };
    let sent = waves.iter().map(|w| w.1.norm_sqr()).sum::<f64>().sqrt();
    if !(sent > 0.0 && sent.is_finite()) {
        return Err("drive: amplitudes are zero".into());
    }
    waves.iter_mut().for_each(|w| w.1 /= sent);
    if !r.whole() {
        return Err("the pattern was dropped from the cache; simulate again".into());
    }
    let Some(p) = r.pattern().filter(|p| waves.iter().any(|w| p.has(w.0))) else {
        return Err("no pattern was kept, as this radiates under 1% of the power it takes in".into());
    };
    let mut out = String::new();
    let (e, scale) = if let [(port, _)] = waves[..] {
        out += &r.radiation(port, f);
        (p.field(&r.fit.weights(f), &waves), r.gain_scale(f, port))
    } else {
        let even: Vec<_> = waves.iter().map(|w| (w.0, w.1 * r.in_step(f, w.0))).collect();
        let e = p.field(&r.fit.weights(f), &even);
        // Waves returning to the ports, from all that are driven.
        let (n, m) = (r.ports.len(), r.matrix(f));
        let back: f64 = (0..n).map(|i| waves.iter().map(|w| m[i * n + w.0] * w.1).sum::<faer::c64>().norm_sqr()).sum();
        let taken = r.taken(f, 1.0 - back, e.power());
        let gain = 4.0 * std::f64::consts::PI / taken;
        write!(out, "driven together at {} GHz: Eff {:.0}%, Total {:.0}% with mismatch and coupling; Gain {:.1} dBi {}", num(f / 1e9), 100.0 * e.power() / taken, 100.0 * e.power(), antenna::dbi(e.peak().0 * gain), e.describe()).unwrap();
        if e.power() > 1.02 * taken + 1e-4 {
            write!(out, "\nwarning: this radiates more than the {:.2}% of the power that the ports take in; do not trust it", 100.0 * taken).unwrap();
        }
        (e, gain)
    };
    if a.phi.len() > 72 {
        return Err(format!("pattern: {} cuts are too many; give at most 72 angles in phi, or export to get the whole pattern", a.phi.len()));
    }
    let step = a.step.unwrap_or(15.0).clamp(1.0, 90.0);
    let phi = if a.phi.is_empty() { vec![0.0, 90.0] } else { a.phi.clone() };
    write!(out, "\ngain in dBi; negative theta is the side of phi + 180\n{}", e.cuts(&phi, step, !r.shut[1], scale)).unwrap();
    if let Some(path) = &a.export {
        write!(out, "\n{}", save(path, &e.csv(scale))?).unwrap();
    }
    Ok(out)
}

/// Write a file that was asked for, and say if there was one already.
fn save(path: &str, text: &str) -> ToolResult {
    let p = std::path::Path::new(path);
    if path.trim().is_empty() || path.ends_with(['/', std::path::MAIN_SEPARATOR]) || p.is_dir() {
        return Err(format!("export: \"{path}\" is a folder; give the name of a file"));
    }
    let word = if p.exists() { "replaced" } else { "wrote" };
    let path = design::whole(path);
    std::fs::write(p, text).map_err(|e| format!("cannot write {path}: {e}"))?;
    Ok(format!("{word} {path}"))
}

/// Write a design as people do: a line for each layer, shape, via and so on.
fn save_design(v: &Value, path: &str) -> ToolResult {
    let known = ["units", "params", "stackup", "copper", "vias", "parts", "ports", "sweep", "pairs", "goals", "dc"];
    let all = v.as_object().ok_or("not a design")?;
    let keys = known.into_iter().filter(|k| all.contains_key(*k)).chain(all.keys().map(String::as_str).filter(|k| !known.contains(k)));
    let list: Vec<String> = keys.map(|k| match &all[k] {
        Value::Array(a) if a.iter().any(Value::is_object) => format!("  \"{k}\": [\n    {}\n  ]", a.iter().map(Value::to_string).collect::<Vec<_>>().join(",\n    ")),
        x => format!("  \"{k}\": {x}"),
    }).collect();
    Ok(save(path, &format!("{{\n{}\n}}\n", list.join(",\n")))? + " with the design")
}

fn query(args: &Value) -> ToolResult {
    let a: QueryArgs = args::read(args)?;
    let wanted = a.export.as_ref().filter(|p| p.ends_with(".json"));
    let more = !a.s.is_empty() || !a.at_ghz.is_empty() || a.format.is_some() || a.from_ghz.is_some() || a.to_ghz.is_some() || a.points.is_some() || !a.goals.is_empty() || a.pattern.is_some();
    if let (Some(path), true) = (wanted, store::is_id(&a.result, 'd')) {
        return Ok(save_design(&store::get(&a.result)?, path)? + if more || !a.pairs.is_empty() { "; the rest was ignored, as only a result (r_...) has S" } else { "" });
    }
    if !store::is_id(&a.result, 'r') {
        return Err("result must be a handle (r_...) from simulate; with export to a .json file also a design (d_...)".into());
    }
    let r = results::from_value(store::get(&a.result)?)?;
    if let Some(path) = wanted {
        let done = save_design(&store::get(&r.design)?, path)?;
        // A result knows its design, not what was asked of it.
        let done = done + "; goals and pairs do not go with a result, so to keep them export the design handle (d_...) from the same answer";
        return Ok(done + if more { "; the rest was ignored, so ask for that in a call without export" } else { "" });
    }
    r.check_pairs(&a.pairs)?;
    let mut out: Vec<String> = vec![];
    if let Some(path) = &a.export {
        let ext = format!(".s{}p", r.ports.len());
        if path.trim().is_empty() || path.ends_with(['/', std::path::MAIN_SEPARATOR]) {
            return Err(format!("export: \"{path}\" is a folder; give the name of a file"));
        }
        // One for another number of ports would mislead whoever reads it.
        let name = path.rsplit_once('.').filter(|(_, e)| e.len() > 2 && e.starts_with(['s', 'S']) && e.ends_with(['p', 'P']) && e[1..e.len() - 1].bytes().all(|b| b.is_ascii_digit())).map_or(path.as_str(), |x| x.0);
        let path = if path.to_lowercase().ends_with(&ext) { path.clone() } else { format!("{name}{ext}") };
        let band = r.clip(a.from_ghz, a.to_ghz)?;
        let (points, most) = (a.points.unwrap_or(401), 5_000_000 / r.ports.len().pow(2));
        if points > most {
            return Err(format!("a file of {points} points for {} ports would be too large; give points of at most {most}", r.ports.len()));
        }
        out.push(save(&path, &r.touchstone(points.max(2), band))? + if r.alike() { "" } else { ", all ports referred to 50 ohm, as the format has one impedance for all; S here goes by the z0 of each" });
    }
    for g in &a.goals {
        out.push(if r.covers(g) { r.goal(g, &a.pairs)?.0 } else { outside(g) });
    }
    if let Some(p) = &a.pattern {
        out.push(pattern(&r, p)?);
    }
    let table = !a.s.is_empty() || !a.at_ghz.is_empty() || a.format.is_some() || a.export.is_none() && (a.from_ghz.is_some() || a.to_ghz.is_some());
    if table || out.is_empty() {
        let traces = if a.s.is_empty() { overview(&r, if a.format.as_deref() == Some("z") { &[] } else { &a.pairs }) } else { a.s.iter().map(|s| r.trace(s, &a.pairs)).collect::<Result<_, _>>()? };
        let format = a.format.as_deref().unwrap_or("db");
        let traces: Vec<Trace> = if format == "z" && a.s.is_empty() { traces.into_iter().filter(|t| matches!(t, Trace::Single(i, j) if i == j)).collect() } else { traces };
        let n = a.points.unwrap_or(11).clamp(2, 101);
        let cells = traces.len() * if a.at_ghz.is_empty() { n } else { a.at_ghz.len() };
        if cells > 5000 {
            return Err(format!("a table of {cells} values is too long to read; ask for less, or export a Touchstone file"));
        }
        if a.points.is_some_and(|p| p > 101) && a.export.is_none() {
            out.push("a table has at most 101 points; for more export a Touchstone file".into());
        }
        if !a.at_ghz.is_empty() && (a.from_ghz.is_some() || a.to_ghz.is_some() || a.points.is_some() && a.export.is_none()) {
            out.push("at_ghz decides on the frequencies; from_ghz, to_ghz and points were ignored".into());
        }
        let mut fs: Vec<f64> = vec![];
        for f in &a.at_ghz {
            fs.push(r.clip(Some(*f), Some(*f))?.0);
        }
        if fs.is_empty() {
            let (f0, f1) = r.clip(a.from_ghz, a.to_ghz)?;
            fs = if f0 == f1 { vec![f0] } else { (0..n).map(|i| f0 + (f1 - f0) * i as f64 / (n - 1) as f64).collect() };
        }
        out.push(r.table(&traces, &a.pairs, &fs, format)?);
    }
    // A verdict or a file stands on all that is known about the result, a table is one of many.
    let all = !a.goals.is_empty() || a.export.is_some();
    out.extend(r.convergence().filter(|_| all || r.check.as_ref().is_some_and(|c| !c.settled())));
    out.extend(r.notes.iter().filter(|n| all || n.contains("do not trust")).map(|n| format!("warning: {n}")));
    Ok(out.join("\n"))
}

/// Voltage drop. Everything but design and set goes into the design as `dc`, so it stays with the handle.
/// The design that `dc` works on, with its other arguments inside, and its goals.
fn rail(args: &Value) -> Result<(Loaded, Value), String> {
    let mut a = args.as_object().cloned().unwrap_or_default();
    let l = Loaded::new(&a.remove("design").ok_or("missing field `design`")?)?;
    let set = a.remove("set").unwrap_or(json!({}));
    let mut v = l.set(set.as_object().ok_or("set: for dc it is one object of params, like {\"w\": 2}")?)?;
    if !a.is_empty() {
        let own = v.as_object_mut().ok_or("a design is a JSON object")?.entry("dc").or_insert(json!({}));
        own.as_object_mut().ok_or("dc in the design must be an object")?.extend(a);
    }
    Ok((l, v))
}

fn dc(args: &Value, stop: Stop) -> ToolResult {
    let (l, v) = rail(args)?;
    let id = l.store(&v);
    if v["dc"].get("terminals").is_none() {
        let params = if v.get("params").is_some() { format!(". {}", Loaded { json: v, goals: vec![], pairs: vec![] }.params()) } else { String::new() };
        return Err(format!("design {id}: give terminals, where current enters and leaves: a source with v and loads with a, each with at and layer{params}"));
    }
    let t = std::time::Instant::now();
    let text = conduction::run(&v, stop).map_err(|e| format!("design {id}: {e}"))?;
    let now = Loaded { json: v, goals: vec![], pairs: vec![] };
    let params = if now.json.get("params").is_some() { format!("\n{}", now.params()) } else { String::new() };
    Ok(format!("design {id}, {} s{params}\n{text}", num((t.elapsed().as_secs_f64() * 100.0).ceil() / 100.0)))
}

/// Two figures, for what is only an estimate.
fn about(v: f64) -> String {
    let k = 10f64.powi(v.abs().max(1e-300).log10().floor() as i32 - 1);
    num((v / k).round() * k)
}

/// Four significant figures without trailing zeros.
pub fn num(v: f64) -> String {
    if v == 0.0 || !v.is_finite() {
        return v.to_string();
    }
    let digits = (3 - v.abs().log10().floor() as i32).clamp(0, 9) as usize;
    let s = format!("{v:.digits$}");
    if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').into() } else { s }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn command_for_every_install() {
        assert_eq!(command("/opt/yaems-linux-x64/yaems"), "/opt/yaems-linux-x64/yaems");
        assert_eq!(command("C:\\My Tools\\yaems.exe"), "\"C:\\My Tools\\yaems.exe\"");
        let npx = format!("npx -y @remdemango/yaems@{}", env!("CARGO_PKG_VERSION"));
        assert_eq!(command("/home/me/.npm/_npx/ab12/node_modules/yaems-linux-x64/yaems"), npx);
        assert_eq!(command("C:\\npm\\node_modules\\yaems-win32-x64\\yaems.exe"), npx);
        // With room for long paths.
        assert!(GUIDE.len() < 1850, "{}", GUIDE.len());
    }

    /// One file with the stackup of a fab, in units of its own, serves every design, and is stored with each.
    #[test]
    fn stackup_from_a_file_or_handle() {
        let dir = std::env::temp_dir().join(format!("yaems-stackup-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mil = json!({"units": "mil", "stackup": [{"copper": "top", "t": 1.4, "rough_um": 2}, {"er": 4.1, "h": 10}, {"copper": "gnd", "plane": true}]});
        std::fs::write(dir.join("fab.json"), mil.to_string()).unwrap();
        let board = json!({"stackup": "fab.json", "copper": [{"layer": "top", "path": [[0, 0], [9, 0]], "width": 0.5}], "ports": [{"id": 1, "at": [0, 0], "layer": "top", "ref": "gnd"}]});
        std::fs::write(dir.join("board.json"), board.to_string()).unwrap();
        let full = bare(&json!(dir.join("board.json"))).unwrap();
        let near = |k: usize, f: &str, v: f64| assert!((full["stackup"][k][f].as_f64().unwrap() - v).abs() < 1e-9, "{full}");
        near(0, "t", 0.03556);
        near(0, "rough_um", 2.0);
        near(1, "h", 0.254);
        let (_, handle) = load_stackup(&json!(dir.join("fab.json")), 1.0).unwrap();
        let mut other = board.clone();
        other["stackup"] = json!(handle);
        assert_eq!(bare(&other).unwrap(), full);
        other["stackup"] = json!("no such file.json");
        assert!(bare(&other).unwrap_err().starts_with("stackup: cannot read"));
        // The file beside the one that names it, also in arguments and in a design that is named as stackup.
        let sub = dir.join("sub");
        std::fs::create_dir_all(&sub).unwrap();
        let thin = json!([{"copper": "top"}, {"er": 4.1, "h": 0.1}, {"copper": "gnd", "plane": true}]);
        std::fs::write(sub.join("fab.json"), thin.to_string()).unwrap();
        std::fs::write(sub.join("board.json"), board.to_string()).unwrap();
        std::fs::write(dir.join("other.json"), json!({"stackup": "sub/board.json"}).to_string()).unwrap();
        let mut args = json!({"design": board, "stackup": "fab.json"});
        settle_stackup(&mut args, sub.join("args.json").to_str().unwrap()).unwrap();
        assert_eq!(bare(&args["design"]).unwrap()["stackup"], thin);
        assert_eq!(load_stackup(&args["stackup"], 1.0).unwrap().0.0.len(), 3);
        for v in [json!({"design": sub.join("board.json")}), json!({"stackup": dir.join("other.json")}), args] {
            assert_eq!(stackup_file(&v).unwrap(), sub.join("fab.json").display().to_string().replace('\\', std::path::MAIN_SEPARATOR_STR));
        }
        // Faults of the file carry its name.
        for (text, say) in [(r#"[{"copper": "top"}, {"er": 4, "h": 0}]"#, "stackup[1].h"), (r#"{"units": "mils", "stackup": []}"#, "unknown units"), ("// 2 layers\n[]", "no comments"), (r#"{"stackup": "bad.json"}"#, "in a circle")] {
            std::fs::write(dir.join("bad.json"), text).unwrap();
            other["stackup"] = json!(dir.join("bad.json"));
            let e = bare(&other).unwrap_err();
            assert!(e.contains("bad.json") && e.contains(say), "{e}");
        }
        std::fs::remove_dir_all(dir).unwrap();
    }

    /// Agents took margins for values, lost the band between calls and did not notice params without
    /// effect.
    #[test]
    fn lists_show_values_and_what_has_no_effect() {
        let d = json!({"params": {"L": 8.0, "in": 1.0}, "stackup": [{"copper":"top"},{"er":4.3,"tand":0.02,"h":0.5},{"copper":"gnd","plane":true}],
            "copper": [{"layer":"top","path":[[0,0],["L",0]],"width":0.95},{"layer":"top","rect":[0,-0.3,"in",0.3]}],
            "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":["L",0],"layer":"top","ref":"gnd"}]});
        let goals = json!([{"s":"S21","from_ghz":2,"to_ghz":3,"min_db":-1},{"s":"S21","from_ghz":3.5,"to_ghz":4,"max_db":-20}]);
        let out = call("simulate", &json!({"design": d, "goals": goals, "set": [{"in": 2}, {"in": 3}, {"L": 9}], "fidelity": "sketch"}), &|| false).unwrap().unwrap();
        assert!(out.contains("S21[2-3] >= -1, S21[3.5-4] <= -20") && out.contains("1/2 pass: S21[2-3] -0.1 at 3 ok, S21[3.5-4] -0.1 at 3.5 FAIL"), "{out}");
        assert!(out.contains("the same result: in=") && !out.contains("L=9 |"), "{out}");
        let id = out.split("L=9 ").nth(1).unwrap().split(' ').next().unwrap().to_owned();
        let out = call("simulate", &json!({"design": id, "from_ghz": 2, "to_ghz": 3, "fidelity": "sketch"}), &|| false).unwrap().unwrap();
        assert!(out.contains("goals: 1/2 pass, 1 not checked") && out.contains("S21 3.5-4 GHz: not checked"), "{out}");
    }

    /// A coil and a capacitor to ground, so sharp that a sweep from 10 MHz to 10 GHz once passed by.
    #[test]
    fn sharp_resonances_are_not_passed_by() {
        let d = json!({"stackup": [{"copper":"top"},{"er":3.66,"tand":0.0037,"h":0.508},{"copper":"gnd","plane":true}],
            "copper": [{"layer":"top","net":"A","path":[[0,0],[30,0]],"width":1.07},{"layer":"top","net":"M","rect":[14.7,1.035,15.3,1.6]},{"layer":"top","net":"GND","rect":[14.7,2.1,15.3,2.9]}],
            "vias": [{"at":[15,2.6],"drill":0.3,"net":"GND"}],
            "parts": [{"layer":"top","from":[15,0.535],"to":[15,1.035],"l_nh":680,"q":50},{"layer":"top","from":[15,1.6],"to":[15,2.1],"c_pf":2.2}],
            "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[30,0],"layer":"top","ref":"gnd"}]});
        let worst = |a: f64, b: f64| {
            let out = call("simulate", &json!({"design": d, "from_ghz": a, "to_ghz": b, "goals": [{"s":"S21","min_db":-4}], "fidelity": "sketch"}), &|| false).unwrap().unwrap();
            out.split("FAIL worst ").nth(1).unwrap_or_else(|| panic!("{out}")).split(' ').next().unwrap().parse::<f64>().unwrap()
        };
        let (wide, near) = (worst(0.01, 10.0), worst(0.1, 0.15));
        assert!(near < -9.0 && (wide - near).abs() < 0.2, "{wide} {near}");
    }

    /// Nothing may be called good that the answer itself says is not known, nor lose its warnings.
    /// Each limit of a goal has an error of its own, also at the very end of the sweep, and a trap swept
    /// no higher than it resonates is meshed as finely as one that is.
    #[test]
    fn errors_hold_where_little_is_known() {
        let ask = |tool: &str, a: Value| call(tool, &a, &|| false).unwrap().unwrap();
        let d = design::read("tests/boards/hairpin/design.json").unwrap();
        let mut edge = design::read("examples/hairpin.json").unwrap();
        edge["sweep"] = json!({"from_ghz": 2.4, "to_ghz": 2.4835});
        let out = ask("simulate", json!({"design": edge, "goals": [{"s":"S21","min_db":-9.9}]}));
        assert!(out.contains("1 of these by less than this mesh may be off") && out.contains("but this mesh may be off by 3."), "{out}");
        let out = ask("simulate", json!({"design": d, "from_ghz": 2.4, "to_ghz": 2.4, "goals": [{"s":"S21","min_db":-9.9}]}));
        assert!(out.contains("one frequency does not show how steep"), "{out}");
        let off = |goals: Value| { let o = ask("simulate", json!({"design": d, "goals": goals})); o.split(">= -8.4 dB: ").nth(1).unwrap().lines().next().unwrap().to_owned() };
        let band = |g: Value| { let mut g = g; (g["s"], g["from_ghz"], g["to_ghz"]) = (json!("S21"), json!(2.3), json!(2.4835)); json!([g]) };
        let alone = off(band(json!({"min_db": -8.4})));
        assert!(alone == off(band(json!({"min_db": -8.4, "max_db": -1}))), "{alone}");
        let trap = json!({"stackup": [{"copper": "top"}, {"er": 3.66, "tand": 0.0037, "h": 0.508}, {"copper": "gnd", "plane": true}], "copper": [{"layer": "top", "net": "A", "path": [[0, 0], [10, 0]], "width": 1.07}, {"layer": "top", "net": "A", "rect": [9, -1.2, 10, 1.2]}, {"layer": "top", "net": "B", "rect": [10.6, -1.2, 11.6, 1.2]}, {"layer": "top", "net": "B", "path": [[10.6, 0], [20, 0]], "width": 1.07}], "parts": [{"layer": "top", "from": [10, 0.8], "to": [10.6, 0.8], "l_nh": 2, "q": 80}, {"layer": "top", "from": [10, -0.8], "to": [10.6, -0.8], "c_pf": 10}], "ports": [{"id": 1, "at": [0, 0], "layer": "top", "ref": "gnd"}, {"id": 2, "at": [20, 0], "layer": "top", "ref": "gnd"}], "goals": [{"s": "S21", "from_ghz": 0.865, "to_ghz": 0.885, "max_db": -12}], "sweep": {"from_ghz": 0.5, "to_ghz": 1.5}});
        let low = ask("simulate", json!({"design": trap}));
        assert!(low.contains("FAIL worst -2.9"), "{low}");
        // Of two goals the one out of the band says so, and the other is still checked.
        let r = low[7..17].to_owned();
        let out = ask("query", json!({"result": r, "goals": [{"s":"S21","from_ghz":3,"to_ghz":4,"max_db":-3}, {"s":"S21","from_ghz":0.6,"to_ghz":0.7,"min_db":-3}]}));
        assert!(out.contains("S21 3-4 GHz: not checked") && out.contains("S21 0.6-0.7 GHz >= -3 dB: PASS"), "{out}");
    }

    #[test]
    fn goals_have_names_that_tell_them_apart() {
        let of = |g: Value| Loaded::new(&json!({"goals": g})).unwrap().labels();
        assert_eq!(of(json!([{"s":"S11","max_db":-10}, {"s":"S21","to_ghz":2,"min_db":-1}, {"s":"S21","from_ghz":4.8,"max_db":-20}, {"s":"S21","from_ghz":3,"to_ghz":4,"max_db":-20}])), ["S11", "S21[to 2]", "S21[from 4.8]", "S21[3-4]"]);
        assert_eq!(of(json!([{"s":"S21","max_db":-1}, {"s":"S21","min_db":-3.5}])), ["S21<=-1", "S21>=-3.5"]);
    }

    #[test]
    fn answers_say_what_they_do_not_know() {
        let ask = |tool: &str, a: Value| call(tool, &a, &|| false).unwrap().unwrap_or_else(|e| e);
        let d = design::read("examples/hairpin.json").unwrap();
        let goal = |min: f64| json!([{"s":"S21","from_ghz":2.4,"to_ghz":2.4835,"min_db":min}]);
        // On the slope of a filter the mesh matters.
        let out = ask("simulate", json!({"design": d, "goals": goal(-11.0), "fidelity": "signoff"}));
        assert!(out.contains("goals: 0/1 pass, 1 too close to call") && out.contains(">= -11 dB: TOO CLOSE TO CALL, worst -") && out.contains(" +-"), "{out}");
        let r = out.split(' ').nth(1).unwrap().trim_end_matches(',').to_owned();
        assert!(ask("simulate", json!({"design": d, "goals": goal(-20.0), "fidelity": "signoff"})).contains("goals: 1/1 pass\n"));
        // The same through a query and in a list.
        let out = ask("query", json!({"result": r, "goals": goal(-11.0)}));
        assert!(out.contains("TOO CLOSE") && out.contains("onverged: from "), "{out}");
        let out = ask("simulate", json!({"design": d, "goals": goal(-8.6), "set": [{"s12": 0.48}, {"s12": 0.47}]}));
        assert!(out.contains(" ok, but close;"), "{out}");
        let out = ask("simulate", json!({"design": d, "goals": goal(-20.0), "set": [{"s12": 0.48}, {"s12": 0.47}], "fidelity": "signoff"}));
        assert!(out.contains("one mesh each"), "{out}");
        // Not the first mesh alone, which the list stored.
        let out = ask("simulate", json!({"design": d, "set": {"s12": 0.47}, "fidelity": "signoff", "dry_run": true}));
        assert!(out.contains("valid: "), "{out}");
        // A warning of one version, and all of them wrong.
        let thick = json!({"params": {"L": 20}, "stackup": [{"copper":"top"},{"er":4.3,"tand":0,"h":3.2},{"copper":"gnd","plane":true}], "copper": [{"layer":"top","path":[[0,0],["L",0]],"width":6}],
            "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":["L",0],"layer":"top","ref":"gnd"}], "sweep": {"from_ghz":1,"to_ghz":9.3}});
        let out = ask("simulate", json!({"design": thick, "goals": [{"s":"S21","min_db":-60}], "set": [{"L": 20}, {"L": 21}], "fidelity": "sketch"}));
        assert!(out.contains("1/1 pass, but do not trust that") && out.contains("\nwarning (L=20): result creates power"), "{out}");
        assert!(call("simulate", &json!({"design": thick, "set": [{"L": 0}, {"L": "L-20"}]}), &|| false).unwrap().unwrap_err().contains("L=0 NOT SIMULATED"));
        // What only shows when the mesh is made, and goals that cannot be meant.
        let out = ask("simulate", json!({"design": thick, "from_ghz": 0.001, "to_ghz": 0.002, "set": {"L": 0.05}, "dry_run": true}));
        assert!(out.contains("cannot be simulated below"), "{out}");
        for (g, want) in [(json!({"s":"S11","from_ghz":2.4e9,"max_db":-10}), "are in GHz"), (json!({"s":"S11","max_db":-10,"min_db":-5}), "no value is both"), (json!({"s":"Gain1","min_db":3,"toward":[300,0]}), "theta from 0")] {
            let out = ask("simulate", json!({"design": thick, "goals": [g]}));
            assert!(out.contains(want), "{out}");
        }
        assert!(ask("simulate", json!({"design": thick, "goals": [{"s":"S11","from_ghz":9,"to_ghz":10,"max_db":-1}], "dry_run": true})).contains("would not be checked: S11"));
    }

    /// Versions run in groups that fit in memory.
    #[test]
    fn as_many_side_by_side_as_fit() {
        let a: SimArgs = args::read(&json!({"design": 0})).unwrap();
        let list: Vec<usize> = (0..30).collect();
        let run = |size: usize| each(&list, (size, 0.01), &a, |i, a| Ok((*i, a.together))).unwrap();
        // In order, and small ones together.
        assert!(run(10).iter().enumerate().all(|(k, r)| *r == (k, true)));
        // Each keeps the machine busy by itself, or the first failed and none knows how large they are.
        assert!(run(SMALL).iter().chain(&run(usize::MAX)).all(|r| !r.1));
        // As many as fit, not all or none. Other tests hold memory, so this goes by a given amount.
        assert_eq!([(SMALL - 1, 1.0), (SMALL - 1, 0.1), (1000, 1.7), (SMALL, 100.0)].map(|(n, gb)| abreast((n, 0.4), gb)), [2, 1, 4, 1]);
        assert_eq!(each(&list, (10, 0.01), &a, |i, _| if *i == 7 { Err("seven".into()) } else { Ok(()) }).unwrap_err(), "seven");
    }

    /// What signoff says about its own error must hold against a mesh much finer still.
    #[test]
    #[ignore]
    fn signoff_states_an_honest_error() {
        let (mut good, mut all, mut open) = (0, 0, 0);
        let names = "boards/stub_notch boards/hairpin boards/patch boards/gnss_cp boards/layer_hop boards/pair_hop boards/branchline measured/bpf_via_1g5 measured/lpf_stubs measured/lpf_stepped measured/ring_fr4 measured/patch_10g_single";
        for b in names.split(' ') {
            let v: Value = serde_json::from_str(&std::fs::read_to_string(format!("tests/{b}/design.json")).unwrap()).unwrap();
            let a: SimArgs = args::read(&json!({"design": 0, "fidelity": "signoff"})).unwrap();
            let get = |r: Result<Run, String>| match r.unwrap() {
                Run::Done { r, key, .. } => (r, key),
                Run::Dry(_) => unreachable!(),
            };
            let (r, key) = get(signoff(&v, &a, 1e4, &|| false));
            let c = r.check.clone().unwrap();
            // The finest that fits.
            let best = [4.0, 2.8, 2.0].into_iter().filter(|x| *x > 1.2 * r.cells / 28.0).find_map(|x| one(&v, &a, Some(x), 1e4, &|| false).ok());
            let Some(best) = best else {
                println!("{b}: nothing finer fits");
                continue;
            };
            let best = get(Ok(best)).0;
            let real = results::Check::new(&r, &best, key);
            let stated = c.error();
            println!("{b}: {} at {} unknowns, says {stated:.4}; against {} unknowns {:.4} (shift {:+.3}%, rest {:.4})", if c.settled() { "settled" } else { "open" }, r.unknowns, best.unknowns, real.moved, 100.0 * real.shift, real.rest);
            if c.settled() {
                all += 1;
                good += usize::from(real.moved <= stated);
            } else {
                open += 1;
            }
        }
        println!("{good} of {all} covered, {open} not converged");
        assert!(10 * good >= 9 * all);
    }
}
