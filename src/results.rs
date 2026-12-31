//! Stored S-parameters and the short answers agents need from them.
use crate::antenna::{Field, Pattern, dbi};
use crate::sim::{Power, Rational};
use crate::store;
use crate::tools::num;
use crate::verdict::{Verdict, Worst};
use faer::{Mat, c64, linalg::solvers::Solve};
use serde::{Deserialize, Serialize};
use serde_json::Value;
use std::f64::consts::PI;
use std::fmt::Write;
use std::sync::OnceLock;

#[derive(Clone, Serialize, Deserialize)]
pub struct Results {
    pub design: String,
    pub fidelity: String,
    /// Hz.
    pub band: (f64, f64),
    /// What was asked for; differs only where the solver cannot go as low.
    pub asked: (f64, f64),
    pub ports: Vec<(u32, f64)>,
    pub fit: Rational,
    pub samples: Vec<f64>,
    pub err: f64,
    /// Time ran out before the sweep was done.
    #[serde(default)]
    pub cut: bool,
    pub unknowns: usize,
    /// Those of a line that calibrates a port, where it is larger than the board.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub line: Option<usize>,
    /// GB that it took at most, or 0 if stored by a version that did not say.
    #[serde(default)]
    pub gb: f64,
    pub seconds: f64,
    pub notes: Vec<String>,
    /// Port, width in mm, impedance of the port traces that stand alone.
    #[serde(default)]
    pub traces: Vec<(u32, f64, f64)>,
    pub power: Power,
    /// Where the far fields are stored, if any port radiates.
    pub fields: Option<String>,
    /// Solid planes that keep the copper from seeing the space above or below.
    pub shut: [bool; 2],
    /// Cells per wavelength at the top of the band.
    pub cells: f64,
    /// What a finer mesh changed, at signoff.
    #[serde(default)]
    pub check: Option<Check>,
    #[serde(skip)]
    pub loaded: OnceLock<Option<Pattern>>,
}

/// S may move this much on the last refinement and still count as converged,
const SETTLED: f64 = 0.005;
/// or this much apart from a shift in frequency of up to 0.1%. That is a tenth of what the tolerance
/// of a laminate does, yet moves S by a lot on the slope of a sharp resonance.
const SHIFTED: (f64, f64) = (0.01, 0.001);

/// How the result differs from the one on the mesh before.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Check {
    /// Stored result on the coarser mesh, and its size.
    pub before: String,
    pub unknowns: usize,
    /// Largest change of any S-parameter, and where.
    pub moved: f64,
    pub at: f64,
    /// Relative change in frequency that explains most of it, and what then remains.
    pub shift: f64,
    pub rest: f64,
    /// Largest change of S that a shift by 0.1% in frequency makes, and where.
    #[serde(default)]
    pub steep: (f64, f64),
}

impl Check {
    pub fn settled(&self) -> bool {
        self.moved <= SETTLED || self.rest <= SHIFTED.0 && self.shift.abs() <= SHIFTED.1
    }

    /// How far S may still be from that on an endlessly fine mesh. Errors fall with the cell size, so
    /// after a step by 1.4 there is 1 / (1.4 - 1) times that step left to go; and meshes of any size
    /// scatter by some 0.1% in frequency.
    pub fn error(&self) -> f64 {
        2.5 * self.moved + self.steep.0
    }

    pub fn new(old: &Results, new: &Results, before: String) -> Self {
        let (a, b) = (old.band.0.max(new.band.0), old.band.1.min(new.band.1));
        let grid = new.fine(a, b, 600);
        let want: Vec<Vec<c64>> = grid.iter().map(|f| new.matrix(*f)).collect();
        // Beyond the band the fit is a guess, so points shifted out of it do not count.
        let off = |d: f64| grid.iter().zip(&want).filter(|(f, _)| (a..=b).contains(&(**f * (1.0 + d)))).map(|(f, w)| {
            (old.matrix(f * (1.0 + d)).iter().zip(w).map(|(x, y)| (x - y).norm()).fold(0.0, f64::max), *f)
        }).fold((0.0, a), |m, x| if x.0 > m.0 { x } else { m });
        let (moved, at) = off(0.0);
        let mut best = (0.0, moved);
        // In a narrow band only small shifts leave enough of it to compare.
        let most = (0.2 * (b - a) / b).min(0.03);
        if b > a && moved > SETTLED {
            let mut step = most / 7.5;
            for _ in 0..8 {
                let mid = best.0;
                for k in [-4.0, -3.0, -2.0, -1.0, 1.0, 2.0, 3.0, 4.0] {
                    let d: f64 = mid + k * step;
                    let x = off(d).0;
                    if d.abs() <= most && x < best.1 {
                        best = (d, x);
                    }
                }
                step /= 3.0;
            }
        }
        // The old curve at f (1 + d) equals the new one at f: the new one sits lower for d > 0.
        let step = most.min(SHIFTED.1);
        let steep = grid.iter().zip(&want).filter(|(f, _)| step > 0.0 && **f * (1.0 + step) <= b).map(|(f, w)| {
            (SHIFTED.1 / step * new.matrix(f * (1.0 + step)).iter().zip(w).map(|(x, y)| (x - y).norm()).fold(0.0, f64::max), *f)
        }).fold((0.0, a), |m, x| if x.0 > m.0 { x } else { m });
        Self { before, unknowns: old.unknowns, moved, at, shift: -best.0, rest: best.1, steep }
    }
}

/// "S21", "21", "S10,2"; with pairs also "Sdd21", "Scd21".
pub fn find_trace(name: &str, ports: &[u32], pairs: &[[u32; 2]]) -> Result<Trace, String> {
    let low = name.trim().to_lowercase();
    for (word, kind) in [("eff", Far::Eff), ("total", Far::Total), ("gain", Far::Gain), ("realized", Far::Realized)] {
        if let Some(id) = low.strip_prefix(word) {
            // One port needs no number.
            let k = if id.is_empty() && ports.len() == 1 { Some(0) } else { ports.iter().position(|p| p.to_string() == id) };
            return k.map(|k| Trace::Far(kind, k)).ok_or(format!("{name}: end it with the port number, such as {}{}", &name.trim()[..word.len()], ports.first().unwrap_or(&1)));
        }
    }
    let t = name.trim().trim_start_matches(['S', 's']);
    let mode: String = t.chars().take_while(|c| c.is_ascii_alphabetic()).collect::<String>().to_lowercase();
    let rest = &t[mode.len()..];
    let bad = || format!("\"{name}\" is not an S-parameter; write S21, S10,2, Sdd21 for pairs, or Eff1, Total1, Gain1, Realized1 for antennas");
    let (a, b) = match rest.split_once([',', '_']) {
        Some((a, b)) => (a, b),
        None if rest.len() == 2 && rest.is_ascii() => rest.split_at(1),
        None => return Err(bad()),
    };
    let (a, b): (u32, u32) = (a.trim().parse().map_err(|_| bad())?, b.trim().parse().map_err(|_| bad())?);
    if mode.is_empty() {
        let at = |id: u32| ports.iter().position(|p| *p == id).ok_or(format!("{name}: no port {id}; ports are {ports:?}"));
        return Ok(Trace::Single(at(a)?, at(b)?));
    }
    let m: Vec<char> = mode.chars().collect();
    if m.len() != 2 || !m.iter().all(|c| "dc".contains(*c)) {
        return Err(bad());
    }
    let at = |k: u32| if k >= 1 && k as usize <= pairs.len() { Ok(k as usize - 1) } else { Err(format!("{name}: pair {k} is not defined; give pairs as [[plus port, minus port], ...], numbered from 1")) };
    Ok(Trace::Mixed((m[0], at(a)?), (m[1], at(b)?)))
}

pub fn check_pairs(ports: &[u32], pairs: &[[u32; 2]]) -> Result<(), String> {
    let mut seen = vec![];
    for p in pairs.iter().flatten() {
        if !ports.contains(p) || seen.contains(p) {
            return Err(format!("pairs: port {p} does not exist or is used twice"));
        }
        seen.push(*p);
    }
    Ok(())
}

/// How the warning on ports that radiate begins.
pub const THICK: &str = "ports on a layer this thick";

/// Dips below this many decibels are not followed further down: no board gets there.
const DEEP: f64 = -40.0;

/// Watts per watt sent that the power figures may be off by.
const ROUNDING: f64 = 1e-6;

/// One S-parameter: receiving and driving port (indices), or pairs with a mode each.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Trace {
    Single(usize, usize),
    Mixed((char, usize), (char, usize)),
    Far(Far, usize),
}

/// Antenna figures of a port.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Far {
    /// Radiated over accepted power, percent.
    Eff,
    /// Radiated over sent power, percent.
    Total,
    /// Peak gain over accepted power, dBi.
    Gain,
    /// Peak gain over sent power, dBi.
    Realized,
}

#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Goal {
    pub s: String,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub from_ghz: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub to_ghz: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub max_db: Option<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub min_db: Option<f64>,
    /// For Eff and Total.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub min_pct: Option<f64>,
    /// For Gain and Realized: a direction instead of the peak, [theta, phi] in degrees.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub toward: Option<[f64; 2]>,
}

impl Goal {
    /// One goal for the lower limit and one for the upper, if it has both.
    pub fn sides(&self) -> [Option<Goal>; 2] {
        if self.max_db.is_none() || self.min_db.is_none() {
            return [None, None];
        }
        [Some(Goal { max_db: None, ..self.clone() }), Some(Goal { min_db: None, ..self.clone() })]
    }

    /// Upper and lower limit in the units of the trace.
    pub fn limits(&self, t: Trace) -> Result<(Option<f64>, Option<f64>), String> {
        let pct = matches!(t, Trace::Far(Far::Eff | Far::Total, _));
        let ok = if pct { self.min_pct.is_some() && self.max_db.is_none() && self.min_db.is_none() } else { self.min_pct.is_none() && (self.max_db.is_some() || self.min_db.is_some()) };
        if !ok {
            return Err(format!("goal {}: give {}", self.s, if pct { "min_pct" } else { "max_db or min_db" }));
        }
        // No S-parameter of a board gets above 0 dB, so such a limit is always met, or never.
        let wrong = match t {
            Trace::Far(Far::Gain | Far::Realized, _) => None,
            Trace::Far(..) => self.min_pct.filter(|m| !(1.0..=100.0).contains(m)).map(|m| format!("min_pct is {m}, but goes from 1 to 100; write half as 50")),
            _ => self.max_db.filter(|m| *m >= 0.0).map(|m| format!("max_db {m} is always met, as S-parameters are 0 dB at most; write {}", if m > 0.0 { format!("-{m}") } else { "a negative number".into() }))
                .or(self.min_db.filter(|m| *m >= 0.0).map(|m| format!("min_db {m} is never met, as S-parameters stay below 0 dB; write {}", if m > 0.0 { format!("-{m}") } else { "a negative number".into() }))),
        };
        if let Some(w) = wrong {
            return Err(format!("goal {}: {w}", self.s));
        }
        if self.toward.is_some() && !matches!(t, Trace::Far(Far::Gain | Far::Realized, _)) {
            return Err(format!("goal {}: toward only applies to Gain and Realized", self.s));
        }
        if let Some([th, ph]) = self.toward.filter(|d| !(d[0].abs() <= 180.0 && d[1].abs() <= 360.0)) {
            return Err(format!("goal {}: toward is [theta, phi] in degrees, theta from 0 (straight up) to 180 and phi up to 360, but is [{}, {}]", self.s, num(th), num(ph)));
        }
        if let Some((max, min)) = self.max_db.zip(self.min_db).filter(|(max, min)| min > max) {
            return Err(format!("goal {}: no value is both at most {} and at least {}; swap max_db and min_db, or make two goals of it", self.s, num(max), num(min)));
        }
        Ok(if pct { (None, self.min_pct) } else { (self.max_db, self.min_db) })
    }
}

impl Trace {
    pub fn reflects(self) -> bool {
        match self {
            Trace::Single(i, j) => i == j,
            Trace::Mixed(a, b) => a == b,
            Trace::Far(..) => false,
        }
    }
}

pub fn db(z: c64) -> f64 {
    20.0 * z.norm().max(1e-10).log10()
}

/// To six figures, as bands are given to a megahertz or finer.
pub fn ghz(f: f64) -> String {
    six(f / 1e9)
}

pub fn six(v: f64) -> String {
    if v == 0.0 || !v.is_finite() {
        return v.to_string();
    }
    let digits = (5 - v.abs().log10().floor() as i32).clamp(0, 9) as usize;
    let s = format!("{v:.digits$}");
    if s.contains('.') { s.trim_end_matches('0').trim_end_matches('.').into() } else { s }
}

/// Where a curve peaks or dips, which is not known as finely as a band is given.
fn at_ghz(f: f64) -> String {
    num(f / 1e9)
}

impl Results {
    pub fn matrix(&self, f: f64) -> Vec<c64> {
        self.fit.eval(f)
    }

    fn grid(&self, from: f64, to: f64, n: usize) -> Vec<f64> {
        let mut g: Vec<f64> = (0..=n).map(|i| from + (to - from) * i as f64 / n as f64).collect();
        g.extend(self.samples.iter().filter(|s| **s > from && **s < to));
        g.sort_by(f64::total_cmp);
        g.dedup();
        g
    }

    /// The same with more points close to where the solver ran: a resonance much narrower than the
    /// steps lies next to one of these, or the sweep would not know of it.
    fn fine(&self, from: f64, to: f64, n: usize) -> Vec<f64> {
        let mut g = self.grid(from, to, n);
        let step = (to - from) / n as f64;
        let near = self.samples.iter().flat_map(|s| (1..=5).flat_map(move |k| [-1.0, 1.0].map(|d| s + d * step * 0.25f64.powi(k))));
        g.extend(near.filter(|f| *f > from && *f < to));
        g.sort_by(f64::total_cmp);
        g.dedup();
        g
    }

    /// Adds to a curve its true peaks and dips, which lie between the points. No dip already deeper
    /// than `deep` gets any deeper.
    fn sharpen(c: Vec<(f64, f64)>, deep: f64, at: impl Fn(f64) -> f64) -> Vec<(f64, f64)> {
        let mut found: Vec<(f64, f64)> = vec![];
        for p in c.windows(3) {
            let sign = if p[1].1 >= p[0].1 && p[1].1 > p[2].1 { 1.0 } else if p[1].1 <= p[0].1 && p[1].1 < p[2].1 && p[1].1 > deep { -1.0 } else { continue };
            let (mut a, mut top, mut b) = (p[0].0, p[1], p[2].0);
            // Each step halves the wider side, or keeps the better point.
            for _ in 0..40 {
                if b - a < 1e-7 * b || p.iter().any(|x| !x.1.is_finite()) {
                    break;
                }
                let right = b - top.0 > top.0 - a;
                let f = if right { 0.5 * (top.0 + b) } else { 0.5 * (a + top.0) };
                let v = at(f);
                if sign * v > sign * top.1 {
                    (a, b) = if right { (top.0, b) } else { (a, top.0) };
                    let small = (v - top.1).abs() < 1e-4;
                    top = (f, v);
                    if small {
                        break;
                    }
                } else if right {
                    b = f;
                } else {
                    a = f;
                }
            }
            if top.0 != p[1].0 {
                found.push(top);
            }
        }
        let mut c = c;
        c.extend(found);
        c.sort_by(|a, b| a.0.total_cmp(&b.0));
        c
    }

    pub fn trace(&self, name: &str, pairs: &[[u32; 2]]) -> Result<Trace, String> {
        find_trace(name, &self.ports.iter().map(|p| p.0).collect::<Vec<_>>(), pairs)
    }

    pub fn label(&self, t: Trace) -> String {
        match t {
            Trace::Single(i, j) => {
                let (a, b) = (self.ports[i].0, self.ports[j].0);
                if a > 9 || b > 9 { format!("S{a},{b}") } else { format!("S{a}{b}") }
            }
            Trace::Mixed((m, i), (k, j)) => format!("S{m}{k}{}{}", i + 1, j + 1),
            Trace::Far(k, i) => format!("{k:?}{}", self.ports[i].0),
        }
    }

    /// Unknowns and GB of another solve like this one.
    pub fn size(&self) -> (usize, f64) {
        let n = self.line.unwrap_or(self.unknowns);
        let guess = 0.2 + 32e-9 * (n as f64).powi(2) * if n < crate::sim::AT_ONCE { 5.0 } else { 1.0 };
        (n, if self.gb > 0.0 { self.gb } else { guess })
    }

    pub fn check_pairs(&self, pairs: &[[u32; 2]]) -> Result<(), String> {
        check_pairs(&self.ports.iter().map(|p| p.0).collect::<Vec<_>>(), pairs)
    }

    pub fn value(&self, m: &[c64], t: Trace, pairs: &[[u32; 2]]) -> c64 {
        let n = self.ports.len();
        match t {
            Trace::Single(i, j) => m[i * n + j],
            Trace::Mixed((a, i), (b, j)) => {
                let at = |k: usize| pairs[k].map(|id| self.ports.iter().position(|p| p.0 == id).unwrap());
                let (o, s) = (at(i), at(j));
                let g = |mode: char| [1.0, if mode == 'd' { -1.0 } else { 1.0 }];
                let (go, gs) = (g(a), g(b));
                (0..4).map(|k| m[o[k / 2] * n + s[k % 2]] * (0.5 * go[k / 2] * gs[k % 2])).sum()
            }
            Trace::Far(..) => unreachable!("not an S-parameter"),
        }
    }

    /// Share of the power sent into a port that is neither reflected nor passed to other ports.
    pub fn accepted(&self, f: f64, port: usize) -> f64 {
        let (n, m) = (self.ports.len(), self.matrix(f));
        (1.0 - (0..n).map(|i| m[i * n + port].norm_sqr()).sum::<f64>()).clamp(0.0, 1.0)
    }

    /// Whether the solver itself ran here, so that nothing is interpolated.
    fn solved(&self, f: f64) -> bool {
        self.fit.weights(f).iter().filter(|w| **w != c64::ZERO).count() == 1
    }

    /// The power taken in, where `out` goes out. More out than in is a fault that must show where the
    /// solver ran. Between those points it only shows how little is taken in: a line passes nearly
    /// all of it on, and the sweep leaves more open than the rest.
    pub fn taken(&self, f: f64, taken: f64, out: f64) -> f64 {
        if self.solved(f) && out - taken > ROUNDING { taken } else { taken.max(out) }.max(1e-9)
    }

    /// Of a watt sent into a port: taken in, radiated, sent along the board.
    fn powers(&self, f: f64, port: usize) -> [f64; 3] {
        let [taken, rad, guided] = self.power.eval(&self.fit, f, port);
        [self.taken(f, taken, rad + guided), rad, guided]
    }

    /// Of the power taken in: shares radiated and sent along the board.
    pub fn shares(&self, f: f64, port: usize) -> (f64, f64) {
        let [taken, rad, guided] = self.powers(f, port);
        (rad / taken, guided / taken)
    }

    /// Scales a wave into a port so that its fields carry power in step with the S-parameters. They
    /// stem from before calibration, which matters for ports on very wide edges.
    pub fn in_step(&self, f: f64, port: usize) -> f64 {
        (self.accepted(f, port) / self.powers(f, port)[0]).sqrt()
    }

    /// Whether a port ever radiates more than 1% of what it takes in.
    pub fn radiates(&self, port: usize) -> bool {
        self.samples.iter().any(|f| self.powers(*f, port)[1] > ROUNDING && self.shares(*f, port).0 > 0.01)
    }

    /// The port and solved frequency where the power going out most exceeds the power taken in, if by
    /// more than 2%.
    pub fn excess(&self) -> Option<(u32, f64, f64)> {
        let all = (0..self.ports.len()).flat_map(|p| self.samples.iter().filter(|f| self.solved(**f)).map(move |f| (p, *f)));
        all.map(|(p, f)| { let s = self.shares(f, p); (self.ports[p].0, f, s.0 + s.1) }).filter(|x| x.2 > 1.02).max_by(|a, b| a.2.total_cmp(&b.2))
    }

    /// The result on the coarser mesh, if there is one to compare with.
    fn before(&self) -> Option<Results> {
        store::get(&self.check.as_ref()?.before).and_then(from_value).ok()
    }

    /// Whether it says itself that such goals cannot be judged by it.
    pub fn doubt(&self, goals: &[Goal]) -> bool {
        let far = goals.iter().any(|g| matches!(self.trace(&g.s, &[]), Ok(Trace::Far(..))));
        self.cut || self.notes.iter().any(|n| n.contains("do not trust it") && (far || !n.contains("do not trust its")))
    }

    /// What signoff found out about its own error.
    pub fn convergence(&self) -> Option<String> {
        let c = self.check.as_ref()?;
        let mut out = format!("{}: from {} to {} unknowns S moved by up to {} at {} GHz", if c.settled() { "converged" } else { "NOT converged" }, c.unknowns, self.unknowns, format_args!("{:.1$}", c.moved, if c.moved < 0.01 { 4 } else { 3 }), at_ghz(c.at));
        if c.rest < 0.6 * c.moved {
            write!(out, ", mostly a shift of {:+.2}% in frequency", 100.0 * c.shift).unwrap();
        }
        // The ports may do more to S than the mesh.
        let error = c.error().max(self.err);
        let thick = |n: &String| n.starts_with(THICK) && n.split("up to about ").nth(1).and_then(|t| t.split(' ').next()?.parse().ok()).is_none_or(|e: f64| e > error);
        let ports = self.notes.iter().any(|n| thick(n) || n.starts_with("result creates power"));
        write!(out, ". {} good to about {:.2$}", if ports { "The ports are worse than the mesh, see the warning; by the mesh alone S would be" } else { "S is" }, error, if error < 0.1 { 3 } else { 2 }).unwrap();
        if c.steep.0 > 0.5 * error {
            write!(out, ", mostly as 0.1% in frequency makes {:.3} at {} GHz", c.steep.0, at_ghz(c.steep.1)).unwrap();
        }
        Some(out)
    }

    /// Whether the patterns that belong to it are still stored, and readable.
    pub fn whole(&self) -> bool {
        self.fields.is_none() || self.pattern().is_some()
    }

    pub fn pattern(&self) -> Option<&Pattern> {
        self.loaded.get_or_init(|| self.fields.as_ref().and_then(|id| store::get(id).ok()).and_then(|v| serde_json::from_value(v).ok())).as_ref()
    }

    pub fn field(&self, f: f64, port: usize) -> Option<Field> {
        self.pattern().filter(|p| p.has(port)).map(|p| p.field(&self.fit.weights(f), &[(port, c64::new(1.0, 0.0))]))
    }

    /// Turns W/sr for 1 W sent into gain over accepted power.
    pub fn gain_scale(&self, f: f64, port: usize) -> f64 {
        4.0 * PI / self.powers(f, port)[0]
    }

    fn far(&self, kind: Far, f: f64, port: usize, toward: Option<[f64; 2]>) -> f64 {
        let eff = 100.0 * self.shares(f, port).0;
        match kind {
            Far::Eff => eff,
            Far::Total => eff * self.accepted(f, port),
            Far::Gain | Far::Realized => {
                let u = self.field(f, port).map_or(0.0, |e| toward.map_or_else(|| e.peak().0, |d| e.towards(d[0], d[1])));
                // No pattern, or nothing that way: no number would be true.
                if u < 1e-12 {
                    return f64::NEG_INFINITY;
                }
                dbi(u * self.gain_scale(f, port) * if kind == Far::Gain { 1.0 } else { self.accepted(f, port) })
            }
        }
    }

    /// An antenna figure as a goal asks for it.
    pub fn figure(&self, g: &Goal, t: Trace, f: f64) -> f64 {
        let Trace::Far(kind, port) = t else { unreachable!("not an antenna figure") };
        self.far(kind, f, port, g.toward)
    }

    /// Why there is no gain to give for a trace, if so.
    pub fn silent(&self, t: Trace) -> Option<String> {
        let Trace::Far(Far::Gain | Far::Realized, p) = t else { return None };
        (!self.pattern().is_some_and(|q| q.has(p))).then(|| if !self.whole() { "its pattern was dropped from the cache; simulate again".into() } else { format!("no pattern kept, as port {} radiates under 1% of the power it takes in", self.ports[p].0) })
    }

    /// A trace towards a direction, where that has a meaning.
    fn curve_to(&self, t: Trace, pairs: &[[u32; 2]], from: f64, to: f64, toward: Option<[f64; 2]>) -> Vec<(f64, f64)> {
        let Trace::Far(kind, port) = t else { return self.curve(t, pairs, from, to) };
        let at = |f: f64| self.far(kind, f, port, toward);
        let fs = if from == to { vec![from] } else { self.fine(from, to, 40) };
        Self::sharpen(fs.into_iter().map(|f| (f, at(f))).collect(), f64::NEG_INFINITY, at)
    }

    pub fn curve(&self, t: Trace, pairs: &[[u32; 2]], from: f64, to: f64) -> Vec<(f64, f64)> {
        if let Trace::Far(..) = t {
            return self.curve_to(t, pairs, from, to, None);
        }
        let at = |f: f64| db(self.value(&self.matrix(f), t, pairs));
        let fs = if from == to { vec![from] } else { self.fine(from, to, 1000) };
        Self::sharpen(fs.into_iter().map(|f| (f, at(f))).collect(), DEEP, at)
    }

    pub fn clip(&self, from_ghz: Option<f64>, to_ghz: Option<f64>) -> Result<(f64, f64), String> {
        let (a, b) = (from_ghz.map_or(self.band.0, |f| f * 1e9), to_ghz.map_or(self.band.1, |f| f * 1e9));
        if a > b && from_ghz.is_some() && to_ghz.is_some() {
            return Err(format!("from_ghz ({}) must not be above to_ghz ({})", ghz(a), ghz(b)));
        }
        if a > b || a < self.band.0 * (1.0 - 1e-9) && !(a >= self.asked.0 * (1.0 - 1e-9) && b > self.band.0) || b > self.band.1 * (1.0 + 1e-9) {
            return Err(format!("{} to {} GHz is outside the simulated {} to {} GHz", ghz(a), ghz(b), ghz(self.band.0), ghz(self.band.1)));
        }
        Ok((a.max(self.band.0), b.min(self.band.1)))
    }

    /// The verdict on a goal, with its worst point, and whether the mesh may be off by more than it has
    /// to spare.
    pub fn goal(&self, g: &Goal, pairs: &[[u32; 2]]) -> Result<(String, Verdict, bool), String> {
        let t = self.trace(&g.s, pairs)?;
        let (a, b) = self.clip(g.from_ghz, g.to_ghz)?;
        let (max, min) = g.limits(t)?;
        let c = self.curve_to(t, pairs, a, b, g.toward);
        let old = self.before().map(|o| o.curve_to(t, pairs, a, b, g.toward));
        let all = Worst::new(self, g, pairs)?;
        let mut out = format!("{} {}-{} GHz", self.label(t), ghz(a), ghz(b));
        if let Some(d) = g.toward {
            write!(out, " toward theta {} phi {}", num(d[0]), num(d[1])).unwrap();
        }
        let (mut end, mut near) = (Verdict::Pass, false);
        let (unit, digits) = match t {
            Trace::Far(Far::Eff | Far::Total, _) => ("%", 1),
            Trace::Far(..) => ("dBi", 2),
            _ => ("dB", 2),
        };
        let most = |c: &[(f64, f64)], sign: f64| c.iter().copied().fold((a, -sign * f64::INFINITY), |m, x| if sign * x.1 > sign * m.1 { x } else { m });
        for (lim, sign, word) in [(max, 1.0, "<="), (min, -1.0, ">=")] {
            let Some(lim) = lim else { continue };
            let worst = most(&c, sign);
            let one = match g.sides() {
                [Some(low), Some(high)] => Worst::new(self, if sign > 0.0 { &high } else { &low }, pairs)?,
                _ => Worst { margin: sign * (lim - worst.1), ..all },
            };
            let is = one.verdict();
            end = end.max(is);
            near |= one.near();
            write!(out, " {word} {lim} {unit}: {}", is.word()).unwrap();
            if worst.1.is_finite() {
                write!(out, " worst {:.digits$}", worst.1).unwrap();
                if is == Verdict::Close {
                    write!(out, " +-{:.digits$}", one.error.max(0.1f64.powi(digits as i32))).unwrap();
                }
                write!(out, " at {}", if worst.0 == a || worst.0 == b { ghz(worst.0) } else { at_ghz(worst.0) }).unwrap();
                if let Some(old) = &old {
                    write!(out, " ({:.digits$} on the coarser mesh{})", most(old, sign).1, if all.settled { "" } else { ", so not converged here" }).unwrap();
                } else if one.near() && is != Verdict::Close {
                    write!(out, ", but this mesh may be off by {:.digits$}", one.error).unwrap();
                }
            } else {
                write!(out, ", {}", self.silent(t).unwrap_or_else(|| format!("nothing radiated that way at {}", at_ghz(worst.0)))).unwrap();
            }
        }
        Ok((out, end, near))
    }

    /// Whether a goal's band was simulated at all.
    pub fn covers(&self, g: &Goal) -> bool {
        self.clip(g.from_ghz, g.to_ghz).is_ok()
    }

    /// Decibels to spare at the worst point (negative: missed), the value there and its frequency.
    pub fn margin(&self, g: &Goal, pairs: &[[u32; 2]]) -> Result<(f64, f64, f64), String> {
        let (a, b) = self.clip(g.from_ghz, g.to_ghz)?;
        self.margin_in(g, pairs, a, b)
    }

    /// The same between other frequencies, for S also a little beyond the band.
    pub fn margin_in(&self, g: &Goal, pairs: &[[u32; 2]], a: f64, b: f64) -> Result<(f64, f64, f64), String> {
        let t = self.trace(&g.s, pairs)?;
        let (max, min) = g.limits(t)?;
        let room = |v: f64| max.map_or(f64::MAX, |m| m - v).min(min.map_or(f64::MAX, |m| v - m));
        Ok(self.curve_to(t, pairs, a, b, g.toward).into_iter().map(|(f, v)| (room(v), v, f)).fold((f64::INFINITY, 0.0, a), |m, x| if x.0 < m.0 { x } else { m }))
    }

    pub fn extremes(&self, t: Trace, pairs: &[[u32; 2]]) -> String {
        let c = self.curve(t, pairs, self.band.0, self.band.1);
        let lo = c.iter().copied().fold((0.0, f64::MAX), |m, x| if x.1 < m.1 { x } else { m });
        let hi = c.iter().copied().fold((0.0, f64::MIN), |m, x| if x.1 > m.1 { x } else { m });
        format!("{} min {:.1} at {}, max {:.1} at {}", self.label(t), lo.1, at_ghz(lo.0), hi.1, at_ghz(hi.0))
    }

    /// One line on a trace over the whole band.
    pub fn shape(&self, t: Trace, pairs: &[[u32; 2]]) -> String {
        let c = self.curve(t, pairs, self.band.0, self.band.1);
        let lo = c.iter().copied().fold((0.0, f64::MAX), |m, x| if x.1 < m.1 { x } else { m });
        let hi = c.iter().copied().fold((0.0, f64::MIN), |m, x| if x.1 > m.1 { x } else { m });
        let mut out = format!("{}:", self.label(t));
        let reflect = t.reflects();
        if self.band.0 == self.band.1 {
            write!(out, " {:.2} dB", hi.1).unwrap();
        } else if reflect {
            write!(out, " min {:.1} dB at {}, max {:.1} at {}", lo.1, at_ghz(lo.0), hi.1, at_ghz(hi.0)).unwrap();
            let spans = spans(&c, |v| v <= -10.0);
            if spans.len() == 1 && spans[0] == (self.band.0, self.band.1) {
                out += "; below -10 throughout";
            } else if spans.is_empty() {
                out += "; never below -10";
            } else {
                write!(out, "; below -10 at {}", listed(&spans)).unwrap();
            }
        } else {
            write!(out, " max {:.2} dB at {}, min {:.1} at {}", hi.1, at_ghz(hi.0), lo.1, at_ghz(lo.0)).unwrap();
            if lo.1 < hi.1 - 3.0 && hi.1 > -20.0 {
                write!(out, "; within 3 dB of max at {}", listed(&spans(&c, |v| v >= hi.1 - 3.0))).unwrap();
            }
        }
        out
    }

    /// What the ports that work as antennas do, each at the frequency its goals point to, or else
    /// where it radiates best.
    pub fn antennas(&self, goals: &[Goal]) -> Vec<(usize, f64)> {
        let grid = self.grid(self.band.0, self.band.1, 60);
        (0..self.ports.len()).filter_map(|p| {
            let (f, best) = grid.iter().map(|f| (*f, self.far(Far::Total, *f, p, None))).fold((0.0, 0.0), |b, x| if x.1 > b.1 { x } else { b });
            // Of what is not reflected, so that a badly matched antenna counts but a line, which
            // passes its power on, does not.
            let kept = 1.0 - self.matrix(f)[p * (self.ports.len() + 1)].norm_sqr();
            if best < 10.0 * kept || best == 0.0 || !self.pattern().is_some_and(|q| q.has(p)) {
                return None;
            }
            let own = goals.iter().find(|g| self.trace(&g.s, &[]).is_ok_and(|t| t == Trace::Single(p, p) || matches!(t, Trace::Far(_, q) if q == p)));
            let f = own.and_then(|g| self.clip(g.from_ghz, g.to_ghz).ok()).filter(|b| b.1 - b.0 < 0.9 * (self.band.1 - self.band.0) || b.0 == b.1).map_or(f, |b| 0.5 * (b.0 + b.1));
            Some((p, f))
        }).collect()
    }

    pub fn radiation(&self, port: usize, f: f64) -> String {
        let (rad, guided) = self.shares(f, port);
        let e = self.field(f, port).unwrap();
        let total = 100.0 * rad * self.accepted(f, port);
        let mut out = format!(
            "antenna port {} at {} GHz: Eff {:.0}% (surface waves {:.0}%, lost as heat {:.0}%), Total {}% with mismatch; Gain {:.1} dBi {}",
            self.ports[port].0, ghz(f), 100.0 * rad, 100.0 * guided, 100.0 * (1.0 - rad - guided).max(0.0),
            if total < 1.0 { format!("{total:.2}") } else { format!("{total:.0}") }, self.far(Far::Gain, f, port, None), e.describe()
        );
        // The dielectric is endless here, so what runs along it counts as lost.
        if guided > 0.1 {
            write!(out, "; up to {:.0}% Eff on a small board, whose edges radiate the surface waves", 100.0 * (rad + guided)).unwrap();
        }
        // With no endless ground on either side the antenna is most likely at the edge of a board.
        if self.shut == [false; 2] {
            out += "; laminate is taken as endless: where the board ends within a few mm of the antenna, expect it to resonate 2 to 3% higher";
        }
        for (k, side) in ["above", "below"].iter().enumerate() {
            if self.shut[k] {
                write!(out, "; nothing {side}, as the ground plane is taken as endless").unwrap();
            }
        }
        out
    }

    /// Input impedance at a port with the others terminated.
    pub fn zin(&self, f: f64, port: usize) -> c64 {
        let n = self.ports.len();
        let s = self.matrix(f)[port * n + port];
        (c64::new(1.0, 0.0) + s) / (c64::new(1.0, 0.0) - s) * self.ports[port].1
    }

    /// Largest singular value over the band: above 1 the result creates power.
    pub fn gain(&self) -> f64 {
        let n = self.ports.len();
        self.fine(self.band.0, self.band.1, 60).iter().map(|f| {
            let m = self.matrix(*f);
            Mat::from_fn(n, n, |i, j| m[i * n + j]).singular_values().map_or(1.0, |s| s[0])
        }).fold(0.0, f64::max)
    }

    pub fn table(&self, traces: &[Trace], pairs: &[[u32; 2]], fs: &[f64], format: &str) -> Result<String, String> {
        let mut out = String::from("GHz");
        for t in traces {
            write!(out, "\t{}", self.label(*t)).unwrap();
        }
        for f in fs {
            write!(out, "\n{}", ghz(*f)).unwrap();
            let m = self.matrix(*f);
            for t in traces {
                if let Trace::Far(kind, port) = *t {
                    let v = self.far(kind, *f, port, None);
                    if v.is_finite() { write!(out, "\t{v:.2}").unwrap() } else { out += "\tnone" }
                    continue;
                }
                let v = self.value(&m, *t, pairs);
                match (format, t) {
                    ("db", _) => write!(out, "\t{:.2}", db(v)),
                    ("db_deg", _) => write!(out, "\t{:.2} {:.1}", db(v), v.arg().to_degrees()),
                    ("z", Trace::Single(i, j)) if i == j => {
                        let z = self.zin(*f, *i);
                        write!(out, "\t{:.1}{:+.1}j", z.re, z.im)
                    }
                    ("z", _) => return Err("format z is the impedance at a single port, so ask for S11, S22 and so on".into()),
                    _ => return Err("format is db, db_deg or z".into()),
                }.unwrap();
            }
        }
        for t in traces {
            if let Some(why) = self.silent(*t) {
                write!(out, "\n{}: {why}", self.label(*t)).unwrap();
            }
        }
        Ok(out)
    }

    /// Whether all ports have the same z0.
    pub fn alike(&self) -> bool {
        self.ports.iter().all(|p| p.1 == self.ports[0].1)
    }

    pub fn touchstone(&self, points: usize, band: (f64, f64)) -> String {
        let n = self.ports.len();
        // Readers number the columns, so go by port id whatever the order in the design.
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by_key(|i| self.ports[*i].0);
        let mut out = format!("! YAEMS {} from {}, fidelity {}\n! ports in order: {:?}\n", env!("CARGO_PKG_VERSION"), self.design, self.fidelity, order.iter().map(|i| self.ports[*i].0).collect::<Vec<_>>());
        for w in self.convergence().iter().chain(&self.notes) {
            writeln!(out, "! {}", w.replace('\n', " ")).unwrap();
        }
        // Version 1 files hold one reference impedance, so renormalize when ports differ.
        let r0 = if self.alike() { self.ports[0].1 } else { 50.0 };
        if !self.alike() {
            writeln!(out, "! z0 of the ports: {}; S is referred to 50 ohm at all of them", order.iter().map(|i| self.ports[*i].1.to_string()).collect::<Vec<_>>().join(", ")).unwrap();
        }
        writeln!(out, "# Hz S RI R {r0}").unwrap();
        let grid: Vec<f64> = if band.0 == band.1 { vec![band.0] } else { (0..points).map(|i| band.0 + (band.1 - band.0) * i as f64 / (points - 1) as f64).collect() };
        for f in grid {
            let m = self.renormalize(&self.matrix(f), r0);
            let m: Vec<c64> = (0..n * n).map(|k| m[order[k / n] * n + order[k % n]]).collect();
            write!(out, "{f:.0}").unwrap();
            for k in 0..n * n {
                // Two-port files are written column first: S11 S21 S12 S22.
                let v = if n == 2 { m[(k % 2) * 2 + k / 2] } else { m[k] };
                if n > 2 && k > 0 && k % n == 0 || n > 4 && (k % n).is_multiple_of(4) && k % n > 0 {
                    out.push('\n');
                }
                write!(out, " {:.8e} {:.8e}", v.re, v.im).unwrap();
            }
            out.push('\n');
        }
        out
    }

    fn renormalize(&self, s: &[c64], r0: f64) -> Vec<c64> {
        let n = self.ports.len();
        if self.ports.iter().all(|p| p.1 == r0) {
            return s.to_vec();
        }
        let id = |i: usize, j: usize| c64::new(f64::from(u8::from(i == j)), 0.0);
        // y in units of sqrt(1/(zi zj)), then to the new reference.
        let (p, q) = (Mat::from_fn(n, n, |i, j| id(i, j) + s[i * n + j]), Mat::from_fn(n, n, |i, j| id(i, j) - s[i * n + j]));
        let y = p.partial_piv_lu().solve(&q);
        let k = |i: usize| (r0 / self.ports[i].1).sqrt();
        let y = Mat::from_fn(n, n, |i, j| y[(i, j)] * (k(i) * k(j)));
        let r = Mat::from_fn(n, n, |i, j| id(i, j) + y[(i, j)]).partial_piv_lu().solve(&Mat::from_fn(n, n, |i, j| id(i, j) - y[(i, j)]));
        (0..n * n).map(|t| r[(t / n, t % n)]).collect()
    }
}

/// The first few of some stretches, and how many more there are.
fn listed(spans: &[(f64, f64)]) -> String {
    let s: Vec<_> = spans.iter().take(4).map(|s| format!("{}-{}", at_ghz(s.0), at_ghz(s.1))).collect();
    s.join(", ") + &if spans.len() > 4 { format!(" and {} more up to {}", spans.len() - 4, at_ghz(spans[spans.len() - 1].1)) } else { String::new() }
}

/// Stretches where `keep` holds.
pub fn spans(c: &[(f64, f64)], keep: impl Fn(f64) -> bool) -> Vec<(f64, f64)> {
    let mut out: Vec<(f64, f64)> = vec![];
    let mut open = false;
    for (f, v) in c {
        if keep(*v) {
            if open { out.last_mut().unwrap().1 = *f } else { out.push((*f, *f)) }
            open = true;
        } else {
            open = false;
        }
    }
    out
}

pub fn from_value(v: Value) -> Result<Results, String> {
    let r: Results = serde_json::from_value(v).map_err(|e| format!("stored result is unreadable ({e}); simulate again"))?;
    if !r.fit.holds(r.ports.len().pow(2)) {
        return Err("stored result is damaged; simulate again".into());
    }
    Ok(r)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn four_port() -> Results {
        // Two perfect uncoupled lines of 0.5 at z0 45: 1->3, 2->4.
        let mut m = vec![c64::ZERO; 16];
        for (i, j) in [(2, 0), (0, 2), (3, 1), (1, 3)] {
            m[i * 4 + j] = c64::new(0.5, 0.0);
        }
        Results { design: "d".into(), fidelity: "design".into(), band: (1e9, 1e9), asked: (1e9, 1e9), ports: vec![(1, 45.0), (2, 45.0), (3, 45.0), (4, 45.0)], fit: Rational::fit(&[1e9], &[m]), samples: vec![1e9], err: 0.0, cut: false, unknowns: 0, line: None, gb: 0.0, seconds: 0.0, power: Power::default(), fields: None, shut: [false; 2], cells: 24.0, check: None, loaded: OnceLock::new(), traces: vec![], notes: vec![] }
    }

    /// What a line takes in is so little that it may come out below zero between solved points.
    #[test]
    fn no_more_than_all_is_radiated_between_points() {
        let fs = [1e9, 1.4e9, 2e9];
        let ys: Vec<Vec<c64>> = fs.iter().map(|f| vec![c64::new(f / 4e9, 0.1)]).collect();
        let with = |taken: [f64; 4]| {
            let rows = |v: [f64; 4]| serde_json::json!([v.map(|x| [x, 0.0])]);
            let power = serde_json::from_value(serde_json::json!({"taken": rows(taken), "radiated": rows([0.002; 4]), "guided": rows([0.001; 4])})).unwrap();
            Results { band: (1e9, 2e9), ports: vec![(1, 50.0)], fit: Rational::fit(&fs, &ys), samples: fs.to_vec(), err: 1e-3, power, ..four_port() }
        };
        let r = with([0.01, -0.03, -0.03, 0.01]);
        assert!((r.shares(1e9, 0).0 - 0.2).abs() < 1e-9 && r.excess().is_none());
        assert!(r.power.eval(&r.fit, 1.5e9, 0)[0] < -0.005);
        for k in 0..=100 {
            let (rad, guided) = r.shares(1e9 + 1e7 * k as f64, 0);
            assert!(rad > 0.1 && rad + guided < 1.0 + 1e-9, "{k}: {rad} {guided}");
        }
        // Where it was solved, too much must show.
        assert!(with([0.001, 0.0, 0.0, 0.01]).excess().is_some_and(|x| x.1 == 1e9 && (x.2 - 3.0).abs() < 1e-9));
    }

    /// A notch much narrower than the steps of the search, seen by the solver from its slope alone.
    #[test]
    fn the_worst_point_is_found_between_the_steps() {
        for (f0, q) in [(1.23456e9, 200.0), (2.3e9, 5000.0), (4.0e9, 40000.0)] {
            let s = |f: f64| c64::new(1.0, 0.0) - 0.9 / c64::new(1.0, 2.0 * q * (f / f0 - 1.0));
            let fs: Vec<f64> = [1e9, 2e9, 3e9, 6e9, 1e10].into_iter().chain([-3.0, 1.5, 4.0].map(|k| f0 * (1.0 + k / 2.0 / q))).collect();
            let ys: Vec<Vec<c64>> = fs.iter().map(|f| vec![s(*f)]).collect();
            let r = Results { band: (1e9, 1e10), ports: vec![(1, 50.0)], fit: Rational::fit(&fs, &ys), samples: fs.clone(), ..four_port() };
            let g = Goal { s: "S11".into(), from_ghz: None, to_ghz: None, max_db: None, min_db: Some(-3.0), min_pct: None, toward: None };
            let (room, v, f) = r.margin(&g, &[]).unwrap();
            assert!((v + 20.0).abs() < 0.01 && (room + 17.0).abs() < 0.01 && (f / f0 - 1.0).abs() < 1e-3 / q.sqrt(), "{f0}: {v} at {f}");
            assert!(r.goal(&g, &[]).unwrap().1 == Verdict::Fail);
        }
    }

    #[test]
    fn frequencies_keep_their_digits() {
        assert_eq!([2.4835e9, 1e6, 60e9, 77.123456e9, 0.0].map(ghz), ["2.4835", "0.001", "60", "77.1235", "0"]);
    }

    #[test]
    fn damaged_results_are_refused() {
        let good = serde_json::to_value(four_port()).unwrap();
        assert!(from_value(good.clone()).is_ok());
        for k in ["x", "w", "y"] {
            let mut v = good.clone();
            v["fit"][k].as_array_mut().unwrap().clear();
            assert!(from_value(v).is_err_and(|e| e.contains("damaged")), "{k}");
        }
        let mut v = good;
        v["fit"]["y"][0].as_array_mut().unwrap().pop();
        assert!(from_value(v).is_err());
    }

    #[test]
    fn mixed_mode_and_names() {
        let r = four_port();
        let p = [[1, 2], [3, 4]];
        let v = |n: &str| r.value(&r.matrix(1e9), r.trace(n, &p).unwrap(), &p).re;
        assert_eq!([v("S31"), v("Sdd21"), v("Scc21"), v("Scd21"), v("Sdd11")], [0.5, 0.5, 0.5, 0.0, 0.0]);
        assert!(r.trace("S91", &p).is_err() && r.trace("Sdd31", &p).is_err() && r.trace("foo", &p).is_err());
        let g = Goal { s: "Sdd21".into(), from_ghz: None, to_ghz: None, max_db: None, min_db: Some(-7.0), min_pct: None, toward: None };
        assert_eq!(r.goal(&g, &p).unwrap().1, Verdict::Pass);
    }

    #[test]
    fn touchstone_renormalizes() {
        let r = four_port();
        // A matched lossy line at 45 ohm: at 50 ohm it reflects.
        let m = r.renormalize(&r.matrix(1e9), 50.0);
        let g = (45.0 - 50.0) / 95.0;
        let want = g * (1.0 - 0.25) / (1.0 - g * g * 0.25);
        assert!((m[0].re - want).abs() < 1e-12, "{} {want}", m[0].re);
        assert!(r.touchstone(1, r.band).contains("# Hz S RI R 45") && !r.touchstone(1, r.band).contains("z0 of the ports"));
        let mixed = Results { ports: vec![(1, 45.0), (2, 45.0), (3, 45.0), (4, 60.0)], ..r };
        assert!(mixed.touchstone(1, mixed.band).contains("! z0 of the ports: 45, 45, 45, 60; S is referred to 50 ohm at all of them\n# Hz S RI R 50"));
    }

    /// A small true shift in a band narrower than the shifts that are tried.
    #[test]
    fn shifts_are_found_in_narrow_bands() {
        for (a, b) in [(2.45e9, 2.46e9), (2.3e9, 2.6e9)] {
            let by = 0.0005;
            let on = |f0: f64| {
                let fs: Vec<f64> = (0..9).map(|i| a + (b - a) * i as f64 / 8.0).collect();
                let ys: Vec<_> = fs.iter().map(|f| vec![1.0 / c64::new(1.0, 60.0 * (f / f0 - f0 / f)); 16]).collect();
                Results { band: (a, b), fit: Rational::fit(&fs, &ys), ..four_port() }
            };
            let c = Check::new(&on(2.455e9), &on(2.455e9 * (1.0 - by)), "r".into());
            assert!((c.shift + by).abs() < 1e-4 && c.rest < 0.002 && c.settled(), "{a}: shift {} moved {} rest {}", c.shift, c.moved, c.rest);
            assert!((0.09..0.13).contains(&c.steep.0), "{a}: {}", c.steep.0);
        }
    }

    #[test]
    fn touchstone_goes_by_port_number() {
        let mut r = four_port();
        let want = r.touchstone(1, r.band);
        // The same lines with the ports listed as 3, 1, 4, 2.
        r.ports = vec![(3, 45.0), (1, 45.0), (4, 45.0), (2, 45.0)];
        let mut m = vec![c64::ZERO; 16];
        for (i, j) in [(0, 1), (1, 0), (2, 3), (3, 2)] {
            m[i * 4 + j] = c64::new(0.5, 0.0);
        }
        r.fit = Rational::fit(&[1e9], &[m]);
        assert_eq!(r.touchstone(1, r.band), want);
    }
}
