//! Does a layout still meet its goals when the factory does not make it exactly as drawn? Solves it
//! with copper wider and narrower, and laminates higher and lower in er and thickness: a range check,
//! not a yield. The usual mesh only tells what hurts which goal; verdicts come from signoff.
use super::{Loaded, Run, SimArgs, each, num, run};
use crate::design::{self, Design};
use crate::results::{self, Goal, Results, Trace};
use crate::sim::Fidelity;
use crate::{args, store};
use serde::Deserialize;
use serde_json::{Value, json};
use faer::c64;
use std::collections::BTreeMap;
use std::fmt::Write;

/// The argument: `true`, or amounts in place of the defaults. 0 leaves one out.
#[derive(Clone, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Fab {
    width: Option<f64>,
    er_pct: Option<f64>,
    h_pct: Option<f64>,
}

/// 1 mil on the width of a trace in 1 oz copper, mm.
const WIDTH: f64 = 0.025;
/// Laminates up to this loss are made for RF, and to closer limits.
const RF: f64 = 0.005;

/// How far one mesh may be off, by fidelity: a shift in frequency, which is what results claim for
/// it, and an error in the size of S, flat and as a share of S. The size at `design`, 0.002 and 0.02,
/// was fitted to hairpin, stub_notch, branchline, patch and layer_hop against signoff, where the shift
/// alone missed 9 of 19 goal values. Then it covered all 98 values on lpf_stubs, lpf_stepped, ring_fr4
/// and gnss_cp, which it had not seen. It failed on bpf_via_1g5, where signoff does not converge
/// either. `sketch` takes twice that and signoff a quarter, neither of them fitted.
const SKETCH: [f64; 3] = [0.008, 0.004, 0.04];
const DESIGN: [f64; 3] = [0.004, 0.002, 0.02];
const SIGNOFF: [f64; 3] = [0.001, 0.0005, 0.005];
/// At signoff the last step to a finer mesh, by 1.4, has some 1 / (1.4 - 1) times itself to go, as in
/// `results::Check::error`.
const TO_GO: f64 = 2.5;

/// Which way each of width, er and thickness is off: -1, 0 or 1.
type Off = [i8; 3];
const WORDS: [[&str; 2]; 3] = [["narrower", "wider"], ["er low", "er high"], ["thin", "thick"]];

fn name(o: &Off) -> String {
    let l: Vec<&str> = o.iter().zip(WORDS).filter(|x| *x.0 != 0).map(|(o, w)| w[usize::from(*o > 0)]).collect();
    l.join(" + ")
}

impl Fab {
    pub fn read(v: &Value) -> Result<Option<Self>, String> {
        let f = match v {
            Value::Bool(false) | Value::Null => return Ok(None),
            Value::Bool(true) => Self::default(),
            v => args::read::<Self>(v).map_err(|e| format!("vary_fab: {e}; give true, or amounts like {{\"width\": 0.025, \"er_pct\": 2, \"h_pct\": 7.5}}"))?,
        };
        if [f.width, f.er_pct, f.h_pct].iter().flatten().any(|x| !(*x >= 0.0)) || [f.er_pct, f.h_pct].iter().flatten().any(|x| *x > 50.0) {
            return Err("vary_fab: amounts are how far off either way: 0 or more, and at most 50%".into());
        }
        if f.width == Some(0.0) && f.er_pct == Some(0.0) && f.h_pct == Some(0.0) {
            return Err("vary_fab: nothing left to vary".into());
        }
        Ok(Some(f))
    }
}

/// Amounts for one design.
struct Ranges {
    /// In the units of the design.
    width: f64,
    /// Place in the stackup, and percent.
    er: Vec<(usize, f64)>,
    h: Vec<(usize, f64)>,
    text: String,
}

impl Ranges {
    fn new(f: &Fab, v: &Value) -> Result<Self, String> {
        let scale = design::scale_of(v)?;
        let width = f.width.unwrap_or(WIDTH / scale);
        let mut text = vec![];
        if width > 0.0 {
            text.push(format!("trace width +-{} mm, each edge +-{} mm ({})", num(width * scale), num(width * scale / 2.0), if f.width.is_some() { "as given" } else { "our default, 1 mil on 1 oz copper; not your fab's figure" }));
        }
        let (mut er, mut h) = (vec![], vec![]);
        // Kinds of laminate in use: for RF, and others.
        let mut kinds = [false; 2];
        for (i, l) in v["stackup"].as_array().into_iter().flatten().enumerate() {
            // Solder mask hardly matters. Air has no er to vary.
            let Some(e) = l["er"].as_f64().filter(|_| l["mask"] != json!(true)) else { continue };
            let rf = l["tand"].as_f64().is_some_and(|t| t > 0.0 && t <= RF);
            if e > 1.0 {
                kinds[usize::from(!rf)] = true;
                er.push((i, f.er_pct.unwrap_or(if rf { 2.0 } else { 5.0 })));
            }
            h.push((i, f.h_pct.unwrap_or(if rf { 7.5 } else { 10.0 })));
        }
        let both = |given: Option<f64>, rf: &str, other: &str| match given {
            Some(p) => format!("+-{}% (as given)", num(p)),
            None => [rf, other].iter().zip(kinds).filter(|x| x.1).map(|x| *x.0).collect::<Vec<_>>().join(", "),
        };
        er.retain(|x| x.1 > 0.0);
        h.retain(|x| x.1 > 0.0);
        if !er.is_empty() {
            text.push(format!("er {}", both(f.er_pct, "+-2% (our default for RF laminates)", "+-5% (our assumption for FR-4 of a known make; IPC paper: +-10% or more across all FR-4)")));
        }
        if !h.is_empty() {
            text.push(format!("thickness {}", both(f.h_pct, "+-7.5% (our default for RF laminates)", "+-10% (our default for FR-4)")));
        }
        Ok(Self { width, er, h, text: text.join("; ") })
    }

    fn axes(&self) -> [bool; 3] {
        [self.width > 0.0, !self.er.is_empty(), !self.h.is_empty()]
    }

    fn apply(&self, v: &Value, o: &Off) -> Result<Value, String> {
        let mut out = v.clone();
        // Without the noise in the last digit that would only lengthen the design.
        let tidy = |x: f64| json!((x * 1e9).round() / 1e9);
        if o[0] != 0 {
            let was = match v.get("widen") {
                None => 0.0,
                Some(Value::String(e)) => crate::expr::eval(e, &design::resolve_params(v.get("params"))?)?,
                Some(x) => x.as_f64().ok_or("widen must be a number")?,
            };
            out["widen"] = tidy(was + f64::from(o[0]) * self.width);
        }
        for (k, list, field, least) in [(1, &self.er, "er", 1.0), (2, &self.h, "h", 0.0)] {
            for (i, pct) in list.iter().filter(|_| o[k] != 0) {
                let x = out["stackup"][*i][field].as_f64().ok_or("the stackup has no numbers")?;
                out["stackup"][*i][field] = tidy((x * (1.0 + f64::from(o[k]) * pct / 100.0)).max(least));
            }
        }
        Ok(out)
    }
}

/// The worst value of a goal in one version, and how far the mesh may be off there.
#[derive(Clone, Copy, Debug)]
struct Worst {
    /// To spare; negative is a miss.
    margin: f64,
    value: f64,
    error: f64,
    /// Solved on two meshes at signoff.
    firm: bool,
    /// And these agree on what the goal is about, within its band.
    settled: bool,
}

impl Worst {
    /// A shift in frequency and an error in size, as found by comparing meshes on ten boards; at
    /// signoff also what the last finer mesh changed, by the rule that signoff uses for S.
    fn new(r: &Results, g: &Goal, pairs: &[[u32; 2]]) -> Result<Self, String> {
        let (a, b) = r.clip(g.from_ghz, g.to_ghz)?;
        let at = |r: &Results, by: f64| {
            let f = |f: f64| Some((f * (1.0 + by)).clamp(r.band.0, r.band.1) / 1e9);
            r.margin(&Goal { from_ghz: f(a), to_ghz: f(b), ..g.clone() }, pairs)
        };
        let (margin, value, _) = at(r, 0.0)?;
        let [shift, flat, share] = match r.fidelity.as_str() {
            "sketch" => SKETCH,
            "design" => DESIGN,
            _ => SIGNOFF,
        };
        let far = matches!(r.trace(&g.s, pairs)?, Trace::Far(..));
        let size = 10f64.powf(value / 20.0);
        let off = |x: f64| if x.is_finite() { (x - margin).abs() } else { 0.0 };
        let mut error: f64 = 0.0;
        for by in [-1.0, -0.5, 0.5, 1.0] {
            error = error.max(off(at(r, by * shift)?.0));
        }
        error += if far { 250.0 * shift * if g.min_pct.is_some() { 1.0 } else { 0.2 } } else { 20.0 * (1.0 + flat / size + share).log10() };
        let before = r.check.as_ref().and_then(|c| store::get(&c.before).ok()).and_then(|v| results::from_value(v).ok());
        if let Some(old) = &before {
            error = error.max(TO_GO * off(at(old, 0.0)?.0));
        }
        // What signoff calls converged, all of S over the whole sweep, is so for every goal on S.
        let settled = !far && r.check.as_ref().is_some_and(results::Check::settled) || before.as_ref().is_some_and(|old| agree(old, r, g, pairs, (a, b)));
        Ok(Self { margin, value, error, firm: before.is_some(), settled })
    }

    fn word(&self) -> &'static str {
        if !self.firm {
            "no verdict"
        } else if !self.settled {
            "not converged, no verdict"
        } else if self.margin.abs() <= self.error {
            "TOO CLOSE TO CALL"
        } else if self.margin > 0.0 {
            "holds"
        } else {
            "MISSES"
        }
    }

    fn holds(&self) -> bool {
        self.word() == "holds"
    }

    fn text(&self) -> String {
        // A range would claim more than is known.
        if self.firm && !self.settled { format!("about {:.1}", self.value) } else { format!("{:.2} +-{:.2}", self.value, self.error.max(0.01)) }
    }
}

/// Whether the last two meshes agree on the size of what a goal limits, all over its band. That is what
/// signoff asks of S as a whole, phase included, over the whole sweep: within 0.01, apart from a shift
/// of up to 0.1% in frequency. Efficiency may move by 2%, gain by 0.2 dB.
fn agree(old: &Results, new: &Results, g: &Goal, pairs: &[[u32; 2]], band: (f64, f64)) -> bool {
    let Ok(t) = new.trace(&g.s, pairs) else { return false };
    if let Trace::Far(..) = t {
        let at = |r: &Results| r.margin(g, pairs).map(|m| m.1);
        return at(old).is_ok_and(|x| at(new).is_ok_and(|y| x == y || (x - y).abs() <= if g.min_pct.is_some() { 2.0 } else { 0.2 }));
    }
    let size = |r: &Results, f: f64| r.value(&r.matrix(f), t, pairs).norm();
    let fs: Vec<f64> = (0..=60).map(|i| band.0 + (band.1 - band.0) * f64::from(i) / 60.0).collect();
    let want: Vec<f64> = fs.iter().map(|f| size(new, *f)).collect();
    // What a shift moves out of the sweep has nothing to compare with. The last value there would not do.
    let within = |f: f64| f >= old.band.0 * (1.0 - 1e-9) && f <= old.band.1 * (1.0 + 1e-9);
    (-4..=4).map(|k| 1.0 + 0.00025 * f64::from(k)).any(|k| fs.iter().zip(&want).filter(|x| within(x.0 * k)).all(|(f, w)| (size(old, f * k) - w).abs() <= 0.01))
}

/// A solved version: how it is off, its result handle, and each goal.
struct Solved {
    off: Off,
    key: String,
    goals: Vec<Worst>,
    /// For each goal, what it limits at some frequencies of its band.
    seen: Vec<Vec<c64>>,
}

/// S at frequencies across the band of a goal; or efficiency or gain, as a real number.
fn sample(r: &Results, g: &Goal, pairs: &[[u32; 2]]) -> Result<Vec<c64>, String> {
    let (a, b) = r.clip(g.from_ghz, g.to_ghz)?;
    let t = r.trace(&g.s, pairs)?;
    (0..=20).map(|i| a + (b - a) * f64::from(i) / 20.0).map(|f| match t {
        Trace::Far(..) => Ok(c64::new(r.margin(&Goal { from_ghz: Some(f / 1e9), to_ghz: Some(f / 1e9), ..g.clone() }, pairs)?.1, 0.0)),
        _ => Ok(r.value(&r.matrix(f), t, pairs)),
    }).collect()
}

/// For each goal the combination that looks worst and the room it leaves, if what the changes do to S
/// adds up at each frequency. Worst values alone would not do: a notch suffers whichever way it moves,
/// but not from two changes that cancel.
fn predict(goals: &[&Goal], drawn: &[Vec<c64>], single: &[Solved]) -> Vec<(Off, f64)> {
    // Ways to be off that were solved, for each of the three; none if it does not vary.
    let ways = [0, 1, 2].map(|k| {
        let l: Vec<i8> = single.iter().map(|s| s.off[k]).filter(|o| *o != 0).collect();
        if l.is_empty() { vec![0] } else { l }
    });
    let all: Vec<Off> = ways[0].iter().flat_map(|a| ways[1].iter().map(move |b| (*a, *b))).flat_map(|(a, b)| ways[2].iter().map(move |c| [a, b, *c])).collect();
    goals.iter().enumerate().map(|(n, g)| {
        let room = |o: &Off| (0..drawn[n].len()).map(|i| {
            let d = drawn[n][i];
            let v = single.iter().filter(|s| (0..3).any(|k| s.off[k] != 0 && s.off[k] == o[k])).fold(d, |v, s| v + s.seen[n][i] - d);
            let v = if g.s.starts_with('S') { results::db(v) } else { v.re };
            g.max_db.map_or(f64::MAX, |m| m - v).min(g.min_db.or(g.min_pct).map_or(f64::MAX, |m| v - m))
        }).fold(f64::MAX, f64::min);
        all.iter().map(|o| (*o, room(o))).min_by(|a, b| a.1.total_cmp(&b.1)).unwrap()
    }).collect()
}

/// Whether a goal stays far from its limit at design level, with one thing off and with all: by more
/// than the mesh leaves open.
fn is_far(alone: f64, together: f64, error: f64) -> bool {
    alone.min(together) > error
}

/// Whether the combination predicted to be worst, once it holds at signoff, settles single changes too.
/// Only if at design level none of them leaves less room. S is about linear in the changes, so |S| is
/// largest with all of them at an end; but it can be smallest with one alone, where two would cancel.
fn covers(alone: f64, together: f64, holds: bool) -> bool {
    holds && alone >= together
}

/// Of single changes and the room each leaves at design level, those that may be the worst at signoff:
/// the first, and whatever the error of the mesh cannot tell from it, if that comes near the limit too.
fn suspects(single: &[(Off, f64)], error: f64) -> Vec<Off> {
    let least = single.iter().map(|x| x.1).fold(f64::MAX, f64::min);
    single.iter().filter(|x| x.1 == least || x.1 <= error && x.1 - least <= error).map(|x| x.0).collect()
}

/// The change at signoff that a goal is judged by, whichever goal it was solved for: the worst, or else
/// any where it does not hold. That all hold is known only once each of `need` was solved and settled.
fn worst<'a>(firmed: &'a [Solved], g: usize, need: &[Off]) -> Option<&'a Solved> {
    let mut all: Vec<&Solved> = firmed.iter().collect();
    all.sort_by(|a, b| a.goals[g].margin.total_cmp(&b.goals[g].margin));
    let known = need.iter().all(|o| all.iter().any(|s| s.off == *o));
    all.iter().find(|s| s.goals[g].margin < 0.0 || !s.goals[g].holds()).or(all.first().filter(|_| known)).copied()
}

/// At most this many combinations are solved.
const MOST: usize = 3;

/// The combinations worth solving, by the least room beyond the error of the mesh, and those that
/// came close too but are one too many. The first is always solved.
fn choose(want: &[(Off, f64)], drawn: &[Worst]) -> (Vec<Off>, Vec<Off>) {
    let mut all: BTreeMap<Off, f64> = BTreeMap::new();
    for ((o, room), d) in want.iter().zip(drawn).filter(|x| x.0.0.iter().filter(|k| **k != 0).count() > 1) {
        let e = all.entry(*o).or_insert(f64::MAX);
        *e = e.min(room - d.error);
    }
    let mut all: Vec<(Off, f64)> = all.into_iter().collect();
    all.sort_by(|a, b| a.1.total_cmp(&b.1));
    let close = all.iter().filter(|x| x.1 <= 0.0).count().max(1).min(all.len());
    let list: Vec<Off> = all[..close].iter().map(|x| x.0).collect();
    (list[..close.min(MOST)].to_vec(), list[close.min(MOST)..].to_vec())
}

/// What an answer at signoff says when this was not asked for.
pub const UNCHECKED: &str = "factory variation not checked: this is the board exactly as drawn. Add \"vary_fab\": true to see whether it survives copper and laminate that are a little off";

pub fn check(l: &Loaded, v: &Value, drawn: &Results, f: &Fab, a: &SimArgs, left: f64, stop: super::Stop) -> Result<String, String> {
    let t = std::time::Instant::now();
    let ranges = Ranges::new(f, v)?;
    let head = format!("\nfactory variation, a range check and not a yield figure: {}", ranges.text);
    let seen: Vec<usize> = (0..l.goals.len()).filter(|k| drawn.covers(&l.goals[*k])).collect();
    let goals: Vec<&Goal> = seen.iter().map(|k| &l.goals[*k]).collect();
    let judge = |r: &Results| seen.iter().map(|k| Worst::new(r, &l.goals[*k], &l.pairs)).collect::<Result<Vec<_>, _>>();
    if seen.is_empty() {
        return Ok(format!("{head}\nskipped: no goal lies in the simulated band"));
    }
    let top = judge(drawn)?;
    if top.iter().any(|w| w.margin < 0.0) {
        return Ok(format!("{head}\nskipped: goals are missed even as drawn; meet them first"));
    }
    let signoff = a.fidelity == Some(Fidelity::Signoff);
    // What is not known as drawn is not known with changes either.
    let known = |g: usize| !signoff || top[g].firm && top[g].settled;
    if !(0..seen.len()).any(known) {
        return Ok(format!("{head}\nNO VERDICT, and nothing more solved: signoff did not converge, or ran out of time, on every goal even as drawn. Raise max_s if the warnings above say so"));
    }
    let level = SimArgs { fidelity: if signoff { Some(Fidelity::Design) } else { a.fidelity }, once: true, set: None, ..a.clone() };
    let time = || left - t.elapsed().as_secs_f64();
    let solve = |o: &Off, a: &SimArgs| -> Result<Solved, String> {
        let v = ranges.apply(v, o)?;
        // Goals and pairs go with the handle, for a closer look.
        let Run::Done { r, key, .. } = run(&v, a, time(), stop)? else { unreachable!("not a dry run") };
        l.store(&v);
        Ok(Solved { off: *o, key, goals: judge(&r)?, seen: goals.iter().map(|g| sample(&r, g, &l.pairs)).collect::<Result<_, _>>()? })
    };

    // Copper that cannot be made needs no solver.
    let (mut broken, mut open, mut single) = (vec![], vec![], vec![]);
    for (k, _) in ranges.axes().iter().enumerate().filter(|x| *x.1) {
        for by in [-1, 1] {
            let mut o = [0; 3];
            o[k] = by;
            match Design::parse(&ranges.apply(v, &o)?).map(|d| d.problems().0) {
                Ok(e) if e.is_empty() => single.push(o),
                Ok(e) => broken.push((o, e.join("; "))),
                Err(e) => broken.push((o, e)),
            }
        }
    }
    let base = solve(&[0; 3], &level)?;
    let runs = each(&single, drawn.size(), &level, |o, a| if stop() { Err("cancelled".into()) } else { Ok((*o, solve(o, a))) })?;
    let mut count = runs.len() + usize::from(signoff);
    let mut take = |runs: Vec<(Off, Result<Solved, String>)>| -> Vec<Solved> {
        runs.into_iter().filter_map(|(o, r)| r.map_err(|e| open.push((o, e))).ok()).collect()
    };
    let single = take(runs);
    let want = predict(&goals, &base.seen, &single);
    let base = base.goals;
    let (list, skipped) = choose(&want, &base);
    // One after another: at signoff each is solved on several meshes.
    let mut firm = |list: Vec<Off>| -> Result<Vec<Solved>, String> {
        let mut out = vec![];
        for o in list {
            let r = solve(&o, if signoff { a } else { &level });
            if stop() {
                return Err("cancelled".into());
            }
            count += 1;
            out.extend(take(vec![(o, r)]));
        }
        Ok(out)
    };
    let combined = firm(list)?;
    let least = |all: &[Solved], g: usize| all.iter().min_by(|a, b| a.goals[g].margin.total_cmp(&b.goals[g].margin)).map(|s| (s.off, s.key.clone(), s.goals[g]));
    let hurt: Vec<_> = (0..seen.len()).map(|g| least(&single, g)).collect();
    // The others get a verdict of their own on the change that hurts most.
    let alone = |g: usize| hurt[g].as_ref().map_or(f64::MAX, |h| h.2.margin);
    let far = |g: usize| is_far(alone(g), want[g].1, base[g].error);
    let held = |g: usize| covers(alone(g), want[g].1, combined.iter().find(|c| c.off == want[g].0).is_some_and(|c| c.goals[g].holds()));
    let mut ask: Vec<Off> = vec![];
    for g in (0..seen.len()).filter(|g| signoff && known(*g) && !far(*g) && !held(*g)) {
        for o in suspects(&single.iter().map(|s| (s.off, s.goals[g].margin)).collect::<Vec<_>>(), base[g].error) {
            if !ask.contains(&o) {
                ask.push(o);
            }
        }
    }
    let firmed = firm(ask)?;

    let labels = l.labels();
    let (mut lines, mut bad, mut close, mut both, mut loose) = (String::new(), vec![], vec![], vec![], vec![]);
    for (g, k) in seen.iter().enumerate() {
        let goal = &l.goals[*k];
        let limit = [goal.max_db.map(|m| format!(" <= {m}")), goal.min_db.map(|m| format!(" >= {m}")), goal.min_pct.map(|m| format!(" >= {m}%"))].into_iter().flatten().collect::<String>();
        write!(lines, "\n{}{limit}: as drawn {}", labels[*k], top[g].text()).unwrap();
        if !known(g) {
            write!(lines, " {}", top[g].word()).unwrap();
            loose.push(labels[*k].clone());
            continue;
        }
        let own = worst(&firmed, g, &suspects(&single.iter().map(|s| (s.off, s.goals[g].margin)).collect::<Vec<_>>(), base[g].error)).map(|s| (s.off, s.key.clone(), s.goals[g]));
        let combo = least(&combined, g);
        if let Some((o, key, w)) = own.clone().or(hurt[g].clone()) {
            write!(lines, "; one change, {}: {}", name(&o), w.text()).unwrap();
            if own.is_some() {
                write!(lines, " {} ({key})", w.word()).unwrap();
                match w.word() {
                    "MISSES" => bad.push(labels[*k].clone()),
                    "holds" => {}
                    "no verdict" | "not converged, no verdict" => loose.push(labels[*k].clone()),
                    _ => close.push(labels[*k].clone()),
                }
            } else if signoff && far(g) {
                write!(lines, " at design level, far from the limit").unwrap();
            } else if signoff && held(g) {
                write!(lines, " at design level, holds as the combination does").unwrap();
            } else {
                write!(lines, " no verdict").unwrap();
                loose.push(labels[*k].clone());
            }
        }
        if let Some((o, key, w)) = combo {
            write!(lines, "; worst combination tried, {}: {} {} ({key})", name(&o), w.text(), w.word()).unwrap();
            if w.firm && !w.holds() {
                both.push(format!("{} {}", labels[*k], w.word()));
            }
        }
    }
    let mut verdict = if !broken.is_empty() || !bad.is_empty() {
        let mut why: Vec<String> = broken.iter().map(|(o, _)| format!("cannot be made {}", name(o))).collect();
        why.extend((!bad.is_empty()).then(|| format!("{} missed", bad.join(", "))));
        format!("FAIL with one change at a time: {}", why.join("; "))
    } else if !signoff {
        format!("no verdict: these are {} level values, which only show what matters. Repeat with fidelity signoff", drawn.fidelity)
    } else if !open.is_empty() || !loose.is_empty() {
        let what = if loose.is_empty() { String::new() } else { format!(" on {}", loose.join(", ")) };
        format!("NO VERDICT{what}: see what was not solved or did not converge")
    } else if !close.is_empty() {
        format!("TOO CLOSE TO CALL with one change at a time: {}", close.join(", "))
    } else {
        "all goals hold with one change at a time".into()
    };
    if !both.is_empty() {
        write!(verdict, "; worst combination tried: {}", both.join(", ")).unwrap();
    }
    let mut out = format!("{head}\n{verdict}{lines}");
    for (o, e) in &broken {
        write!(out, "\n{}: FAIL, {e}", name(o)).unwrap();
    }
    for (o, e) in &open {
        write!(out, "\n{}: not solved, {e}", name(o)).unwrap();
    }
    if !skipped.is_empty() {
        write!(out, "\nleft out, though they may come close too: {}", skipped.iter().map(name).collect::<Vec<_>>().join("; ")).unwrap();
    }
    write!(out, "\n+- is what the mesh leaves open. Combinations are picked from changes one at a time, so another may be worse. {count} more solves took {} s, on top of {} s for the board as drawn", num(t.elapsed().as_secs_f64()), num(drawn.seconds)).unwrap();
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tools::call;

    fn board(name: &str) -> Value {
        serde_json::from_str(&std::fs::read_to_string(format!("tests/boards/{name}/design.json")).unwrap()).unwrap()
    }

    fn ask(a: &Value) -> Result<String, String> {
        call("simulate", a, &|| false).unwrap()
    }

    fn solve(v: &Value) -> Results {
        let a: SimArgs = args::read(&json!({"design": 0})).unwrap();
        match run(v, &a, 1e3, &|| false).unwrap() {
            Run::Done { r, .. } => r,
            Run::Dry(_) => unreachable!(),
        }
    }

    /// The hairpin filter with its copper wider or narrower, drawn by hand: same pitch, other widths,
    /// gaps and ends.
    fn by_hand(by: f64) -> Value {
        let (mut v, e) = (board("hairpin"), by / 2.0);
        for (k, d) in [("w50", by), ("wr", by), ("s12", -by), ("s23", -by)] {
            v["params"][k] = json!(v["params"][k].as_f64().unwrap() + d);
        }
        for (i, end) in [(1, format!("arm + {e}")), (2, format!("0 - {e}")), (3, format!("arm + {e}")), (4, format!("0 - {e}")), (5, format!("arm + {e}"))] {
            for p in [0, 3] {
                v["copper"][i]["path"][p][1] = json!(end);
            }
        }
        let (left, right) = (json!(format!("0 - xf - {e}")), json!(format!("x5 + c + xf + {e}")));
        v["copper"][0]["path"][0][0] = left.clone();
        v["ports"][0]["at"][0] = left;
        v["copper"][6]["path"][1][0] = right.clone();
        v["ports"][1]["at"][0] = right;
        v
    }

    /// Off by more than any fab, so that what is compared is far larger than what meshes differ by.
    #[test]
    fn a_filter_etched_is_the_same_as_drawn_by_hand() {
        let far = |a: &Results, b: &Results| (0..=60).map(|i| 1.6e9 + 3e7 * f64::from(i)).flat_map(|f| a.matrix(f).into_iter().zip(b.matrix(f)).map(|(x, y)| (x - y).norm()).collect::<Vec<_>>()).fold(0.0, f64::max);
        let drawn = solve(&board("hairpin"));
        for by in [0.06, -0.06] {
            let mut v = board("hairpin");
            v["widen"] = json!(by);
            let (made, hand) = (solve(&v), solve(&by_hand(by)));
            let (same, moved) = (far(&made, &hand), far(&made, &drawn));
            println!("{by}: made against hand {same:.4}, against drawn {moved:.4}");
            assert!(same < 0.03 && moved > 10.0 * same, "{by}: {same} {moved}");
        }
    }

    /// What copper does to a line, by the solver and by the ohm per mm that `line` states.
    #[test]
    fn a_wider_trace_loses_the_ohms_that_line_says() {
        let stack = json!([{"copper":"top"},{"er":4.3,"tand":0.02,"h":0.2},{"copper":"gnd","plane":true}]);
        let text = call("line", &json!({"stackup": stack, "f_ghz": 2, "lines": [{"layer":"top","w":0.36}]}), &|| false).unwrap().unwrap();
        let slope: f64 = text.split("ohm/mm: dw ").nth(1).unwrap().split_whitespace().next().unwrap().trim_end_matches(',').parse().unwrap();
        // As seen in S11 of a short line between ports of 50 ohm, not from its width.
        let z = |by: f64| {
            let r = solve(&json!({"widen": by, "stackup": stack, "copper": [{"layer":"top","path":[[0,0],[10,0]],"width":0.36}],
                "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[10,0],"layer":"top","ref":"gnd"}], "sweep": {"from_ghz":1,"to_ghz":4}}));
            // Symmetric, so of even and odd halves: Z^2 = Zeven Zodd.
            let m = r.matrix(2e9);
            let half = |g: faer::c64| (faer::c64::new(1.0, 0.0) + g) / (faer::c64::new(1.0, 0.0) - g);
            50.0 * (half(m[0] + m[1]) * half(m[0] - m[1])).sqrt().re
        };
        let (a, b) = (z(-0.04), z(0.04));
        println!("{a:.2} to {b:.2} ohm, {:.1} ohm/mm against {slope}", (b - a) / 0.08);
        assert!(((b - a) / 0.08 / slope - 1.0).abs() < 0.05, "{a} {b} {slope}");
    }

    /// The branch-line coupler meets its -17 dB by 0.65 dB, which a thicker laminate takes away.
    #[test]
    fn a_thin_margin_fails_and_a_wide_one_holds() {
        let run = |max_db: f64, fidelity: &str| ask(&json!({"design": board("branchline"), "goals": [{"s":"S11","from_ghz":2.4,"to_ghz":2.5,"max_db":max_db}], "fidelity": fidelity, "vary_fab": true, "max_s": 900})).unwrap();
        let out = run(-17.0, "signoff");
        assert!(out.contains("goals: 1/1 pass") && out.contains("FAIL with one change at a time: S11 missed") && out.contains("one change, thick:") && out.contains("MISSES"), "{out}");
        assert!(!out.contains(UNCHECKED));
        let out = run(-10.0, "signoff");
        assert!(out.contains("\nall goals hold with one change at a time") && !out.contains("MISSES") && !out.contains("CLOSE"), "{out}");
        // The usual mesh gives no verdict, whatever it finds.
        let out = run(-17.0, "design");
        assert!(out.contains("no verdict: these are design level values") && !out.contains("MISSES") && !out.contains("holds"), "{out}");
        assert!(run(-20.0, "sketch").contains("skipped: goals are missed even as drawn"));
    }

    /// An agent that does not ask is told so, once all else is well.
    #[test]
    fn signoff_says_what_was_not_checked() {
        let run = |max_db: f64, fidelity: &str| ask(&json!({"design": board("branchline"), "goals": [{"s":"S11","from_ghz":2.4,"to_ghz":2.5,"max_db":max_db}], "fidelity": fidelity})).unwrap();
        assert!(run(-17.0, "signoff").contains(UNCHECKED));
        assert!(!run(-25.0, "signoff").contains(UNCHECKED) && !run(-17.0, "design").contains(UNCHECKED));
    }

    #[test]
    fn a_gap_that_closes_fails_without_a_solver() {
        let d = json!({"stackup": [{"copper":"top"},{"er":4.3,"tand":0.02,"h":0.5},{"copper":"gnd","plane":true}],
            "copper": [{"layer":"top","net":"A","path":[[0,0],[10,0]],"width":0.95},{"layer":"top","net":"B","path":[[0,1.01],[10,1.01]],"width":0.95}],
            "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[10,0],"layer":"top","ref":"gnd"}],
            "goals": [{"s":"S21","from_ghz":1,"to_ghz":2,"min_db":-3}]});
        let run = |f: Value| ask(&json!({"design": d, "fidelity": "sketch", "vary_fab": f}));
        let out = run(json!({"width": 0.08})).unwrap();
        assert!(out.contains("FAIL with one change at a time: cannot be made wider") && out.contains("a gap beside copper[") && out.contains("closes near"), "{out}");
        assert!(out.contains("trace width +-0.08 mm, each edge +-0.04 mm (as given)"), "{out}");
        assert!(!run(json!({"width": 0.04, "er_pct": 0, "h_pct": 0})).unwrap().contains("FAIL"));
        for (f, want) in [(json!({"etch": 1}), "vary_fab: unknown field `etch`"), (json!({"er_pct": -2}), "0 or more"), (json!({"width": 0, "er_pct": 0, "h_pct": 0}), "nothing left"), (json!(3), "give true")] {
            let e = run(f).unwrap_err();
            assert!(e.contains(want), "{want}: {e}");
        }
        let e = ask(&json!({"design": d, "goals": [], "vary_fab": true})).unwrap_err();
        assert!(e.contains("needs goals"), "{e}");
        assert!(ask(&json!({"design": d, "set": [{}, {}], "vary_fab": true})).unwrap_err().contains("one version"));
        assert!(ask(&json!({"design": [], "goals": [{"s":"S11","max_db":-10}], "vary_fab": true})).unwrap_err().contains("JSON object"));
    }

    #[test]
    fn ranges_follow_the_stackup() {
        let v = json!({"units": "mil", "params": {"x": 1}, "widen": "x/2", "stackup": [{"er":3.5,"h":1,"mask":true},{"copper":"top"},{"er":3.66,"tand":0.0037,"h":20},{"copper":"in"},{"er":1.0,"h":40},{"er":1.02,"tand":0.02,"h":8},{"copper":"gnd","plane":true}]});
        let r = Ranges::new(&Fab::default(), &v).unwrap();
        assert!((r.width - 0.025 / 0.0254).abs() < 1e-9 && r.er == [(2, 2.0), (5, 5.0)] && r.h == [(2, 7.5), (4, 10.0), (5, 10.0)]);
        assert!(r.text.contains("trace width +-0.025 mm, each edge +-0.0125 mm") && r.text.contains("RF laminates") && r.text.contains("FR-4"), "{}", r.text);
        let w = r.apply(&v, &[1, -1, 1]).unwrap();
        assert!((w["widen"].as_f64().unwrap() - 0.5 - r.width).abs() < 1e-8);
        assert_eq!((&w["stackup"][2]["er"], &w["stackup"][2]["h"], &w["stackup"][5]["er"], &w["stackup"][0]), (&json!(3.5868), &json!(21.5), &json!(1.0), &v["stackup"][0]));
        assert_eq!(r.apply(&v, &[0; 3]).unwrap(), v);
    }

    #[test]
    fn combinations_go_by_goal() {
        let w = |margin: f64| Worst { margin, value: 0.0, error: 0.5, firm: false, settled: true };
        // A dip that every change moves: high er and wide copper down, thick laminate up. The limit holds
        // at both ends of the band, so the worst is what adds up to one side.
        let g: Goal = serde_json::from_value(json!({"s": "S11", "max_db": -10})).unwrap();
        let dip = |at: f64| vec![(0..=20).map(|i| c64::new(0.0, 0.02 * (f64::from(i) - 10.0 - at))).collect::<Vec<_>>()];
        let one = |k: usize, by: i8, at: f64| { let mut off = [0; 3]; off[k] = by; Solved { off, key: String::new(), goals: vec![], seen: dip(at) } };
        let single = [one(0, 1, -1.0), one(0, -1, 1.0), one(1, 1, -4.0), one(1, -1, 3.9), one(2, 1, 2.0), one(2, -1, -2.1)];
        let want = predict(&[&g], &dip(0.0), &single);
        assert!(want[0].0 == [1, 1, -1] && (want[0].1 - (-10.0 - 20.0 * (0.02 * 17.1f64).log10())).abs() < 1e-9, "{want:?}");
        // What was not solved, or does not vary, stays out.
        assert_eq!(predict(&[&g], &dip(0.0), &single[1..4])[0].0, [-1, -1, 0]);
        // A passband that either of two changes all but closes, while both together open it again: every
        // combination holds, and only the single change tells.
        let g: Goal = serde_json::from_value(json!({"s": "S21", "min_db": -6})).unwrap();
        let flat = |x: f64| vec![vec![c64::new(x, 0.0); 21]];
        let one = |k: usize, by: i8, x: f64| { let mut off = [0; 3]; off[k] = by; Solved { off, key: String::new(), goals: vec![], seen: flat(x) } };
        let want = predict(&[&g], &flat(1.0), &[one(0, 1, 1.9), one(0, -1, 0.1), one(1, 1, 1.9), one(1, -1, 0.1)]);
        let (together, alone) = (want[0].1, 20.0 * 0.1f64.log10() + 6.0);
        assert!(together > 4.0 && alone < -13.0, "{want:?}");
        assert!(!is_far(alone, together, 0.5) && !covers(alone, together, true));
        assert!(is_far(5.0, together, 0.5) && covers(5.0, together, true) && !covers(5.0, together, false) && !is_far(5.0, 0.4, 0.5));
        // Two changes too alike for the usual mesh to rank: both are solved, and the one that looked
        // better may be the one that comes too close.
        let (thin, thick) = ([0, 0, -1], [0, 0, 1]);
        assert_eq!(suspects(&[(thin, 0.3), (thick, 0.4), ([1, 0, 0], 2.0)], 0.5), [thin, thick]);
        assert_eq!(suspects(&[(thin, 5.3), (thick, 5.4)], 0.5), [thin]);
        let at = |off: Off, m: f64| Solved { off, key: String::new(), goals: vec![Worst { firm: true, ..w(m) }], seen: vec![] };
        let pick = |l: &[Solved]| worst(l, 0, &[thin, thick]).map(|s| (s.off, s.goals[0].word()));
        assert_eq!(pick(&[at(thin, 0.96), at(thick, -0.09)]), Some((thick, "TOO CLOSE TO CALL")));
        assert_eq!(pick(&[at(thin, 0.96), at(thick, 0.7)]), Some((thick, "holds")));
        assert_eq!((pick(&[at(thin, 0.96)]), pick(&[at(thin, -0.96)])), (None, Some((thin, "MISSES"))));
        let drawn = [w(3.0), w(3.0)];
        // Far from any limit one is solved all the same; of many close ones three, and the rest is named.
        assert_eq!(choose(&[([1, 1, 1], 5.0), ([1, 1, -1], 4.0)], &drawn), (vec![[1, 1, -1]], vec![]));
        let many = [([1, 1, 1], 0.1), ([1, 1, -1], 0.0), ([1, -1, 1], -1.0), ([-1, 1, 1], 0.2), ([0, 0, 1], -9.0)];
        assert_eq!(choose(&many, &[w(1.0); 5]), (vec![[1, -1, 1], [1, 1, -1], [1, 1, 1]], vec![[-1, 1, 1]]));
        assert_eq!([w(1.0), Worst { firm: true, ..w(0.4) }, Worst { firm: true, ..w(-0.4) }, Worst { firm: true, ..w(0.6) }, Worst { firm: true, ..w(-0.6) }].map(|w| w.word()), ["no verdict", "TOO CLOSE TO CALL", "TOO CLOSE TO CALL", "holds", "MISSES"]);
        assert_eq!(Worst { firm: true, settled: false, ..w(9.0) }.word(), "not converged, no verdict");
    }

    /// A sweep that ends where the goal does: signoff converges but for a small shift, and so must the goal.
    #[test]
    fn a_sweep_no_wider_than_the_goal_is_no_less_converged() {
        let a: SimArgs = args::read(&json!({"design": 0, "fidelity": "signoff", "from_ghz": 5.76, "to_ghz": 5.84})).unwrap();
        let Run::Done { r, .. } = run(&board("patch"), &a, 1e3, &|| false).unwrap() else { unreachable!() };
        let g: Goal = serde_json::from_value(json!({"s": "S11", "from_ghz": 5.76, "to_ghz": 5.84, "max_db": -10})).unwrap();
        let (w, c) = (Worst::new(&r, &g, &[]).unwrap(), r.check.as_ref().unwrap());
        assert!(c.settled() && c.moved > 0.01 && c.shift != 0.0, "no longer a case of a shift: {c:?}");
        assert!(w.settled && w.holds(), "{} {}", w.text(), w.word());
        let old = results::from_value(store::get(&c.before).unwrap()).unwrap();
        assert!(agree(&old, &r, &g, &[], (5.76e9, 5.84e9)));
    }

    /// This one still moves from mesh to mesh at signoff, so neither a pass nor a range is known.
    #[test]
    fn no_verdict_where_signoff_does_not_converge() {
        let v: Value = serde_json::from_str(&std::fs::read_to_string("tests/measured/bpf_via_1g5/design.json").unwrap()).unwrap();
        let a: SimArgs = args::read(&json!({"design": 0, "fidelity": "signoff"})).unwrap();
        let Run::Done { r, .. } = run(&v, &a, 1e3, &|| false).unwrap() else { unreachable!() };
        let g: Goal = serde_json::from_value(json!({"s": "S11", "from_ghz": 1.5, "to_ghz": 1.6, "max_db": -5})).unwrap();
        let w = Worst::new(&r, &g, &[]).unwrap();
        println!("{} {}", w.text(), w.word());
        assert!(w.word() == "not converged, no verdict" && !w.text().contains("+-") && w.margin > 5.0);
        let out = ask(&json!({"design": v, "goals": [g], "fidelity": "signoff", "vary_fab": true, "max_s": 900})).unwrap();
        assert!(out.contains("NO VERDICT") && !out.contains("holds") && !out.contains("goals hold"), "{out}");
    }
}
