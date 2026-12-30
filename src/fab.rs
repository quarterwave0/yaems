//! Does a layout still meet its goals when the factory does not make it exactly as drawn? Solves it
//! with copper wider and narrower, and laminates higher and lower in er and thickness: a range check,
//! not a yield. The usual mesh only tells what hurts which goal; verdicts come from signoff.
use super::{Loaded, Run, SimArgs, each, num, run};
use crate::design::{self, Design};
use crate::results::{self, Goal, Results, Trace};
use crate::store;
use crate::verdict::Worst;
use crate::sim::Fidelity;
use crate::args;
use serde::Deserialize;
use serde_json::{Value, json};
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

/// Which way each of width, er and thickness is off, in percent of its amount: mostly -100, 0 or 100.
type Off = [i8; 3];
const ALL: i8 = 100;
const WORDS: [[&str; 2]; 3] = [["narrower", "wider"], ["er low", "er high"], ["thin", "thick"]];

fn name(o: &Off) -> String {
    let l: Vec<&str> = o.iter().zip(WORDS).filter(|x| *x.0 != 0).map(|(o, w)| w[usize::from(*o > 0)]).collect();
    let part = o.iter().map(|k| k.abs()).max().unwrap_or(0);
    l.join(" + ") + &if part == ALL { String::new() } else { format!(", {part}% of the way") }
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
        let unit = design::Unit::of(scale);
        let width = f.width.unwrap_or(WIDTH / scale);
        let mut text = vec![];
        if width > 0.0 {
            text.push(format!("trace width +-{}, each edge +-{} ({})", unit.fine(width * scale), unit.fine(width * scale / 2.0), if f.width.is_some() { "as given" } else { "our default, 1 mil on 1 oz copper; not your fab's figure" }));
        }
        let (mut er, mut h) = (vec![], vec![]);
        // Kinds of laminate in use, for RF and others: those with an er to vary, and all.
        let mut kinds = [[false; 2]; 2];
        for (i, l) in v["stackup"].as_array().into_iter().flatten().enumerate() {
            // Solder mask hardly matters. Air has no er to vary.
            let Some(e) = l["er"].as_f64().filter(|_| l["mask"] != json!(true)) else { continue };
            let rf = l["tand"].as_f64().is_some_and(|t| t > 0.0 && t <= RF);
            if e > 1.0 {
                kinds[0][usize::from(!rf)] = true;
                er.push((i, f.er_pct.unwrap_or(if rf { 2.0 } else { 5.0 })));
            }
            kinds[1][usize::from(!rf)] = true;
            h.push((i, f.h_pct.unwrap_or(if rf { 7.5 } else { 10.0 })));
        }
        let both = |given: Option<f64>, kinds: [bool; 2], rf: &str, other: &str| match given {
            Some(p) => format!("+-{}% (as given)", num(p)),
            None => [rf, other].iter().zip(kinds).filter(|x| x.1).map(|x| *x.0).collect::<Vec<_>>().join(", "),
        };
        er.retain(|x| x.1 > 0.0);
        h.retain(|x| x.1 > 0.0);
        if !er.is_empty() {
            text.push(format!("er {}", both(f.er_pct, kinds[0], "+-2% (our default for RF laminates)", "+-5% (our assumption for FR-4 of a known make; IPC paper: +-10% or more across all FR-4)")));
        }
        if !h.is_empty() {
            text.push(format!("thickness {}", both(f.h_pct, kinds[1], "+-7.5% (our default for RF laminates)", "+-10% (our default for FR-4)")));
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
            out["widen"] = tidy(was + f64::from(o[0]) / f64::from(ALL) * self.width);
        }
        for (k, list, field, least) in [(1, &self.er, "er", 1.0), (2, &self.h, "h", 0.0)] {
            for (i, pct) in list.iter().filter(|_| o[k] != 0) {
                let x = out["stackup"][*i][field].as_f64().ok_or("the stackup has no numbers")?;
                out["stackup"][*i][field] = tidy((x * (1.0 + f64::from(o[k]) / f64::from(ALL) * pct / 100.0)).max(least));
            }
        }
        Ok(out)
    }
}

/// A solved version: how it is off, its result handle, and each goal.
struct Solved {
    off: Off,
    key: String,
    goals: Vec<Worst>,
    /// Why signoff stopped short of a verdict.
    short: Option<String>,
}

/// Every way for all that varies to be off at once, by the single changes that could be solved. Which
/// is worst cannot be told from single changes: they add up in S only while they turn its phase
/// little, and a filter whose passband moves is past that.
fn mixes(single: &[Off]) -> Vec<Off> {
    let ways = [0, 1, 2].map(|k| {
        let l: Vec<i8> = single.iter().map(|o| o[k]).filter(|o| *o != 0).collect();
        if l.is_empty() { vec![0] } else { l }
    });
    let all = ways[0].iter().flat_map(|a| ways[1].iter().map(move |b| (*a, *b))).flat_map(|(a, b)| ways[2].iter().map(move |c| [a, b, *c]));
    all.filter(|o| o.iter().filter(|k| **k != 0).count() > 1).collect()
}

/// How far S sits lower in frequency in `new`, as a share, by the size of one trace over the band.
fn shift(old: &Results, new: &Results, t: Trace, pairs: &[[u32; 2]]) -> f64 {
    let (a, b) = (old.band.0.max(new.band.0), old.band.1.min(new.band.1));
    let n = 400;
    let size = |r: &Results| (0..=n).map(|i| r.value(&r.matrix(a + (b - a) * f64::from(i) / f64::from(n)), t, pairs).norm()).collect::<Vec<f64>>();
    let (was, now) = (size(old), size(new));
    if !(b > a) {
        return 0.0;
    }
    let off = |u: f64| {
        let l: Vec<f64> = now.iter().enumerate().filter_map(|(i, y)| {
            let f = a + (b - a) * i as f64 / f64::from(n);
            let x = (f * (1.0 + u) - a) / (b - a) * f64::from(n);
            let k = x.floor();
            let y0 = *was.get(k as usize).filter(|_| x >= 0.0)?;
            let y1 = *was.get(k as usize + 1).unwrap_or(&y0);
            Some((y0 + (y1 - y0) * (x - k) - y).powi(2))
        }).collect();
        // Little of the band left tells nothing.
        if 2 * l.len() < now.len() { f64::MAX } else { l.iter().sum::<f64>() / l.len() as f64 }
    };
    (-200..=200).map(|k| 0.001 * f64::from(k)).map(|u| (off(u), u)).min_by(|x, y| x.0.total_cmp(&y.0).then(x.1.abs().total_cmp(&y.1.abs()))).map_or(0.0, |x| x.1)
}

/// Where between the board as drawn and one that is off all the way a goal is worse than at either, in
/// percent: a resonance that moves from one side of its band to the other passes it on the way.
fn passing(drawn: &Results, by: f64, g: &Goal, pairs: &[[u32; 2]], room: f64) -> Option<(f64, i8)> {
    let (a, b) = drawn.clip(g.from_ghz, g.to_ghz).ok()?;
    let (lo, hi) = ((a * (1.0 + by.min(0.0))).max(drawn.band.0), (b * (1.0 + by.max(0.0))).min(drawn.band.1));
    let (margin, _, f) = drawn.margin(&Goal { from_ghz: Some(lo / 1e9), to_ghz: Some(hi / 1e9), ..g.clone() }, pairs).ok()?;
    if margin >= room || (a..=b).contains(&f) {
        return None;
    }
    // When it is in the middle of the band, or as far that way as it comes.
    let part = (f / (0.5 * (a + b)) - 1.0) / by;
    (0.03..0.97).contains(&((f / if by > 0.0 { b } else { a } - 1.0) / by)).then(|| (margin, (100.0 * part).clamp(3.0, 97.0).round() as i8))
}

/// Whether the combination that is worst at design level, once it holds at signoff, settles single
/// changes too. Only if at design level none of them leaves less room, as one alone does where two
/// would cancel.
fn covers(alone: f64, together: f64, holds: bool) -> bool {
    holds && alone >= together
}

/// Of single changes, or of combinations, those that may miss at signoff, by the room each leaves at
/// design level and what the mesh leaves open there, which one that looks better may have more of. The
/// worst first: for 60 of 65 goals on 15 boards the combination with the least room was the worst at
/// signoff too, or within 0.01 dB of it. If there are none, the goal stays far from its limit.
fn suspects(mut all: Vec<(Off, f64, f64)>) -> Vec<Off> {
    all.sort_by(|a, b| a.1.total_cmp(&b.1));
    // Without a number, no room is known.
    all.iter().filter(|x| !(x.1 > x.2)).map(|x| x.0).collect()
}

/// What tells something about a goal: `need`, solved for it, and what was solved for another if signoff
/// gave a verdict.
fn judged<'a>(firmed: &'a [Solved], g: usize, need: &[Off]) -> impl Iterator<Item = &'a Solved> {
    firmed.iter().filter(move |s| s.goals[g].known() || need.contains(&s.off))
}

/// The change, or combination, at signoff that a goal is judged by, whichever goal it was solved for:
/// the worst that surely misses, or else any where it does not hold. That all hold is known only once each of
/// `need` was solved. None too if nothing was needed, as another one says little about the worst.
fn worst<'a>(firmed: &'a [Solved], g: usize, need: &[Off]) -> Option<&'a Solved> {
    let mut all: Vec<&Solved> = judged(firmed, g, need).collect();
    all.sort_by(|a, b| a.goals[g].margin.total_cmp(&b.goals[g].margin));
    let known = !need.is_empty() && need.iter().all(|o| all.iter().any(|s| s.off == *o));
    let bad = all.iter().find(|s| s.goals[g].misses()).or(all.iter().find(|s| !s.goals[g].holds()));
    bad.or(all.first().filter(|_| known)).copied()
}

/// Why signoff stopped before two meshes agreed, if not for having no finer one.
fn short(r: &Results) -> Option<String> {
    r.notes.iter().find(|n| n.starts_with("solved on one mesh only") || n.starts_with("not converged, and")).cloned()
}

/// What an answer at signoff says when this was not asked for.
pub const UNCHECKED: &str = "factory variation not checked: this is the board exactly as drawn. Add \"vary_fab\": true to see whether it survives copper and laminate that are a little off";

pub fn check(l: &Loaded, v: &Value, drawn: &Results, f: &Fab, a: &SimArgs, left: f64, stop: super::Stop) -> Result<String, String> {
    let t = std::time::Instant::now();
    let ranges = Ranges::new(f, v)?;
    let head = format!("\nfactory variation, a range check and not a yield figure: {}", ranges.text);
    let seen: Vec<usize> = (0..l.goals.len()).filter(|k| drawn.covers(&l.goals[*k])).collect();
    let judge = |r: &Results| seen.iter().map(|k| Worst::new(r, &l.goals[*k], &l.pairs)).collect::<Result<Vec<_>, _>>();
    if seen.is_empty() {
        return Ok(format!("{head}\nskipped: no goal lies in the simulated band"));
    }
    if ranges.axes() == [false; 3] {
        return Ok(format!("{head}nothing\nskipped: with these amounts nothing on this board varies"));
    }
    // What a result says itself is not to be trusted settles nothing, nor does half a sweep.
    let sound = |r: &Results| match r.notes.iter().find(|n| n.contains("do not trust it")) {
        _ if r.cut => Err("ran out of time in the middle of the sweep. Raise max_s".to_owned()),
        Some(n) => Err(n.clone()),
        None => Ok(()),
    };
    if let (Err(e), false) = (sound(drawn), drawn.cut) {
        return Ok(format!("{head}\nNO VERDICT, and nothing more solved: as drawn, {e}"));
    }
    let top = judge(drawn)?;
    if top.iter().any(|w| w.margin < 0.0) {
        return Ok(format!("{head}\nskipped: goals are missed even as drawn; meet them first"));
    }
    let signoff = a.fidelity == Some(Fidelity::Signoff);
    // What is not known as drawn is not known with changes either.
    let known = |g: usize| !signoff || top[g].known();
    if !(0..seen.len()).any(known) {
        return Ok(format!("{head}\nNO VERDICT, and nothing more solved: as drawn, {}", short(drawn).unwrap_or("signoff did not converge within the band of any goal".into())));
    }
    let level = SimArgs { fidelity: if signoff { Some(Fidelity::Design) } else { a.fidelity }, once: true, set: None, ..a.clone() };
    let time = || left - t.elapsed().as_secs_f64();
    let solve = |o: &Off, a: &SimArgs| -> Result<Solved, String> {
        let v = ranges.apply(v, o)?;
        // Goals and pairs go with the handle, for a closer look.
        let Run::Done { r, key, .. } = run(&v, a, time(), stop)? else { unreachable!("not a dry run") };
        l.store(&v);
        sound(&r)?;
        Ok(Solved { off: *o, key, goals: judge(&r)?, short: short(&r) })
    };

    // Copper that cannot be made needs no solver.
    let (mut broken, mut open, mut single) = (vec![], vec![], vec![]);
    for (k, _) in ranges.axes().iter().enumerate().filter(|x| *x.1) {
        for by in [-ALL, ALL] {
            let mut o = [0; 3];
            o[k] = by;
            match Design::parse(&ranges.apply(v, &o)?).map(|d| d.problems().0) {
                Ok(e) if e.is_empty() => single.push(o),
                Ok(e) => broken.push((o, e.join("; "))),
                Err(e) => broken.push((o, e)),
            }
        }
    }
    // The mesh of signoff is finer, so its size would not tell how many of these fit side by side.
    let (base, size, plain) = match run(v, &level, time(), stop)? {
        Run::Done { r, .. } => {
            sound(&r)?;
            (judge(&r)?, r.size(), r)
        }
        Run::Dry(_) => unreachable!("not a dry run"),
    };
    let rough = |list: &[Off]| each(list, size, &level, |o, a| if stop() { Err("cancelled".into()) } else { Ok((*o, solve(o, a))) });
    let runs = rough(&single)?;
    let mut count = runs.len() + usize::from(signoff);
    let mut take = |runs: Vec<(Off, Result<Solved, String>)>| -> Vec<Solved> {
        runs.into_iter().filter_map(|(o, r)| r.map_err(|e| open.push((o, e))).ok()).collect()
    };
    let mut single = take(runs);
    let runs = rough(&mixes(&single.iter().map(|s| s.off).collect::<Vec<_>>()))?;
    count += runs.len();
    let mut mixed = take(runs);
    // What lies between is no worse than the ends, unless a resonance passes a goal there.
    let mut more: Vec<Off> = vec![];
    for (g, k) in seen.iter().enumerate().filter(|x| known(x.0)) {
        let (goal, t) = (&l.goals[*k], drawn.trace(&l.goals[*k].s, &l.pairs)?);
        if matches!(t, Trace::Far(..)) {
            continue;
        }
        for all in [&single, &mixed] {
            let ends = all.iter().map(|s| s.goals[g].margin).fold(top[g].margin, f64::min);
            let near = all.iter().filter_map(|s| {
                let r = store::get(&s.key).and_then(results::from_value).ok()?;
                let (margin, part) = passing(drawn, shift(&plain, &r, t, &l.pairs), goal, &l.pairs, ends.min(top[g].error))?;
                Some((margin, s.off.map(|o| (f64::from(o) * f64::from(part) / 100.0).round() as i8)))
            }).min_by(|a, b| a.0.total_cmp(&b.0));
            more.extend(near.map(|x| x.1).filter(|o| !more.contains(o)));
        }
    }
    let runs = rough(&more)?;
    count += runs.len();
    for s in take(runs) {
        if s.off.iter().filter(|k| **k != 0).count() > 1 { mixed.push(s) } else { single.push(s) }
    }
    let least = |all: &[Solved], g: usize| all.iter().min_by(|a, b| a.goals[g].margin.total_cmp(&b.goals[g].margin)).map(|s| (s.off, s.key.clone(), s.goals[g]));
    let hurt: Vec<_> = (0..seen.len()).map(|g| least(&single, g)).collect();
    let most: Vec<_> = (0..seen.len()).map(|g| least(&mixed, g)).collect();
    // On the slope of a filter the mesh leaves more open than where it was drawn to be.
    let open_at = |s: &Solved, g: usize| s.goals[g].error.max(base[g].error);
    let doubt = |all: &[Solved], g: usize| suspects(all.iter().map(|s| (s.off, s.goals[g].margin, open_at(s, g))).collect());
    // Combinations get a verdict for each goal they may miss, and in any case for the goal that comes
    // nearest to it. What signoff cannot tell as drawn needs no more.
    let spare = |g: usize| mixed.iter().map(|s| s.goals[g].margin - open_at(s, g)).fold(f64::MAX, f64::min);
    let nearest = (0..seen.len()).filter(|g| known(*g)).min_by(|a, b| spare(*a).total_cmp(&spare(*b)));
    let need: Vec<[Vec<Off>; 2]> = (0..seen.len()).map(|g| {
        let mut mix = doubt(&mixed, g);
        if mix.is_empty() && nearest == Some(g) {
            mix.extend(most[g].iter().map(|w| w.0));
        }
        [mix, doubt(&single, g)]
    }).collect();
    let margin = |w: &Option<(Off, String, Worst)>| w.as_ref().map_or(f64::MAX, |w| w.2.margin);
    let (alone, together) = (|g: usize| margin(&hurt[g]), |g: usize| margin(&most[g]));
    let of = |firmed: &[Solved], g: usize, need: &[Off]| worst(firmed, g, need).map(|s| (s.off, s.key.clone(), s.goals[g]));
    let held = |combined: &[Solved], g: usize| covers(alone(g), together(g), of(combined, g, &need[g][0]).is_some_and(|w| w.2.holds()));
    let (mut combined, mut firmed, mut tried): (Vec<Solved>, Vec<Solved>, Vec<Off>) = (vec![], vec![], vec![]);
    // Round by round: for each goal the next that may be the worst, until one is bad enough that the
    // others, which look better, no longer matter. All of a round are needed, so they go side by side.
    loop {
        let next = |done: &[Solved], g: usize, need: &[Off], enough: fn(&Worst) -> bool| {
            if judged(done, g, need).any(|s| enough(&s.goals[g])) { None } else { need.iter().find(|o| !tried.contains(o)).copied() }
        };
        let (mut joint, mut one): (Vec<Off>, Vec<Off>) = (vec![], vec![]);
        for g in (0..seen.len()).filter(|g| signoff && known(*g)) {
            let mix = next(&combined, g, &need[g][0], Worst::misses);
            // A change alone needs no verdict of its own if the combination holds and covers it. That is
            // worth waiting for, unless at design level it does not.
            let wait = mix.is_some() && covers(alone(g), together(g), together(g) > 0.0);
            let own = if wait || held(&combined, g) { None } else { next(&firmed, g, &need[g][1], Worst::misses) };
            joint.extend(mix.filter(|o| !joint.contains(o)));
            one.extend(own.filter(|o| !one.contains(o)));
        }
        if joint.is_empty() && one.is_empty() {
            break;
        }
        let list = [joint.clone(), one].concat();
        let runs = crate::compute::side_by_side(&list, drawn.size().1, |o| (*o, solve(o, a)));
        if stop() {
            return Err("cancelled".into());
        }
        count += list.len();
        tried.extend(list);
        for s in take(runs) {
            if joint.contains(&s.off) { combined.push(s) } else { firmed.push(s) }
        }
    }
    let joint: Vec<_> = (0..seen.len()).map(|g| of(&combined, g, &need[g][0])).collect();

    let labels = l.labels();
    let (mut lines, mut bad, mut close, mut both, mut loose, mut thin) = (String::new(), vec![], vec![], vec![], vec![], vec![]);
    for (g, k) in seen.iter().enumerate() {
        let goal = &l.goals[*k];
        let limit = [goal.max_db.map(|m| format!(" <= {m}")), goal.min_db.map(|m| format!(" >= {m}")), goal.min_pct.map(|m| format!(" >= {m}%"))].into_iter().flatten().collect::<String>();
        write!(lines, "\n{}{limit}: as drawn {}", labels[*k], top[g].text()).unwrap();
        if !known(g) {
            write!(lines, " {}", top[g].word()).unwrap();
            loose.push(labels[*k].clone());
            continue;
        }
        if signoff && !top[g].holds() {
            write!(lines, " {}", top[g].word()).unwrap();
            thin.push(labels[*k].clone());
        }
        let own = of(&firmed, g, &need[g][1]);
        if let Some((o, key, w)) = own.clone().or(hurt[g].clone()) {
            write!(lines, "; one change, {}: {}", name(&o), w.text()).unwrap();
            if own.is_some() {
                write!(lines, " {} ({key})", w.word()).unwrap();
                match w.word() {
                    _ if !w.known() => loose.push(labels[*k].clone()),
                    "MISSES" => bad.push(labels[*k].clone()),
                    "holds" => {}
                    _ => close.push(labels[*k].clone()),
                }
            } else if signoff && need[g][1].is_empty() {
                write!(lines, " at design level, far from the limit").unwrap();
            } else if signoff && held(&combined, g) {
                write!(lines, " at design level, holds as the combination does").unwrap();
            } else {
                write!(lines, " no verdict").unwrap();
                loose.push(labels[*k].clone());
            }
        }
        let Some((o, key, rough)) = &most[g] else { continue };
        if !signoff {
            write!(lines, "; worst combination, {}: {} no verdict ({key})", name(o), rough.text()).unwrap();
            continue;
        }
        if let Some((o, key, w)) = &joint[g] {
            write!(lines, "; worst combination, {}: {} {} ({key})", name(o), w.text(), w.word()).unwrap();
            if !w.holds() {
                both.push(format!("{} {}", labels[*k], w.word()));
            }
        } else {
            let far = need[g][0].is_empty();
            write!(lines, "; worst combination, {}: {} at design level, {}", name(o), rough.text(), if far { "far from the limit" } else { "no verdict" }).unwrap();
            if !far && !loose.contains(&labels[*k]) {
                loose.push(labels[*k].clone());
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
    } else if !thin.is_empty() {
        format!("TOO CLOSE TO CALL even as drawn: {}", thin.join(", "))
    } else if !close.is_empty() {
        format!("TOO CLOSE TO CALL with one change at a time: {}", close.join(", "))
    } else {
        format!("all goals {}hold with one change at a time{}", if seen.len() < l.goals.len() { "within the simulated band " } else { "" }, if both.is_empty() && !mixed.is_empty() { ", and with all of them at once whichever way each is off" } else { "" })
    };
    if !both.is_empty() {
        write!(verdict, "; worst combination: {}", both.join(", ")).unwrap();
    }
    let mut out = format!("{head}\n{verdict}{lines}");
    for (o, e) in &broken {
        write!(out, "\n{}: FAIL, {e}", name(o)).unwrap();
    }
    for (o, e) in &open {
        write!(out, "\n{}: not solved, {e}", name(o)).unwrap();
    }
    for s in firmed.iter().chain(&combined).filter(|s| s.goals.iter().any(|w| !w.known())) {
        if let Some(e) = &s.short {
            write!(out, "\n{}: {e}", name(&s.off)).unwrap();
        }
    }
    write!(out, "\n+- is what the mesh leaves open. {count} more solves took {} s, on top of {} s for the board as drawn", num(t.elapsed().as_secs_f64()), num(drawn.seconds)).unwrap();
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::results;
    use crate::verdict::agree;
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

    /// Three changes at once move the passband of this filter so far that their sum in S, by which
    /// combinations were once picked, pointed to one that loses 0.2 dB less.
    #[test]
    fn the_worst_combination_is_solved_not_guessed() {
        let (v, l) = (board("hairpin"), json!([{"s":"S21","from_ghz":2.4,"to_ghz":2.4835,"min_db":-3}]));
        let g: Goal = serde_json::from_value(l[0].clone()).unwrap();
        let r = Ranges::new(&Fab::default(), &v).unwrap();
        let ends = || [-ALL, ALL].into_iter();
        let all = ends().flat_map(|a| ends().flat_map(move |b| ends().map(move |c| [a, b, c])));
        let (o, loss) = all.map(|o| (o, solve(&r.apply(&v, &o).unwrap()).margin(&g, &[]).unwrap().1)).min_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
        let out = ask(&json!({"design": v, "goals": l, "vary_fab": true})).unwrap();
        assert!(out.contains(&format!("worst combination, {}: {loss:.2} +-", name(&o))) && out.contains("14 more solves"), "{} {loss}: {out}", name(&o));
    }

    /// Every suspect is solved until one surely misses: one that is too close to call may hide it.
    #[test]
    fn a_sure_miss_is_not_hidden_by_a_close_call() {
        let out = ask(&json!({"design": board("hairpin"), "goals": [{"s":"S11","from_ghz":2.45,"to_ghz":2.46,"max_db":-24.91}], "vary_fab": true, "fidelity": "signoff", "max_s": 900})).unwrap();
        assert!(out.contains("FAIL with one change at a time: S11 missed"), "{out}");
    }

    /// The notch of a resonator beside a line sits above the goal as drawn and below it with er high.
    #[test]
    fn a_resonance_that_passes_the_goal_is_seen() {
        let out = ask(&json!({"design": {"params": {"L": 15.5, "s": 0.35, "w": 1.1}, "stackup": [{"copper": "top"}, {"er": 3.6, "tand": 0.006, "h": 0.5}, {"copper": "gnd", "plane": true}], "copper": [{"layer": "top", "net": "A", "path": [[-12, 0], [12, 0]], "width": "w"}, {"layer": "top", "net": "B", "path": [["0-L/2", "w+s"], ["L/2", "w+s"]], "width": "w"}], "ports": [{"id": 1, "at": [-12, 0], "layer": "top", "ref": "gnd"}, {"id": 2, "at": [12, 0], "layer": "top", "ref": "gnd"}], "sweep": {"from_ghz": 5.0, "to_ghz": 6.4}}, "fidelity": "signoff", "vary_fab": {"width": 0.025, "er_pct": 8, "h_pct": 10}, "max_s": 900, "goals": [{"s":"S21","from_ghz":5.67,"to_ghz":5.67,"min_db":-3}]})).unwrap();
        assert!(out.contains("goals: 1/1 pass") && out.contains("FAIL with one change at a time: S21 missed") && out.contains("% of the way: -"), "{out}");
    }

    /// A laminate of air has no er to vary.
    #[test]
    fn nothing_to_vary_is_no_pass() {
        let mut v = board("branchline");
        v["stackup"].as_array_mut().unwrap().iter_mut().filter(|l| l["er"].is_number()).for_each(|l| l["er"] = json!(1.0));
        let out = ask(&json!({"design": v, "goals": [{"s":"S11","from_ghz":2.4,"to_ghz":2.5,"max_db":-0.1}], "fidelity": "sketch", "vary_fab": {"width": 0, "h_pct": 0, "er_pct": 2}})).unwrap();
        assert!(out.contains("skipped: with these amounts nothing on this board varies") && !out.contains("holds"), "{out}");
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
        assert!(r.text.contains("trace width +-0.984 mil, each edge +-0.492 mil") && r.text.contains("RF laminates") && r.text.contains("FR-4"), "{}", r.text);
        let w = r.apply(&v, &[ALL, -ALL, ALL]).unwrap();
        assert!((w["widen"].as_f64().unwrap() - 0.5 - r.width).abs() < 1e-8);
        assert_eq!((&w["stackup"][2]["er"], &w["stackup"][2]["h"], &w["stackup"][5]["er"], &w["stackup"][0]), (&json!(3.5868), &json!(21.5), &json!(1.0), &v["stackup"][0]));
        assert_eq!(r.apply(&v, &[0; 3]).unwrap(), v);
        assert_eq!(r.apply(&v, &[0, 50, 0]).unwrap()["stackup"][2]["er"], json!(3.6966));
        assert_eq!([name(&[ALL, 0, -ALL]), name(&[0, 41, 0])], ["wider + thin", "er high, 41% of the way"]);
    }

    #[test]
    fn combinations_go_by_goal() {
        let w = |margin: f64| Worst { margin, value: 0.0, error: 0.5, firm: false, last: false, settled: true };
        // All that varies at once, each at either end; what could not be solved alone stays out.
        let six = [[-1, 0, 0], [1, 0, 0], [0, -1, 0], [0, 1, 0], [0, 0, -1], [0, 0, 1]];
        let all = mixes(&six);
        assert!(all.len() == 8 && all.iter().all(|o| o.iter().all(|k| *k != 0)) && all[0] == [-1, -1, -1] && all[7] == [1, 1, 1], "{all:?}");
        assert_eq!(mixes(&six[1..4]), [[1, -1, 0], [1, 1, 0]]);
        assert_eq!((mixes(&six[..2]), mixes(&[])), (vec![], vec![]));
        // One change alone may leave less room than any combination, where two would cancel.
        assert!(!covers(-13.0, 4.0, true) && covers(5.0, 4.0, true) && !covers(5.0, 4.0, false));
        // Two changes too alike for the usual mesh to rank: both are solved, and the one that looked
        // better may be the one that comes too close.
        let (thin, thick) = ([0, 0, -1], [0, 0, 1]);
        assert_eq!(suspects(vec![(thick, 0.4, 0.5), (thin, 0.3, 0.5), ([1, 0, 0], 2.0, 0.5)]), [thin, thick]);
        assert!(suspects(vec![(thin, 5.3, 0.5), (thick, 5.4, 0.5)]).is_empty());
        // One that looks better may be known less well, on the slope of a filter, or not at all.
        assert_eq!(suspects(vec![(thin, 0.4, 0.3), (thick, 0.6, 2.5), ([1, 0, 0], f64::NAN, 0.5)]), [thick, [1, 0, 0]]);
        let at = |off: Off, m: f64| Solved { off, key: String::new(), goals: vec![Worst { firm: true, ..w(m) }], short: None };
        let pick = |l: &[Solved]| worst(l, 0, &[thin, thick]).map(|s| (s.off, s.goals[0].word()));
        assert_eq!(pick(&[at(thin, 0.96), at(thick, -0.09)]), Some((thick, "TOO CLOSE TO CALL")));
        assert_eq!(pick(&[at(thin, 0.96), at(thick, 0.7)]), Some((thick, "holds")));
        let vague = |off: Off, m: f64| Solved { goals: vec![Worst { firm: true, error: 5.0, ..w(m) }], ..at(off, m) };
        assert_eq!(pick(&[at(thin, -0.96), vague(thick, -3.0)]), Some((thin, "MISSES")));
        assert_eq!((pick(&[at(thin, 0.96)]), pick(&[at(thin, -0.96)])), (None, Some((thin, "MISSES"))));
        // No verdict matters to a goal that needs one, not to one far from its limit or on another change.
        let open = |off: Off| [Solved { off, key: String::new(), goals: vec![w(3.0)], short: None }];
        assert_eq!(pick(&open(thin)), Some((thin, "solved on one mesh only, no verdict")));
        assert!(pick(&open([1, 0, 0])).is_none() && worst(&open(thin), 0, &[]).is_none());
        // Nor may it hide a miss, or what holds for another goal stand in for the worst.
        assert_eq!(pick(&[at(thick, -0.96), Solved { off: thin, key: String::new(), goals: vec![w(-3.0)], short: None }]), Some((thick, "MISSES")));
        assert!(worst(&[at(thin, 0.96)], 0, &[]).is_none() && worst(&[at(thin, -0.96)], 0, &[]).is_some());
        assert_eq!([w(1.0), Worst { firm: true, ..w(0.4) }, Worst { firm: true, ..w(-0.4) }, Worst { firm: true, ..w(0.6) }, Worst { firm: true, ..w(-0.6) }].map(|w| w.word()), ["solved on one mesh only, no verdict", "TOO CLOSE TO CALL", "TOO CLOSE TO CALL", "holds", "MISSES"]);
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
