//! Tunes params until the goals are met, in few simulations. Each param is nudged once. Its effect
//! is split into a shift in frequency, which carries a resonance far, and a remainder taken as
//! linear. The best point of that model is simulated, and what it got wrong corrects the model.
use crate::results::{Goal, Results, Trace, db};
use faer::c64;

/// Points per goal at which the model is kept.
const POINTS: usize = 15;
/// Percent of efficiency worth as much as a decibel.
const PCT_PER_DB: f64 = 2.0;

struct Watched {
    trace: Trace,
    /// Upper and lower limit.
    limits: (Option<f64>, Option<f64>),
    fs: Vec<f64>,
    goal: Goal,
    /// The band that these cover, GHz.
    band: (f64, f64),
    scale: f64,
}

/// What the model keeps at one point of one goal: an S-parameter, or an antenna figure as it is.
type Slope = Vec<c64>;

pub struct Search<'a> {
    pairs: &'a [[u32; 2]],
    watched: Vec<Watched>,
    /// Relative shift in frequency per unit of each param.
    shift: Vec<f64>,
    /// Per param, then per point of all goals in turn: the rest of the effect.
    slope: Vec<Slope>,
    /// Params without any effect.
    idle: Vec<bool>,
}

/// Where the search stands: params, as change relative to the start, and what was simulated there.
pub struct Point {
    pub at: Vec<f64>,
    pub r: Results,
    pub score: f64,
    /// Simulated values at all points of all goals in turn.
    seen: Vec<c64>,
}

/// Decibels to spare at one value.
fn room(limits: (Option<f64>, Option<f64>), v: f64) -> f64 {
    limits.0.map_or(f64::MAX, |m| m - v).min(limits.1.map_or(f64::MAX, |m| v - m))
}

/// A smooth minimum. The worst margin decides while a goal is missed; once all are met, one that
/// cannot improve, such as an efficiency, does not keep the others from doing so.
fn score(margins: &[f64]) -> f64 {
    let worst = margins.iter().copied().fold(f64::MAX, f64::min);
    worst - margins.iter().map(|m| (worst - m).exp()).sum::<f64>().ln()
}

impl<'a> Search<'a> {
    /// Goals hold over bands widened by what the mesh leaves open in frequency.
    pub fn new(r: &Results, goals: &[Goal], pairs: &'a [[u32; 2]]) -> Result<Self, String> {
        let open = if r.cells < 15.0 { 0.008 } else if r.cells < 23.0 { 0.004 } else { 0.001 };
        let watched = goals.iter().map(|g| {
            let trace = r.trace(&g.s, pairs)?;
            let (a, b) = r.clip(g.from_ghz, g.to_ghz)?;
            let (a, b) = ((a * (1.0 - open)).max(r.band.0), (b * (1.0 + open)).min(r.band.1));
            let n = if a == b { 0 } else { POINTS - 1 };
            let limits = g.limits(trace)?;
            // Nothing passive gets above 0 dB: next to a limit of -1 dB, half a decibel is a lot.
            let scale = match (trace, limits.1) {
                (Trace::Far(..), _) => if g.min_pct.is_some() { PCT_PER_DB } else { 1.0 },
                (_, Some(low)) => (low.abs() / 6.0).clamp(0.05, 1.0),
                _ => 1.0,
            };
            Ok(Watched { trace, limits, fs: (0..=n).map(|i| a + (b - a) * i as f64 / n.max(1) as f64).collect(), goal: g.clone(), band: (a / 1e9, b / 1e9), scale })
        }).collect::<Result<_, String>>()?;
        Ok(Self { pairs, watched, shift: vec![], slope: vec![], idle: vec![] })
    }

    /// The simulated value at a point of a goal.
    fn value(&self, r: &Results, w: &Watched, f: f64) -> c64 {
        if let Trace::Far(..) = w.trace { c64::new(r.figure(&w.goal, w.trace, f).max(-100.0), 0.0) } else { r.value(&r.matrix(f), w.trace, self.pairs) }
    }

    fn values(&self, r: &Results) -> Vec<c64> {
        self.watched.iter().flat_map(|w| w.fs.iter().map(move |f| self.value(r, w, *f))).collect()
    }

    /// The same with frequencies moved by `1 + by`. Antenna figures are smooth: they stay put.
    fn moved(&self, base: &Point, w: &Watched, k: usize, f: f64, by: f64) -> c64 {
        if by == 0.0 || matches!(w.trace, Trace::Far(..)) {
            return base.seen[k];
        }
        // The fit says little outside its band.
        let r = &base.r;
        r.value(&r.matrix((f * (1.0 + by)).clamp(r.band.0, r.band.1)), w.trace, self.pairs)
    }

    /// Margin of each goal in decibels, given the values at its points.
    fn margins(&self, at: impl Fn(&Watched, usize, f64) -> c64) -> Vec<f64> {
        let mut k = 0;
        self.watched.iter().map(|w| {
            let m = w.fs.iter().enumerate().map(|(i, f)| {
                let v = at(w, k + i, *f);
                room(w.limits, if matches!(w.trace, Trace::Far(..)) { v.re } else { db(v) })
            }).fold(f64::MAX, f64::min);
            k += w.fs.len();
            m / w.scale
        }).collect()
    }

    /// Margin of each goal at its worst point, wherever that is in the widened band, and its frequency.
    fn truth(&self, r: &Results) -> Vec<(f64, f64)> {
        self.watched.iter().map(|w| {
            let g = Goal { from_ghz: Some(w.band.0), to_ghz: Some(w.band.1), ..w.goal.clone() };
            r.margin(&g, self.pairs).map_or((f64::MIN, 0.0), |m| (m.0 / w.scale, m.2))
        }).collect()
    }

    /// How good a result is by the worst points of its goals.
    pub fn merit(&self, r: &Results) -> f64 {
        score(&self.truth(r).iter().map(|t| t.0).collect::<Vec<_>>())
    }

    /// Adds the worst point of each goal to the model where this lies unseen between its points. There
    /// the effect of the params is taken from the points next to it.
    fn watch(&mut self, r: &Results) {
        let seen = self.values(r);
        let have = self.margins(|_, k, _| seen[k]);
        let mut k = 0;
        for (g, (worst, f)) in self.truth(r).into_iter().enumerate() {
            let n = self.watched[g].fs.len();
            if have[g] - worst > 0.1 && n < 4 * POINTS {
                let fs = &mut self.watched[g].fs;
                let i = fs.partition_point(|x| *x < f);
                for s in &mut self.slope {
                    let (a, b) = (i.saturating_sub(1), i.min(n - 1));
                    let part = if fs[b] > fs[a] { (f - fs[a]) / (fs[b] - fs[a]) } else { 0.0 };
                    let v = s[k + a] * (1.0 - part) + s[k + b] * part;
                    s.insert(k + i, v);
                }
                fs.insert(i, f);
            }
            k += self.watched[g].fs.len();
        }
    }

    /// Bring a point up to date with what the model looks at.
    pub fn renew(&self, p: &mut Point) {
        p.seen = self.values(&p.r);
        p.score = score(&self.margins(|_, k, _| p.seen[k]));
    }

    pub fn point(&mut self, at: Vec<f64>, r: Results) -> Point {
        self.watch(&r);
        let seen = self.values(&r);
        let score = score(&self.margins(|_, k, _| seen[k]));
        Point { at, r, score, seen }
    }

    /// Worst margin as simulated, over the widened bands.
    pub fn worst(&self, p: &Point) -> f64 {
        self.margins(|_, k, _| p.seen[k]).into_iter().fold(f64::MAX, f64::min)
    }

    /// Learn the effect of the next param from a run with only that one changed, by `step`.
    pub fn learn(&mut self, from: &Point, moved: &Results, step: f64) {
        let base = &from.r;
        self.idle.push(moved.fit.agrees(&base.fit));
        let grid: Vec<f64> = (0..=60).map(|i| base.band.0 + (base.band.1 - base.band.0) * i as f64 / 60.0).collect();
        let to: Vec<Vec<c64>> = grid.iter().map(|f| moved.matrix(*f)).collect();
        let off = |by: f64| -> f64 {
            // Only where the shifted curve is known.
            let (mut sum, mut n) = (0.0, 0);
            for (f, t) in grid.iter().zip(&to) {
                let g = f * (1.0 + by);
                if g >= base.band.0 && g <= base.band.1 {
                    sum += base.matrix(g).iter().zip(t).map(|(a, b)| (a - b).norm_sqr()).sum::<f64>();
                    n += 1;
                }
            }
            if n < 20 { f64::MAX } else { sum / n as f64 }
        };
        let mut best = (0.0, off(0.0));
        let still = best.1;
        let mut wide = 2.0 * step.abs();
        while wide > 1e-5 {
            let mid = best.0;
            for k in -10..=10 {
                let by = mid + wide * k as f64 / 10.0;
                let e = off(by);
                if e < best.1 {
                    best = (by, e);
                }
            }
            wide *= 0.2;
        }
        // Without a clear shift the change is of another kind.
        let by = if best.1 < 0.3 * still { best.0 } else { 0.0 };
        self.shift.push(by / step);
        let now = self.values(moved);
        let slope = self.watched.iter().flat_map(|w| w.fs.iter().map(move |f| (w, *f))).enumerate().map(|(k, (w, f))| (now[k] - self.moved(from, w, k, f, by)) / step).collect();
        self.slope.push(slope);
    }

    fn model(&self, base: &Point, d: &[f64], w: &Watched, k: usize, f: f64) -> c64 {
        let by: f64 = d.iter().zip(&self.shift).map(|(d, s)| d * s).sum();
        self.moved(base, w, k, f, by) + d.iter().zip(&self.slope).map(|(d, s)| s[k] * *d).sum::<c64>()
    }

    pub fn expect(&self, base: &Point, at: &[f64]) -> f64 {
        let d: Vec<f64> = at.iter().zip(&base.at).map(|(a, b)| a - b).collect();
        score(&self.margins(|w, k, f| self.model(base, &d, w, k, f)))
    }

    /// Put right what the model said about a point that is now simulated.
    pub fn correct(&mut self, base: &Point, at: &[f64], r: &Results) {
        let d: Vec<f64> = at.iter().zip(&base.at).map(|(a, b)| a - b).collect();
        let len: f64 = d.iter().zip(&self.idle).filter(|x| !x.1).map(|x| x.0 * x.0).sum();
        if len == 0.0 {
            return;
        }
        let now = self.values(r);
        let miss: Vec<c64> = self.watched.iter().flat_map(|w| w.fs.iter().map(move |f| (w, *f))).enumerate().map(|(k, (w, f))| now[k] - self.model(base, &d, w, k, f)).collect();
        for ((s, d), _) in self.slope.iter_mut().zip(&d).zip(&self.idle).filter(|x| !x.1) {
            s.iter_mut().zip(&miss).for_each(|(s, m)| *s += m * (d / len));
        }
    }

    /// Best point of the model within `reach` of the base and inside the bounds.
    pub fn propose(&self, base: &Point, reach: f64, bounds: &[(f64, f64)]) -> (Vec<f64>, f64) {
        use rayon::prelude::*;
        let n = base.at.len();
        let lim: Vec<(f64, f64)> = base.at.iter().zip(bounds).enumerate().map(|(i, (x, b))| if self.idle(i) { (*x, *x) } else { ((x - reach).max(b.0), (x + reach).min(b.1)) }).collect();
        (0..12u64).into_par_iter().map(|start| {
            // Repeatable pseudo-random numbers in 0..1.
            let mut seed = 0x9e3779b97f4a7c15u64.wrapping_mul(start + 1);
            let mut rnd = || {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                (seed >> 11) as f64 / (1u64 << 53) as f64
            };
            let mut x = if start == 0 { base.at.clone() } else { lim.iter().map(|l| l.0 + (l.1 - l.0) * rnd()).collect() };
            let mut v = self.expect(base, &x);
            let mut step = 0.5 * reach;
            while step > 2e-4 {
                let mut won = false;
                for k in 0..4 * n {
                    // Along each param both ways, then in mixed directions.
                    let mut y = x.clone();
                    if k < 2 * n {
                        y[k / 2] += if k % 2 == 0 { step } else { -step };
                    } else {
                        y.iter_mut().for_each(|y| *y += step * (2.0 * rnd() - 1.0));
                    }
                    y.iter_mut().zip(&lim).for_each(|(y, l)| *y = y.clamp(l.0, l.1));
                    let e = self.expect(base, &y);
                    if e > v + 1e-6 {
                        (x, v, won) = (y, e, true);
                    }
                }
                if !won {
                    step *= 0.5;
                }
            }
            (x, v)
        }).reduce(|| (base.at.clone(), f64::MIN), |a, b| if b.1 > a.1 { b } else { a })
    }

    pub fn forget(&mut self) {
        (self.shift, self.slope, self.idle) = (vec![], vec![], vec![]);
    }

    /// Whether a param has no effect at all, so that there is no point in changing it.
    pub fn idle(&self, i: usize) -> bool {
        self.idle.get(i).is_some_and(|x| *x)
    }

    /// How many params the model knows.
    pub fn learned(&self) -> usize {
        self.slope.len()
    }

    /// Change of each goal's margin with param `i` 1% up, in the goal's own units, and 1% down if that is
    /// not simply the opposite: at an optimum both lose.
    pub fn sensitivity(&self, base: &Point, i: usize) -> Vec<(f64, Option<f64>)> {
        let at = |by: f64| {
            let d: Vec<f64> = (0..base.at.len()).map(|k| if k == i { by } else { 0.0 }).collect();
            self.margins(|w, k, f| self.model(base, &d, w, k, f))
        };
        let (a, m, b) = (at(-0.01), at(0.0), at(0.01));
        a.iter().zip(&b).zip(m).zip(&self.watched).map(|(((a, b), m), w)| {
            let (down, up) = ((a - m) * w.scale, (b - m) * w.scale);
            if (up + down).abs() < 0.3 * (up - down).abs() + 0.05 { (0.5 * (up - down), None) } else { (up, Some(down)) }
        }).collect()
    }
}

#[cfg(test)]
mod tests {
    use serde_json::json;

    /// Two boards detuned by 5 to 15%, which fail by 8 dB, must come back with room to spare.
    #[test]
    fn detuned_boards_are_repaired() {
        for (board, set, vary, goals, want) in [
            ("patch", json!({"L": 12.26, "inset": 4.83}), json!(["L", "inset"]), json!([{"s":"S11","from_ghz":5.76,"to_ghz":5.84,"max_db":-10},{"s":"Eff1","from_ghz":5.76,"to_ghz":5.84,"min_pct":65}]), -12.0),
            ("stub_notch", json!({"lst": 18.37}), json!({"lst": [14, 19]}), json!([{"s":"S21","from_ghz":2.4,"to_ghz":2.4835,"max_db":-15},{"s":"S21","from_ghz":0.902,"to_ghz":0.928,"min_db":-1}]), -16.5),
        ] {
            let mut d = crate::design::read(&format!("tests/boards/{board}/design.json")).unwrap();
            for (k, v) in set.as_object().unwrap() {
                d["params"][k] = v.clone();
            }
            let out = crate::tools::call("optimize", &json!({"design": d, "vary": vary, "goals": goals}), &|| false).unwrap().unwrap();
            println!("{out}\n");
            assert!(out.contains("goals: 2/2 pass") && out.contains("margin per +1%"), "{out}");
            let worst: f64 = out.lines().find(|l| l.contains("dB: PASS")).and_then(|l| l.split("worst ").nth(1)?.split(' ').next()?.parse().ok()).unwrap();
            assert!(worst < want, "{out}");
            // At the optimum of a patch it costs as much to be too short as to be too long.
            assert!(board != "patch" || out.contains(" at -1%)"), "{out}");
            let runs: usize = out.split(" after ").nth(1).and_then(|l| l.split(' ').next()?.parse().ok()).unwrap();
            assert!(runs <= 25, "{out}");
        }
        // The example of the guide, with goals that reach the ends of the sweep.
        let out = crate::tools::call("optimize", &json!({"design": "examples/lowpass.json", "vary": {"c1": [0.5, 3], "l1": [1.5, 6], "c2": [1, 5]}}), &|| false).unwrap().unwrap();
        assert!(out.contains("goals: 3/3 pass"), "{out}");
        // A line beside a resonator, whose notch lies between the points of the search: that no width
        // helps must show, and an unused param must stay as it is.
        let line = json!({"params": {"w": 1.07, "LC": 20, "no": 3}, "stackup": [{"copper":"top"},{"er":3.66,"tand":0.0037,"h":0.508},{"copper":"gnd","plane":true}],
            "copper": [{"layer":"top","net":"A","path":[[0,0],[30,0]],"width":"w"},{"layer":"top","net":"B","path":[[5,1.2],["5+LC",1.2]],"width":0.6}],
            "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[30,0],"layer":"top","ref":"gnd"}], "sweep": {"from_ghz":1,"to_ghz":6}, "goals": [{"s":"S21","min_db":-1.5}]});
        let ask = |a| crate::tools::call("optimize", &a, &|| false).unwrap().unwrap();
        let out = ask(json!({"design": line, "vary": {"LC": [17, 21]}}));
        assert!(!out.contains("already met") && out.contains("goals: 0/1 pass"), "{out}");
        let out = ask(json!({"design": line, "vary": {"no": [2, 4], "w": [1.05, 1.09]}}));
        assert!(!out.contains("no 3 ->") && out.contains("no effect at all"), "{out}");
        // Out of time, what was found so far still comes back: here the start, solved before so that a
        // slow machine has it too.
        let goals = json!([{"s":"S21","from_ghz":2.4,"to_ghz":2.4835,"min_db":-2}]);
        crate::tools::call("simulate", &json!({"design": "examples/hairpin.json", "goals": goals}), &|| false).unwrap().unwrap();
        let out = ask(json!({"design": "examples/hairpin.json", "vary": ["arm", "s12", "s23", "t"], "goals": goals, "max_s": 0.7}));
        assert!(out.contains("max_s") && out.contains("result r_") && !out.contains("out of reach"), "{out}");
        let e = crate::tools::call("optimize", &json!({"design": "tests/boards/stub_notch/design.json", "vary": ["ytip"], "goals": [{"s":"S11","max_db":-10}]}), &|| false).unwrap().unwrap_err();
        assert!(e.contains("ytip is the expression"), "{e}");
    }
}
