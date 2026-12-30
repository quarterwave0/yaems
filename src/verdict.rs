//! What a result may say about a goal: the worst value in its band, how far the mesh may be off
//! there, and whether that leaves a pass or a miss.
use crate::results::{self, Goal, Results, Trace};
use crate::store;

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

/// The worst value of a goal in one version, and how far the mesh may be off there.
#[derive(Clone, Copy, Debug)]
pub struct Worst {
    /// To spare; negative is a miss.
    pub margin: f64,
    pub value: f64,
    pub error: f64,
    /// Solved on two meshes at signoff.
    pub firm: bool,
    /// At signoff, be it on one mesh.
    pub last: bool,
    /// The two meshes agree on what the goal is about, within its band.
    pub settled: bool,
}

/// What a goal line says, the best first.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Verdict {
    Pass,
    /// Signoff cannot tell.
    Close,
    Fail,
}

impl Verdict {
    pub fn word(self) -> &'static str {
        match self {
            Self::Pass => "PASS",
            Self::Close => "TOO CLOSE TO CALL,",
            Self::Fail => "FAIL",
        }
    }
}

impl Worst {
    /// A shift in frequency and an error in size, as found by comparing meshes on ten boards; at
    /// signoff also what the last finer mesh changed, by the rule that signoff uses for S.
    pub fn new(r: &Results, g: &Goal, pairs: &[[u32; 2]]) -> Result<Self, String> {
        // Of two limits the one that is missed, or may be: each has an error of its own.
        if let [Some(low), Some(high)] = g.sides() {
            let l = [Self::new(r, &low, pairs)?, Self::new(r, &high, pairs)?];
            return Ok(l.into_iter().min_by(|x, y| y.misses().cmp(&x.misses()).then((x.margin - x.error).total_cmp(&(y.margin - y.error)))).unwrap());
        }
        let (a, b) = r.clip(g.from_ghz, g.to_ghz)?;
        let far = matches!(r.trace(&g.s, pairs)?, Trace::Far(..));
        let at = |r: &Results, by: f64| {
            // Patterns are known within the band only.
            let f = |f: f64| f * (1.0 + by);
            if far { r.margin_in(g, pairs, f(a).clamp(r.band.0, r.band.1), f(b).clamp(r.band.0, r.band.1)) } else { r.margin_in(g, pairs, f(a), f(b)) }
        };
        let (margin, value, _) = at(r, 0.0)?;
        let [shift, flat, share] = match r.fidelity.as_str() {
            "sketch" => SKETCH,
            "design" => DESIGN,
            _ => SIGNOFF,
        };
        let last = !matches!(r.fidelity.as_str(), "sketch" | "design");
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
        } else if let Some(c) = r.check.as_ref().filter(|_| !far) {
            // Dropped from the store: what it said about S as a whole has to do.
            error = error.max(20.0 * (1.0 + c.error() / size).log10());
        }
        // What signoff calls converged, all of S over the whole sweep, is so for every goal on S.
        let settled = !far && r.check.as_ref().is_some_and(results::Check::settled) || before.as_ref().is_some_and(|old| agree(old, r, g, pairs, (a, b)));
        Ok(Self { margin, value, error, firm: before.is_some(), last, settled })
    }

    /// Whether the mesh may turn a pass into a miss, or the other way.
    pub fn near(&self) -> bool {
        self.margin.abs() <= self.error
    }

    /// For the board as drawn. The meshes below signoff are for finding the way, so there a goal is met
    /// or not, whatever they leave open.
    pub fn verdict(&self) -> Verdict {
        if self.last && self.near() {
            Verdict::Close
        } else if self.margin >= 0.0 {
            Verdict::Pass
        } else {
            Verdict::Fail
        }
    }

    pub fn word(&self) -> &'static str {
        if !self.firm {
            "solved on one mesh only, no verdict"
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

    /// Signoff gave a verdict, whichever.
    pub fn known(&self) -> bool {
        self.firm && self.settled
    }

    pub fn misses(&self) -> bool {
        self.word() == "MISSES"
    }

    pub fn holds(&self) -> bool {
        self.word() == "holds"
    }

    pub fn text(&self) -> String {
        // A range would claim more than is known.
        if self.firm && !self.settled { format!("about {:.1}", self.value) } else { format!("{:.2} +-{:.2}", self.value, self.error.max(0.01)) }
    }
}

/// Whether the last two meshes agree on the size of what a goal limits, all over its band. That is what
/// signoff asks of S as a whole, phase included, over the whole sweep: within 0.01, apart from a shift
/// of up to 0.1% in frequency. Efficiency may move by 2%, gain by 0.2 dB.
pub fn agree(old: &Results, new: &Results, g: &Goal, pairs: &[[u32; 2]], band: (f64, f64)) -> bool {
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
