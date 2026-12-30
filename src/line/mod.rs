//! Transmission lines: quasi-static analysis and synthesis of a cross-section.
mod bem;
pub use bem::FULL;

use crate::materials::{C0, Dielectric, EPS0, MU0, skin_depth, surface_resistance};
use crate::stack::{Layer, Stack};
use bem::{Ground, Kind, Parity, Problem, Segment};
use faer::c64;
use std::f64::consts::PI;

const DB: f64 = 8.685889638065037;

/// Trace geometry in mm. `s` makes it an edge-coupled pair, `gap` adds coplanar ground.
#[derive(Clone, Debug, Default)]
pub struct Geometry {
    pub layer: String,
    pub w: f64,
    pub s: Option<f64>,
    pub gap: Option<f64>,
    /// Reference plane layers; default is the nearest plane on each side.
    pub refs: Option<Vec<String>>,
    /// The caller has set memory aside already, as a simulation does before it looks at its ports.
    pub aside: bool,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct Mode {
    pub z: f64,
    pub eeff: f64,
    /// Conductor and dielectric loss, dB per mm.
    pub loss_c: f64,
    pub loss_d: f64,
    pub gamma: c64,
    pub zc: c64,
}

#[derive(Clone, Debug)]
pub enum Modes {
    Single(Mode),
    Pair { odd: Mode, even: Mode },
}

#[derive(Clone, Debug)]
pub struct Line {
    pub modes: Modes,
    /// Relative impedance change on mesh refinement.
    pub err: f64,
    pub refs: String,
    pub notes: Vec<String>,
}

impl Line {
    #[cfg(test)]
    /// The impedance a designer would specify: Z0, or Zdiff for a pair.
    pub fn target_z(&self) -> f64 {
        self.modes.target_z()
    }
}

impl Modes {
    fn target_z(&self) -> f64 {
        match self {
            Modes::Single(m) => m.z,
            Modes::Pair { odd, .. } => 2.0 * odd.z,
        }
    }
}

struct Section {
    problem: Problem,
    mats: Vec<Dielectric>,
    lmin: f64,
    pair: bool,
    w: f64,
    t: f64,
    sigma: f64,
    rough: f64,
    plane_loss: [(f64, f64); 2],
    refs: String,
    notes: Vec<String>,
    /// Substrate er and height for the open-microstrip dispersion formula.
    open: Option<(f64, f64)>,
}

fn lower(a: Option<Dielectric>, b: Option<Dielectric>) -> Dielectric {
    match (a, b) {
        (Some(a), Some(b)) => if a.er <= b.er { a } else { b },
        (Some(a), None) | (None, Some(a)) => a,
        _ => Dielectric::AIR,
    }
}

fn diel(l: Option<&Layer>) -> Option<Dielectric> {
    match l {
        Some(Layer::Diel { mat, .. }) => Some(*mat),
        _ => None,
    }
}

impl Section {
    fn build(stack: &Stack, g: &Geometry) -> Result<Self, String> {
        for (v, n) in [(Some(g.w), "w"), (g.s, "s"), (g.gap, "gap")] {
            if v.is_some_and(|v| !(v.is_finite() && v > 0.0)) {
                return Err(format!("{n} must be a positive length"));
            }
            if v.is_some_and(|v| v > crate::design::FAR) {
                return Err(format!("{n} is over 10 m; check it, and units"));
            }
        }
        let sig = stack.find(&g.layer)?;
        let n = stack.0.len();
        let mut notes = vec![];
        let is_cu = |i: &usize| matches!(stack.0[*i], Layer::Copper { .. });
        let (mut above, mut below);
        match &g.refs {
            Some(names) => {
                let idx = names.iter().map(|r| stack.find(r)).collect::<Result<Vec<_>, _>>()?;
                if idx.contains(&sig) {
                    return Err(format!("ref cannot be the trace's own layer \"{}\"", g.layer));
                }
                above = idx.iter().copied().filter(|i| *i < sig).max();
                below = idx.iter().copied().filter(|i| *i > sig).min();
            }
            None => {
                above = (0..sig).rev().find(|i| stack.is_plane(*i));
                below = (sig + 1..n).find(|i| stack.is_plane(*i));
                if above.is_none() && below.is_none() {
                    above = (0..sig).rev().find(is_cu);
                    below = (sig + 1..n).find(is_cu);
                    if above.is_some() || below.is_some() {
                        notes.push("no layer is marked plane; assumed the neighbouring copper is solid ground".into());
                    }
                }
            }
        }
        // Work upwards from the reference plane; flip the board if the only plane is above.
        let mut order: Vec<&Layer> = stack.0.iter().rev().collect();
        let flip = |i: usize| n - 1 - i;
        let mut sig = flip(sig);
        (above, below) = (above.map(flip), below.map(flip));
        if below.is_none() && above.is_some() {
            order.reverse();
            sig = flip(sig);
            (below, above) = (above.map(flip), None);
        }
        let name = |i: usize| if let Layer::Copper { name, .. } = order[i] { name.clone() } else { String::new() };
        let Layer::Copper { t, rough_um, sigma, .. } = *order[sig] else { unreachable!() };

        // Horizontal bands (thickness, material) between the planes, or the whole board.
        let (start, end) = (below.map_or(0, |i| i + 1), above.unwrap_or(n));
        let mut mats = vec![Dielectric::AIR];
        let mut mat_id = |m: Dielectric| mats.iter().position(|x| *x == m).unwrap_or_else(|| { mats.push(m); mats.len() - 1 });
        let mut bands: Vec<(f64, f64, usize)> = vec![];
        let (mut y, mut ys, mut mask) = (0.0, 0.0, None);
        for i in start..end {
            let nb = |i: usize| (diel(i.checked_sub(1).and_then(|j| order.get(j).copied())), diel(order.get(i + 1).copied()));
            match order[i] {
                Layer::Diel { mat, h, mask: true } if i + 1 == end && above.is_none() && i == sig + 1 => mask = Some((*h, mat_id(*mat))),
                Layer::Diel { mat, h, .. } => {
                    bands.push((y, y + h, mat_id(*mat)));
                    y += h;
                }
                Layer::Copper { t, .. } if i == sig => {
                    ys = y;
                    let outer = i + 1 == n || matches!(order[i + 1], Layer::Diel { mask: true, .. });
                    let bottom = i == 0;
                    let m = if outer || bottom { Dielectric::AIR } else { let (a, b) = nb(i); lower(a, b) };
                    bands.push((y, y + t, mat_id(m)));
                    y += t;
                }
                Layer::Copper { t, name, .. } => {
                    let (a, b) = nb(i);
                    if i > 0 && i + 1 < n {
                        bands.push((y, y + t, mat_id(lower(a, b))));
                        y += t;
                    }
                    notes.push(format!("copper on {name} ignored"));
                }
            }
        }
        let ground = match (below, above) {
            (Some(_), Some(_)) => Ground::Both(y),
            (Some(_), None) => Ground::Bottom,
            _ => Ground::None,
        };
        if ground == Ground::None && g.gap.is_none() {
            return Err("no return path: mark a copper layer as \"plane\": true, name one in ref, or give a coplanar ground gap".into());
        }

        // Conductors.
        let height = if ground == Ground::None { y } else { ys.max(1e-6) };
        let mut cond: Vec<(f64, f64, bool)> = match g.s {
            Some(s) => vec![(-s / 2.0 - g.w, -s / 2.0, false), (s / 2.0, s / 2.0 + g.w, false)],
            None => vec![(-g.w / 2.0, g.w / 2.0, false)],
        };
        let edge = cond.last().unwrap().1;
        if let Some(gap) = g.gap {
            let wide = 8.0 * (edge + gap).max(if ground == Ground::None { 0.0 } else { height });
            cond.insert(0, (-edge - gap - wide, -edge - gap, true));
            cond.push((edge + gap, edge + gap + wide, true));
        }
        let far = cond.last().unwrap().1;
        let reach = if let Ground::Both(b) = ground { far + 6.0 * b } else { far + 40.0 * (height + g.w + y) };
        let mut segments = vec![];
        let below_mat = bands.iter().find(|b| (b.1 - ys).abs() < 1e-12).map_or(0, |b| b.2);
        let side_mat = mask.map_or_else(|| bands.iter().find(|b| (b.0 - ys).abs() < 1e-12).unwrap().2, |m| m.1);
        let top_mat = mask.map_or_else(|| bands.iter().find(|b| (b.0 - ys - t).abs() < 1e-12).map_or(0, |b| b.2), |m| m.1);
        for &(x0, x1, ground) in &cond {
            let c = |outside| Kind::Conductor { ground, outside };
            segments.push(Segment { a: [x0, ys], b: [x1, ys], kind: c(below_mat) });
            segments.push(Segment { a: [x0, ys + t], b: [x1, ys + t], kind: c(top_mat) });
            segments.push(Segment { a: [x0, ys], b: [x0, ys + t], kind: c(side_mat) });
            segments.push(Segment { a: [x1, ys], b: [x1, ys + t], kind: c(side_mat) });
        }
        // Dielectric interfaces, broken where copper sits on them.
        let mut faces: Vec<(f64, usize, usize)> = vec![];
        if ground == Ground::None && !bands.is_empty() {
            faces.push((bands[0].0, bands[0].2, 0));
        }
        for i in 0..bands.len() {
            let next = bands.get(i + 1).map(|b| b.2);
            match next {
                Some(m) => faces.push((bands[i].1, m, bands[i].2)),
                None if !matches!(ground, Ground::Both(_)) => faces.push((bands[i].1, 0, bands[i].2)),
                None => {}
            }
        }
        for (fy, mut left, right) in faces {
            let touching = (fy - ys).abs() < 1e-12 || (fy - ys - t).abs() < 1e-12;
            if mask.is_some() && (fy - ys).abs() < 1e-12 {
                left = side_mat;
            }
            if left == right {
                continue;
            }
            let mut x = -reach;
            for &(x0, x1, _) in cond.iter().filter(|_| touching) {
                segments.push(Segment { a: [x, fy], b: [x0, fy], kind: Kind::Interface { left, right } });
                x = x1;
            }
            segments.push(Segment { a: [x, fy], b: [reach, fy], kind: Kind::Interface { left, right } });
        }
        if let Some((hm, m)) = mask.filter(|m| m.1 != 0) {
            // Conformal coating: hm over the laminate, stepping up over each conductor.
            let mut humps: Vec<(f64, f64)> = vec![];
            for &(x0, x1, _) in &cond {
                match humps.last_mut() {
                    Some(last) if x0 - hm <= last.1 + 0.05 * hm => last.1 = x1 + hm,
                    _ => humps.push((x0 - hm, x1 + hm)),
                }
            }
            let (lo, hi) = (ys + hm, ys + t + hm);
            let mut pts = vec![[-reach, lo]];
            for (x0, x1) in humps {
                pts.extend([[x0, lo], [x0, hi], [x1, hi], [x1, lo]]);
            }
            pts.push([reach, lo]);
            for p in pts.windows(2) {
                segments.push(Segment { a: p[0], b: p[1], kind: Kind::Interface { left: 0, right: m } });
            }
        }
        let small = [Some(g.w), Some(t), g.s, g.gap].into_iter().flatten().fold(f64::INFINITY, f64::min);
        let loss_of = |i: Option<usize>| match i.map(|i| order[i]) {
            Some(Layer::Copper { rough_um, sigma, .. }) => (*sigma, *rough_um * 1e-6),
            _ => (1.0, 0.0),
        };
        let open = (ground == Ground::Bottom).then(|| {
            let sub: Vec<_> = bands.iter().filter(|b| b.1 <= ys + 1e-12).collect();
            let series: f64 = sub.iter().map(|b| (b.1 - b.0) / mats[b.2].er).sum();
            (ys / series, ys)
        });
        let refs = match (below, above) {
            (Some(b), Some(a)) => format!("{} and {}", name(b), name(a)),
            (Some(b), None) => name(b),
            _ => "coplanar ground only".into(),
        };
        Ok(Self {
            problem: Problem { segments, ground, reach, aside: g.aside },
            mats,
            lmin: small / 40.0,
            pair: g.s.is_some(),
            w: g.w,
            t,
            sigma,
            rough: rough_um * 1e-6,
            plane_loss: [loss_of(below), loss_of(above)],
            refs,
            notes,
            open: open.filter(|_| g.gap.is_none()),
        })
    }

    fn solve(&self, f_hz: f64, coarse: f64) -> Result<Modes, String> {
        let mesh = self.problem.mesh(self.lmin * coarse, coarse)?;
        let eps: Vec<c64> = self.mats.iter().map(|m| m.eps(f_hz)).collect();
        let rs = surface_resistance(f_hz, self.sigma, self.rough);
        let rp = self.plane_loss.map(|(s, r)| surface_resistance(f_hz, s, r));
        let w = 2.0 * PI * f_hz;
        // A centred trace has half its charge and current in the meshed half.
        let halves = if self.pair { 1.0 } else { 2.0 };
        let mode = |parity| {
            let air = mesh.air(parity);
            let cap = mesh.capacitance(&eps, parity) * halves;
            let cap0 = air.c * halves;
            let r_ac = air.loss(rs, rp) / halves * 1e3;
            let r_dc = 1e6 / (self.sigma * self.w * self.t);
            let r = r_ac.hypot(r_dc);
            let l = MU0 / cap0;
            // Field inside the copper adds inductance: as much reactance as resistance while the skin
            // is thin, less once it fills the thickness.
            let x = c64::new(1.0, 1.0) * (self.t * 1e-3 / skin_depth(f_hz, self.sigma)).min(20.0);
            let inner = (c64::new(1.0, 1.0) / x.tanh()).im;
            let more = 1.0 + (r_ac * inner).min(w * l) / (w * l);
            let l = l * more;
            let zs = c64::new(r, w * l);
            let y = c64::new(-w * cap.im * EPS0, w * cap.re * EPS0);
            let z = (l / (cap.re * EPS0)).sqrt();
            Mode {
                z,
                eeff: cap.re / cap0 * more,
                loss_c: r / (2.0 * z) * DB * 1e-3,
                loss_d: y.re * z / 2.0 * DB * 1e-3,
                gamma: (zs * y).sqrt(),
                zc: (zs / y).sqrt(),
            }
        };
        if !self.pair {
            let mut m = mode(Parity::Even);
            if let Some((er, h)) = self.open {
                let e = dispersion(er, m.eeff, self.w / h, f_hz * 1e-9 * h);
                m.gamma.im *= (e / m.eeff).sqrt();
                m.eeff = e;
            }
            Ok(Modes::Single(m))
        } else {
            let (odd, even) = rayon::join(|| mode(Parity::Odd), || mode(Parity::Even));
            Ok(Modes::Pair { odd, even })
        }
    }
}

/// Kirschning-Jansen dispersion of an open microstrip's effective permittivity; `fh` in GHz mm.
fn dispersion(er: f64, e0: f64, u: f64, fh: f64) -> f64 {
    if er <= e0 {
        return e0;
    }
    let p1 = 0.27488 + (0.6315 + 0.525 / (1.0 + 0.0157 * fh).powi(20)) * u - 0.065683 * (-8.7513 * u).exp();
    let p2 = 0.33622 * (1.0 - (-0.03442 * er).exp());
    let p3 = 0.0363 * (-4.6 * u).exp() * (1.0 - (-(fh / 38.7).powf(4.97)).exp());
    let p4 = 1.0 + 2.751 * (1.0 - (-(er / 15.916).powi(8)).exp());
    let p = p1 * p2 * ((0.1844 + p3 * p4) * fh).powf(1.5763);
    er - (er - e0) / (1.0 + p)
}

pub fn analyze(stack: &Stack, g: &Geometry, f_hz: f64) -> Result<Line, String> {
    let s = Section::build(stack, g)?;
    let (rough, fine) = rayon::join(|| s.solve(f_hz, 1.0), || s.solve(f_hz, 0.5));
    let (rough, fine) = (rough?, fine?);
    let mut notes = s.notes.clone();
    if let (Some((er, h)), Modes::Pair { even, .. }) = (s.open, &fine) {
        let shift = (dispersion(er, even.eeff, g.w / h, f_hz * 1e-9 * h) / even.eeff).sqrt() - 1.0;
        if shift > 0.01 {
            notes.push(format!("quasi-static: dispersion at this frequency is about {:.0}% of delay and not included", shift * 100.0));
        }
    }
    let span = match s.problem.ground {
        Ground::Both(b) => b,
        _ => s.open.map_or(0.0, |o| o.1),
    };
    let er = s.mats.iter().map(|m| m.er).fold(1.0, f64::max);
    if span * 1e-3 > 0.1 * C0 / (f_hz * er.sqrt()) {
        notes.push("height exceeds a tenth of a wavelength: radiation and higher-order modes are not modelled".into());
    }
    let err = (rough.target_z() / fine.target_z() - 1.0).abs();
    Ok(Line { modes: fine, err, refs: s.refs, notes })
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Var {
    W,
    S,
    Gap,
}

impl Var {
    pub fn name(self) -> &'static str {
        match self {
            Var::W => "w",
            Var::S => "s",
            Var::Gap => "gap",
        }
    }
    fn set(self, g: &mut Geometry, v: f64) {
        match self {
            Var::W => g.w = v,
            Var::S => g.s = Some(v),
            Var::Gap => g.gap = Some(v),
        }
    }
    fn get(self, g: &Geometry) -> Option<f64> {
        match self {
            Var::W => Some(g.w),
            Var::S => g.s,
            Var::Gap => g.gap,
        }
    }
}

/// d(target impedance)/d(var) in ohms per mm.
pub fn slope(stack: &Stack, g: &Geometry, f_hz: f64, var: Var) -> Result<f64, String> {
    let v = var.get(g).ok_or("no such dimension")?;
    let z = |x: f64| -> Result<f64, String> {
        let mut g = g.clone();
        var.set(&mut g, x);
        Ok(Section::build(stack, &g)?.solve(f_hz, 1.0)?.target_z())
    };
    Ok((z(v * 1.03)? - z(v * 0.97)?) / (0.06 * v))
}

/// Find the dimension that gives `target` ohms (Z0, or Zdiff for a pair).
pub fn synthesize(stack: &Stack, g: &Geometry, f_hz: f64, var: Var, target: f64, range: (f64, f64), unit: crate::design::Unit) -> Result<Geometry, String> {
    let mut g = g.clone();
    let mut z = |x: f64, coarse: f64| -> Result<f64, String> {
        var.set(&mut g, x);
        Ok(Section::build(stack, &g)?.solve(f_hz, coarse)?.target_z())
    };
    let (mut lo, mut hi) = (range.0.ln(), range.1.ln());
    let (mut flo, mut fhi) = (z(range.0, 1.0)? - target, z(range.1, 1.0)? - target);
    if flo * fhi > 0.0 {
        return Err(format!(
            "{target} ohm is out of reach: {} from {} to {} gives {:.1} to {:.1} ohm. Change the other dimensions, the stackup height or er",
            var.name(), unit.bare(range.0), unit.len(range.1), flo + target, fhi + target
        ));
    }
    // Illinois false position in log space, then one correction on the fine mesh.
    let mut x = lo;
    for _ in 0..40 {
        x = (lo * fhi - hi * flo) / (fhi - flo);
        let f = z(x.exp(), 1.0)? - target;
        if f.abs() < 2e-4 * target || (hi - lo).abs() < 1e-7 {
            break;
        }
        if f * fhi < 0.0 {
            (lo, flo) = (hi, fhi);
        } else {
            flo *= 0.5;
        }
        (hi, fhi) = (x, f);
    }
    let d = 0.02;
    let dz = (z((x + d).exp(), 1.0)? - z((x - d).exp(), 1.0)?) / (2.0 * d);
    let x2 = x - (z(x.exp(), 0.5)? - target) / dz;
    let v = if (x2 - x).abs() < 0.2 { x2 } else { x }.exp();
    var.set(&mut g, v);
    Ok(g)
}

/// Worst near- and far-end coupling in dB up to `f_hz` between the two lines of a pair of
/// length `len_mm`, all ends matched.
pub fn crosstalk(stack: &Stack, g: &Geometry, f_hz: f64, len_mm: f64) -> Result<(f64, f64), String> {
    let Modes::Pair { odd, even } = Section::build(stack, g)?.solve(f_hz, 1.0)? else { return Err("crosstalk needs a pair (give s)".into()) };
    let z0 = (odd.z * even.z).sqrt();
    let s = |m: &Mode, k: f64| {
        let gl = c64::new(m.gamma.re * k.sqrt(), m.gamma.im * k) * len_mm * 1e-3;
        let r = (m.zc - z0) / (m.zc + z0);
        let e = (-gl).exp();
        let den = c64::new(1.0, 0.0) - r * r * e * e;
        (r * (c64::new(1.0, 0.0) - e * e) / den, (c64::new(1.0, 0.0) - r * r) * e / den)
    };
    let steps = (len_mm * 1e-3 * f_hz * even.eeff.sqrt() / C0 * 16.0).ceil().clamp(32.0, 4000.0) as usize;
    let (mut near, mut far) = (0f64, 0f64);
    for i in 1..=steps {
        let k = i as f64 / steps as f64;
        let ((r1, t1), (r2, t2)) = (s(&even, k), s(&odd, k));
        near = near.max(((r1 - r2) * 0.5).norm());
        far = far.max(((t1 - t2) * 0.5).norm());
    }
    Ok((20.0 * near.max(1e-10).log10(), 20.0 * far.max(1e-10).log10()))
}

#[cfg(test)]
mod tests;
