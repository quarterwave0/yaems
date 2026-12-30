//! 2D electrostatic boundary-element solver for a transmission-line cross-section.
//!
//! Unknowns are total (free + polarization) charge densities on straight panels, so the
//! free-space kernel applies everywhere and any dielectric shape is allowed. Ideal ground
//! planes at y = 0 and, optionally, y = b enter through images and carry no unknowns.
//! Cross-sections are mirror-symmetric about x = 0, so only x >= 0 is meshed and each mode is
//! solved with even or odd parity. Everything is normalized to eps0 = 1; lengths are in mm but cancel out of C.
use faer::{Mat, c64, linalg::solvers::Solve};
use rayon::prelude::*;
use std::f64::consts::PI;

pub type P2 = [f64; 2];

/// Real lines take 100 to 1,000 panels. The dense matrices of this many fill about 0.6 GB; without a
/// limit, a width of 1e-300 mm filled the whole machine in seconds.
pub const MOST: usize = 3000;

/// How the error of a line starts that did not fit next to others.
pub const FULL: &str = "not enough memory free now";

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Ground {
    /// No infinite plane: the return path is one of the conductors.
    None,
    Bottom,
    /// Planes at y = 0 and y = b.
    Both(f64),
}

/// Materials are given by index; `ground` marks coplanar copper held at 0 V.
#[derive(Clone, Copy, Debug)]
pub enum Kind {
    Conductor { ground: bool, outside: usize },
    /// `left` is the material to the left of a -> b.
    Interface { left: usize, right: usize },
}

#[derive(Clone, Copy, Debug)]
pub struct Segment {
    pub a: P2,
    pub b: P2,
    pub kind: Kind,
}

struct Panel {
    a: P2,
    t: P2,
    len: f64,
    mid: P2,
    kind: Kind,
}

pub struct Problem {
    pub segments: Vec<Segment>,
    pub ground: Ground,
    /// Interfaces are cut off at x = +-reach; those ends are not real corners.
    pub reach: f64,
    /// Memory for this is set aside already.
    pub aside: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Parity {
    Even,
    Odd,
}

pub struct Mesh<'a> {
    problem: &'a Problem,
    /// Conductor panels first, then interfaces.
    panels: Vec<Panel>,
    n_cond: usize,
    /// Row-major influence of each panel, and of its mirror image, on each midpoint:
    /// potential for conductor rows, left-normal field (principal value) for interface rows.
    direct: Vec<f64>,
    mirror: Vec<f64>,
    _room: Option<crate::compute::Room>,
}

/// Integrals over a panel of ln|p - r'| and its gradient.
fn log_panel(p: P2, a: P2, t: P2, len: f64) -> (f64, P2) {
    let (dx, dy) = (p[0] - a[0], p[1] - a[1]);
    let s = dx * t[0] + dy * t[1];
    let d = -dx * t[1] + dy * t[0];
    let (u1, u2) = (-s, len - s);
    let (l1, l2) = (0.5 * (u1 * u1 + d * d).max(1e-300).ln(), 0.5 * (u2 * u2 + d * d).max(1e-300).ln());
    let ang = if d.abs() < 1e-12 * len { 0.0 } else { (u2 / d).atan() - (u1 / d).atan() };
    let v = u2 * l2 - u1 * l1 - len + d * ang;
    let (gs, gd) = (l1 - l2, ang);
    (v, [gs * t[0] - gd * t[1], gs * t[1] + gd * t[0]])
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}

/// What is left of the two-plane kernel after removing the source and its nearest image in each plane.
fn plates_rest(p: P2, q: P2, b: f64) -> (f64, P2) {
    let k = PI / (2.0 * b);
    let (dx, dm, dp) = (p[0] - q[0], p[1] - q[1], p[1] + q[1]);
    let sh = (k * dx).sinh();
    let sh2 = sh * sh;
    let (sm, sp) = ((k * dm).sin(), (k * dp).sin());
    let (den, num) = (sh2 + sm * sm, sh2 + sp * sp);
    let top = 2.0 * b - dp;
    let (r0, r1, r2) = (dx * dx + dm * dm, dx * dx + dp * dp, dx * dx + top * top);
    if sh2 > 1e200 {
        // Full kernel has vanished; only the subtracted logs remain.
        let g = 0.5 * (r1.ln() + r2.ln() - r0.ln());
        let gx = dx * (1.0 / r1 + 1.0 / r2 - 1.0 / r0);
        return (-g, [-gx, -(dp / r1 - top / r2 - dm / r0)]);
    }
    let tiny = (1e-9 * b).powi(2);
    // ln(num/den)/2 - [ln r1 + ln r2 - ln r0]/2, with the r0 pair combined when close.
    let near = if r0 < tiny { (k * k).ln() } else { (den / r0).ln() };
    let v = 0.5 * (num.ln() - near - r1.ln() - r2.ln());
    let s2x = k * (2.0 * k * dx).sinh();
    let (mut gx, mut gy) = (s2x / (2.0 * num) - dx / r1 - dx / r2, k * (2.0 * k * dp).sin() / (2.0 * num) - dp / r1 + top / r2);
    if r0 >= tiny {
        gx -= s2x / (2.0 * den) - dx / r0;
        gy -= k * (2.0 * k * dm).sin() / (2.0 * den) - dm / r0;
    }
    (v, [gx, gy])
}

const GAUSS: [(f64, f64); 3] = [(0.1127016653792583, 5.0 / 18.0), (0.5, 8.0 / 18.0), (0.8872983346207417, 5.0 / 18.0)];

/// Potential and electric field at p from unit total charge density on a panel.
fn influence(p: P2, a: P2, t: P2, len: f64, ground: Ground) -> (f64, P2) {
    let (mut v, mut g) = log_panel(p, a, t, len);
    v = -v;
    g = [-g[0], -g[1]];
    let mut add = |s: f64, (iv, ig): (f64, P2)| {
        v += s * iv;
        g[0] += s * ig[0];
        g[1] += s * ig[1];
    };
    if ground != Ground::None {
        add(1.0, log_panel(p, [a[0], -a[1]], [t[0], -t[1]], len));
    }
    if let Ground::Both(b) = ground {
        add(1.0, log_panel(p, [a[0], 2.0 * b - a[1]], [t[0], -t[1]], len));
        for (s, w) in GAUSS {
            let q = [a[0] + s * len * t[0], a[1] + s * len * t[1]];
            add(w * len, plates_rest(p, q, b));
        }
    }
    let c = 1.0 / (2.0 * PI);
    (v * c, [-g[0] * c, -g[1] * c])
}

fn seg_dist(p: P2, a: P2, b: P2) -> f64 {
    let (d, e) = (sub(b, a), sub(p, a));
    let t = ((e[0] * d[0] + e[1] * d[1]) / (d[0] * d[0] + d[1] * d[1])).clamp(0.0, 1.0);
    (e[0] - t * d[0]).hypot(e[1] - t * d[1])
}

impl Problem {
    /// Split a segment until each panel is small compared with its distance to every corner and
    /// every surface it does not touch. `coarse` = 1 is the working mesh, smaller is finer.
    fn split(&self, s: &Segment, corners: &[P2], lmin: f64, coarse: f64, out: &mut Vec<Panel>) -> Result<(), String> {
        let others: Vec<_> = self
            .segments
            .iter()
            .filter(|o| {
                let touch = |p: P2| seg_dist(p, s.a, s.b) < 1e-9 || seg_dist(p, o.a, o.b) < 1e-9;
                !(touch(o.a) || touch(o.b) || seg_dist(s.a, o.a, o.b) < 1e-9 || seg_dist(s.b, o.a, o.b) < 1e-9)
            })
            .collect();
        let mut stack = vec![(s.a, s.b)];
        while let Some((a, b)) = stack.pop() {
            // The stack counts too: pieces too small for the digits of a number split for ever.
            if out.len() + stack.len() >= MOST {
                return Err("the dimensions are too far apart to solve: the smallest of w, s, gap and copper thickness is tiny next to the others. Check them, and units".into());
            }
            let d = sub(b, a);
            let len = d[0].hypot(d[1]);
            let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
            let corner = corners.iter().map(|c| seg_dist(*c, a, b)).fold(f64::INFINITY, f64::min);
            let mut near = others.iter().map(|o| seg_dist(mid, o.a, o.b)).fold(f64::INFINITY, f64::min);
            if self.ground != Ground::None && mid[1] > 0.0 {
                near = near.min(mid[1]);
            }
            if let Ground::Both(h) = self.ground {
                near = near.min(h - mid[1]);
            }
            if len > lmin && (len > 1.2 * coarse * corner || len > 1.2 * coarse * near.max(0.3 * corner).max(lmin)) {
                stack.push((mid, b));
                stack.push((a, mid));
            } else {
                out.push(Panel { a, t: [d[0] / len, d[1] / len], len, mid, kind: s.kind });
            }
        }
        Ok(())
    }

    pub fn mesh(&self, lmin: f64, coarse: f64) -> Result<Mesh<'_>, String> {
        let half: Vec<Segment> = self.segments.iter().filter_map(|s| s.right_half()).collect();
        let mut corners: Vec<P2> = vec![];
        for p in self.segments.iter().flat_map(|s| [s.a, s.b]) {
            if p[0].abs() < 0.999 * self.reach && !corners.iter().any(|c| (c[0] - p[0]).hypot(c[1] - p[1]) < 1e-9) {
                corners.push(p);
            }
        }
        let mut panels = vec![];
        for want_cond in [true, false] {
            for s in half.iter().filter(|s| matches!(s.kind, Kind::Conductor { .. }) == want_cond) {
                self.split(s, &corners, lmin, coarse, &mut panels)?;
            }
        }
        let n_cond = panels.iter().filter(|p| matches!(p.kind, Kind::Conductor { .. })).count();
        let n = panels.len();
        // Many lines are solved side by side, in several versions each. This does not wait, as the
        // work it would wait for may be on this very thread.
        let gb = 64e-9 * (n as f64).powi(2);
        let room = if n > 1000 && !self.aside { Some(crate::compute::reserve(gb, &|| true).map_err(|has| format!("{FULL}: this line takes {gb:.1} GB for each of several solves, and {:.1} GB may be used in all. Its dimensions are far apart; check them, or wait for other simulations", has.unwrap_or_else(crate::compute::memory)))?) } else { None };
        let (mut direct, mut mirror) = (vec![0.0; n * n], vec![0.0; n * n]);
        direct.par_chunks_mut(n).zip(mirror.par_chunks_mut(n)).enumerate().with_min_len(8).for_each(|(i, (d, m))| {
            let p = &panels[i];
            for (j, q) in panels.iter().enumerate() {
                for (out, q) in [(&mut d[j], (q.a, q.t)), (&mut m[j], ([-q.a[0], q.a[1]], [-q.t[0], q.t[1]]))] {
                    let (v, e) = influence(p.mid, q.0, q.1, panels[j].len, self.ground);
                    *out = if i < n_cond { v } else { -e[0] * p.t[1] + e[1] * p.t[0] };
                }
            }
        });
        Ok(Mesh { problem: self, panels, n_cond, direct, mirror, _room: room })
    }
}

impl Segment {
    fn right_half(&self) -> Option<Segment> {
        let (a, b) = (self.a, self.b);
        if a[0].max(b[0]) <= 0.0 {
            return None;
        }
        let clip = |p: P2, q: P2| if p[0] >= 0.0 { p } else { [0.0, p[1] + (q[1] - p[1]) * p[0] / (p[0] - q[0])] };
        Some(Segment { a: clip(a, b), b: clip(b, a), kind: self.kind })
    }
}

impl Mesh<'_> {
    #[cfg(test)]
    pub fn len(&self) -> usize {
        self.panels.len()
    }

    fn at(&self, i: usize, j: usize, parity: Parity) -> f64 {
        let k = i * self.panels.len() + j;
        if parity == Parity::Even { self.direct[k] + self.mirror[k] } else { self.direct[k] - self.mirror[k] }
    }

    fn is_signal(&self, i: usize) -> bool {
        matches!(self.panels[i].kind, Kind::Conductor { ground: false, .. })
    }

    /// Without a plane, an even mode has a free potential offset fixed by total charge = 0.
    fn floating(&self, parity: Parity) -> bool {
        self.problem.ground == Ground::None && parity == Parity::Even
    }

    /// Free charge on the right half of the signal conductor(s) at 1 V, relative to eps0.
    pub fn capacitance(&self, eps: &[c64], parity: Parity) -> c64 {
        let (n, nc) = (self.panels.len(), self.n_cond);
        let size = n + self.floating(parity) as usize;
        let one = c64::new(1.0, 0.0);
        let mut a = Mat::from_fn(size, size, |i, j| match (i < n, j < n) {
            (true, true) => self.at(i, j, parity).into(),
            (true, false) if i < nc => one,
            (false, true) => self.panels[j].len.into(),
            _ => c64::ZERO,
        });
        for i in nc..n {
            let Kind::Interface { left, right } = self.panels[i].kind else { unreachable!() };
            a[(i, i)] += (eps[left] + eps[right]) / (eps[left] - eps[right]) * 0.5;
        }
        let rhs = Mat::from_fn(size, 1, |i, _| if i < nc && self.is_signal(i) { one } else { c64::ZERO });
        let x = a.partial_piv_lu().solve(&rhs);
        (0..nc)
            .filter(|i| self.is_signal(*i))
            .map(|i| {
                let Kind::Conductor { outside, .. } = self.panels[i].kind else { unreachable!() };
                x[(i, 0)] * eps[outside] * self.panels[i].len
            })
            .sum()
    }

    /// The same with all dielectrics removed. Its charge density is also the current pattern.
    pub fn air(&self, parity: Parity) -> Air<'_> {
        let nc = self.n_cond;
        let size = nc + self.floating(parity) as usize;
        let a = Mat::from_fn(size, size, |i, j| match (i < nc, j < nc) {
            (true, true) => self.at(i, j, parity),
            (true, false) => 1.0,
            (false, true) => self.panels[j].len,
            _ => 0.0,
        });
        let rhs = Mat::from_fn(size, 1, |i, _| (i < nc && self.is_signal(i)) as u8 as f64);
        let x = a.partial_piv_lu().solve(&rhs);
        let q: Vec<f64> = (0..nc).map(|i| x[(i, 0)]).collect();
        let c = (0..nc).filter(|i| self.is_signal(*i)).map(|i| q[i] * self.panels[i].len).sum();
        Air { mesh: self, parity, q, c }
    }
}

pub struct Air<'a> {
    mesh: &'a Mesh<'a>,
    parity: Parity,
    q: Vec<f64>,
    pub c: f64,
}

impl Air<'_> {
    /// Integral of rs * J^2 over the right half of all conductors and planes, for unit current
    /// in the right half of the signal conductor(s). Units rs / length.
    pub fn loss(&self, rs: f64, rs_plane: [f64; 2]) -> f64 {
        let m = self.mesh;
        let ground = m.problem.ground;
        let cond = &m.panels[..m.n_cond];
        let mut total: f64 = cond.iter().zip(&self.q).map(|(p, q)| rs * q * q * p.len).sum();
        let ys: &[f64] = match ground {
            Ground::None => &[],
            Ground::Bottom => &[0.0],
            Ground::Both(b) => &[0.0, b],
        };
        let hi = cond.iter().map(|p| p.mid[0]).fold(0.0, f64::max);
        let h = cond.iter().map(|p| if let Ground::Both(b) = ground { p.mid[1].min(b - p.mid[1]) } else { p.mid[1] }).fold(f64::INFINITY, f64::min);
        // Even steps under the conductors, geometric growth outside.
        let n = (hi / (h / 3.0)).ceil().clamp(1.0, 200.0);
        let mut xs: Vec<(f64, f64)> = (0..n as usize).map(|i| ((i as f64 + 0.5) * hi / n, hi / n)).collect();
        let (mut off, mut w) = (0.0, (h / 3.0).max(hi / n));
        while off < 60.0 * h {
            xs.push((hi + off + w / 2.0, w));
            off += w;
            w *= 1.25;
        }
        let s = if self.parity == Parity::Even { 1.0 } else { -1.0 };
        for (y, rs) in ys.iter().zip(rs_plane) {
            total += xs
                .par_iter()
                .map(|(x, w)| {
                    let e = |p: &Panel, x: f64| influence([x, *y], p.a, p.t, p.len, ground).1[1];
                    let j: f64 = cond.iter().zip(&self.q).map(|(p, q)| q * (e(p, *x) + s * e(p, -x))).sum();
                    rs * j * j * w
                })
                .sum::<f64>();
        }
        total / (self.c * self.c)
    }
}
