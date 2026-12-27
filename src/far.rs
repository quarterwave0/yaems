//! Where the power goes: radiated fields and guided (surface) waves of the solved currents.
//!
//! By reciprocity the field sent in a direction is the reaction of the currents with a plane wave
//! arriving from there, reflections in the board included; the power leaving in a guided mode
//! follows the same way from the mode's own field. Along z each such field obeys, with e^{+jk.r},
//!
//!   TM: V = E_rho, V' = (g^2/eps) U, U' = eps V, E_z = -j kr U / eps        g^2 = kr^2 - eps k0^2
//!   TE: V = E_phi, V' = U,           U' = g^2 V
//!
//! with V and U continuous. Phasors are RMS, so an incident wave of 1 carries 1 W.
use crate::green::{Bound, Media};
use crate::materials::{C0, EPS0, MU0};
use crate::mesh::P3;
use faer::c64;
use rayon::prelude::*;
use std::f64::consts::PI;

const ONE: c64 = c64::new(1.0, 0.0);
const J: c64 = c64::new(0.0, 1.0);

/// Currents of one region sampled at points: A mm, for each port driven with a unit wave.
pub struct Sources {
    pub at: Vec<P3>,
    /// Vertical current (in the first component) rather than horizontal (x, y).
    pub vertical: Vec<bool>,
    pub j: Vec<[c64; 2]>,
    pub ports: usize,
}

/// Directions shared by all samples of a sweep. Rows run from straight up to straight down.
#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct Sphere {
    /// Rows per quarter turn, columns per full turn.
    pub quarter: usize,
    pub around: usize,
}

/// What one sweep uses at every frequency, so that fields can be interpolated between them.
#[derive(Clone, Copy, Debug)]
pub struct Plan {
    pub sphere: Sphere,
    /// Phase origin.
    pub centre: [f64; 2],
    nodes: usize,
    ring: usize,
}

/// Guided modes kept per polarization.
const MODES: usize = 3;

impl Plan {
    /// Fine enough for currents within `radius` (mm) of the centre, given the largest wave numbers
    /// in air and in the board.
    pub fn new(k0: f64, kmax: f64, centre: [f64; 2], radius: f64) -> Self {
        let ka = k0 * radius;
        let sphere = Sphere { quarter: 18 * (ka / 25.0).ceil().max(1.0) as usize, around: 36 * ((ka + 5.0) / 17.0).ceil() as usize };
        Self { sphere, centre, nodes: 14 + ka as usize, ring: 24 + 2 * (kmax * radius).ceil() as usize }
    }
}

impl Sphere {
    pub fn rows(&self) -> usize {
        2 * self.quarter + 1
    }
    pub fn len(&self) -> usize {
        self.rows() * self.around
    }
    pub fn theta(&self, row: usize) -> f64 {
        0.5 * PI * row as f64 / self.quarter as f64
    }
    pub fn phi(&self, col: usize) -> f64 {
        2.0 * PI * col as f64 / self.around as f64
    }
}

/// Fields of one port at one frequency.
#[derive(Clone, Default)]
pub struct Fields {
    /// (theta, phi) components by row and column of the sphere; |e|^2 is W/sr.
    pub sphere: Vec<[c64; 2]>,
    /// Weighted so that the sum of squares is the radiated power, W.
    pub radiated: Vec<c64>,
    /// The same for power leaving along the board.
    pub guided: Vec<c64>,
    /// Voltages and currents at the ports as meshed. Calibration takes the port structure out of the
    /// S-parameters, but it radiates along with the rest, so power is counted here.
    pub volts: Vec<c64>,
    pub amps: Vec<c64>,
}

/// Nodes and weights of n-point Gauss-Legendre on [0, 1].
fn gauss(n: usize) -> Vec<(f64, f64)> {
    (0..n)
        .map(|i| {
            let mut x = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            let mut d = 1.0;
            for _ in 0..20 {
                let (mut p, mut q) = (1.0, 0.0);
                for k in 0..n {
                    (p, q) = (((2 * k + 1) as f64 * x * p - k as f64 * q) / (k + 1) as f64, p);
                }
                d = n as f64 * (x * p - q) / (x * x - 1.0);
                x -= p / d;
            }
            (0.5 * (1.0 + x), 1.0 / ((1.0 - x * x) * d * d))
        })
        .collect()
}

/// (V, U) `d` above a height where they are known, within one layer.
fn step(s: [c64; 2], g2: c64, eps: c64, tm: bool, d: f64) -> [c64; 2] {
    let g = g2.sqrt();
    let x = g * d;
    let (e, f) = (x.exp(), (-x).exp());
    let c = (e + f) * 0.5;
    let q = if x.norm() < 1e-4 { (ONE + x * x / 6.0) * d } else { (e - f) * 0.5 / g };
    if tm { [s[0] * c + g2 / eps * s[1] * q, s[1] * c + eps * s[0] * q] } else { [s[0] * c + s[1] * q, s[1] * c + g2 * s[0] * q] }
}

/// The layers seen from an open side: heights and permittivities from the far side towards it.
struct Side<'a> {
    media: &'a Media,
    /// Mirrored, so that the open side is always up.
    flip: bool,
    k0: f64,
    omega: f64,
    height: f64,
}

impl Side<'_> {
    fn new(media: &Media, flip: bool, omega: f64) -> Side<'_> {
        Side { media, flip, k0: omega / C0 * 1e-3, omega, height: media.layers.iter().map(|l| l.0).sum() }
    }
    fn layer(&self, i: usize) -> (f64, c64) {
        self.media.layers[if self.flip { self.media.layers.len() - 1 - i } else { i }]
    }
    fn far(&self) -> Bound {
        if self.flip { self.media.top } else { self.media.bottom }
    }
    fn near(&self) -> Bound {
        if self.flip { self.media.bottom } else { self.media.top }
    }
    fn z(&self, z: f64) -> f64 {
        if self.flip { self.height - z } else { z }
    }
    /// Solution obeying the far boundary: (V, U) at the bottom of every layer, then on top.
    fn march(&self, kr2: c64, tm: bool) -> Vec<[c64; 2]> {
        let g0 = (kr2 - self.k0 * self.k0).sqrt();
        let mut s = match self.far() {
            Bound::Open => [ONE, if tm { g0.inv() } else { g0 }],
            Bound::Ground(z) => [if tm { z * J * (self.omega * EPS0 * 1e-3) } else { z / (J * (self.omega * MU0 * 1e-3)) }, ONE],
        };
        let mut out = vec![s];
        for i in 0..self.media.layers.len() {
            let (h, eps) = self.layer(i);
            s = step(s, kr2 - eps * self.k0 * self.k0, eps, tm, h);
            out.push(s);
        }
        out
    }
    /// (V, E_z) at a height, for TE only V.
    fn at(&self, m: &[[c64; 2]], kr2: c64, tm: bool, z: f64) -> [c64; 2] {
        let (mut z, mut i) = (self.z(z), 0);
        while i + 1 < self.media.layers.len() && z > self.layer(i).0 + 1e-9 {
            z -= self.layer(i).0;
            i += 1;
        }
        let eps = self.layer(i).1;
        let s = step(m[i], kr2 - eps * self.k0 * self.k0, eps, tm, z);
        // Mirroring turns the vertical axis over.
        let up = if self.flip { -1.0 } else { 1.0 };
        [s[0], -J * kr2.sqrt() * s[1] / eps * up]
    }
    /// Field at heights `zs` of a unit plane wave arriving from `u` = cos(angle from this side's
    /// normal): E_rho and E_z of the theta polarization, E_phi of the phi polarization.
    fn arriving(&self, u: f64, zs: &[f64]) -> Vec<[c64; 3]> {
        let kr2 = c64::new(self.k0 * self.k0 * (1.0 - u * u), 0.0);
        let g0 = J * self.k0 * u;
        let phase = (g0 * self.height).exp();
        let (e, h) = (self.march(kr2, true), self.march(kr2, false));
        let (a, b) = (*e.last().unwrap(), *h.last().unwrap());
        // Scale the downward half of the wave in air to the wanted one.
        let ce = phase * 2.0 * u / (a[0] + g0 * a[1]);
        let ch = phase * 2.0 * g0 / (g0 * b[0] + b[1]);
        // The theta unit vector points down on the upper side and up, mirrored, on the lower.
        let turn = if self.flip { -1.0 } else { 1.0 };
        zs.iter().map(|z| {
            let (v, w) = (self.at(&e, kr2, true, *z), self.at(&h, kr2, false, *z));
            [v[0] * ce * turn, v[1] * ce * turn, w[0] * ch]
        }).collect()
    }

    /// Guided modes: propagation constant and, at heights `zs`, the field normalized so that the
    /// squared reaction with a current, integrated over angle, is the power sent out.
    fn modes(&self, zs: &[f64]) -> Vec<(bool, f64, Vec<[c64; 2]>)> {
        let eps = |i: usize| self.layer(i).1.re;
        let layers = self.media.layers.len();
        let top = (0..layers).map(eps).fold(1.0, f64::max).sqrt() * self.k0;
        // Between two planes slower and faster waves than in air both stay inside.
        let closed = self.near() != Bound::Open && self.far() != Bound::Open;
        let low = if closed { 0.0 } else { self.k0 };
        let ideal = |b: Bound| if b == Bound::Open { b } else { Bound::Ground(c64::ZERO) };
        let media = Media { layers: (0..layers).map(|i| (self.layer(i).0, eps(i).into())).collect(), bottom: ideal(self.far()), top: ideal(self.near()) };
        let s = Side::new(&media, false, self.omega);
        let mut out = vec![];
        for tm in [true, false] {
            // Mismatch at the near boundary, real for loss-free layers.
            let miss = |b: f64| {
                let m = s.march(c64::new(b * b, 0.0), tm);
                let e = m.last().unwrap();
                let g0 = (b * b - self.k0 * self.k0).max(0.0).sqrt();
                if media.top != Bound::Open {
                    e[0].re
                } else if tm {
                    e[1].re * g0 + e[0].re
                } else {
                    e[1].re + g0 * e[0].re
                }
            };
            // Weakly bound modes sit extremely close to the lower limit, so look there first.
            let x = |t: f64| (low * low + (top * top * 1.0001 - low * low) * t.powi(3)).sqrt();
            let n = 400;
            let mut last = (x(1e-5), miss(x(1e-5)));
            for i in 1..=n {
                let now = (x(i as f64 / n as f64), miss(x(i as f64 / n as f64)));
                if last.1 * now.1 < 0.0 {
                    let (mut a, mut b) = (last, now);
                    for _ in 0..80 {
                        let c = 0.5 * (a.0 + b.0);
                        let m = miss(c);
                        if m * a.1 > 0.0 { a = (c, m) } else { b = (c, m) }
                    }
                    out.push((tm, 0.5 * (a.0 + b.0)));
                }
                last = now;
            }
        }
        // Tightest bound first: those exist at every frequency, so each keeps its place.
        out.sort_by(|a, b| b.1.total_cmp(&a.1));
        out.into_iter().map(|(tm, b)| {
            let kr2 = c64::new(b * b, 0.0);
            let m = s.march(kr2, tm);
            // Integral of eps |E_z|^2 (TM) or |E|^2 (TE) over height.
            let g = (b * b - self.k0 * self.k0).max(0.0).sqrt();
            let mut norm = 0.0;
            for (side, end) in [(media.bottom, m[0]), (media.top, m[layers])] {
                if side == Bound::Open {
                    let e = if tm { end[1] * b } else { end[0] };
                    norm += e.norm_sqr() / (2.0 * g);
                }
            }
            for (i, state) in m.iter().enumerate().take(layers) {
                let (h, eps) = s.layer(i);
                for (t, w) in gauss(12) {
                    let e = step(*state, kr2 - eps * self.k0 * self.k0, eps, tm, t * h);
                    norm += w * h * if tm { e[1].norm_sqr() * b * b / eps.re } else { e[0].norm_sqr() };
                }
            }
            // Lengths in mm: the reaction is in A mm, the norm in mm.
            let k = if tm { b * b * 1e3 / (8.0 * PI * self.omega * EPS0) } else { self.omega * MU0 * 1e-3 / (8.0 * PI) };
            let scale = (k / norm).sqrt();
            let field = zs.iter().map(|z| s.at(&m, kr2, tm, self.z(*z))).map(|v| [v[0] * scale, v[1] * scale * if self.flip { -1.0 } else { 1.0 }]).collect();
            (tm, b, field)
        }).collect()
    }
}

impl Sources {
    /// For each port, the reaction with a field e^{+j kr (x cos + y sin)} given by height as
    /// (E_rho, E_z, E_phi): one number for the first two, one for the last.
    fn react(&self, centre: [f64; 2], kr: f64, phi: f64, level: &[usize], field: &[[c64; 3]], out: &mut [[c64; 2]]) {
        let (s, c) = phi.sin_cos();
        out.fill([c64::ZERO; 2]);
        for (k, p) in self.at.iter().enumerate() {
            let (sin, cos) = (kr * ((p[0] - centre[0]) * c + (p[1] - centre[1]) * s)).sin_cos();
            let e = c64::new(cos, sin);
            let f = &field[level[k]];
            let (rho, z, az) = (f[0] * e, f[1] * e, f[2] * e);
            let j = &self.j[k * self.ports..(k + 1) * self.ports];
            for (o, j) in out.iter_mut().zip(j) {
                if self.vertical[k] {
                    o[0] += j[0] * z;
                } else {
                    o[0] += (j[0] * c + j[1] * s) * rho;
                    o[1] += (j[1] * c - j[0] * s) * az;
                }
            }
        }
    }

    /// Add this region's fields to those of the ports.
    pub fn send(&self, media: &Media, f_hz: f64, plan: &Plan, out: &mut [Fields]) {
        let sphere = plan.sphere;
        let omega = 2.0 * PI * f_hz;
        let k0 = omega / C0 * 1e-3;
        let mut zs: Vec<f64> = vec![];
        let level: Vec<usize> = self.at.iter().map(|p| zs.iter().position(|z| (z - p[2]).abs() < 1e-9).unwrap_or_else(|| {
            zs.push(p[2]);
            zs.len() - 1
        })).collect();
        // sqrt(W/sr) per A mm V/m of reaction.
        let amp = -J * (omega * MU0 * 1e-3 / (4.0 * PI * (MU0 / EPS0).sqrt().sqrt()));
        for f in out.iter_mut() {
            f.sphere.resize(sphere.len(), [c64::ZERO; 2]);
        }
        // Everything along one direction at once, for all ports.
        let sweep = |rays: Vec<(f64, f64, usize)>, fields: &[Vec<[c64; 3]>]| -> Vec<Vec<[c64; 2]>> {
            rays.into_par_iter().map(|(kr, phi, k)| {
                let mut o = vec![[c64::ZERO; 2]; self.ports];
                self.react(plan.centre, kr, phi, &level, &fields[k], &mut o);
                o
            }).collect()
        };
        for flip in [false, true] {
            let side = Side::new(media, flip, omega);
            if side.near() != Bound::Open {
                continue;
            }
            // Even steps for looking at.
            let n = sphere.around;
            let fields: Vec<_> = (0..=sphere.quarter).map(|r| side.arriving(sphere.theta(r).cos().max(1e-4), &zs)).collect();
            let rays = (0..fields.len() * n).map(|i| (k0 * sphere.theta(i / n).sin(), sphere.phi(i % n), i / n)).collect();
            for (i, v) in sweep(rays, &fields).into_iter().enumerate() {
                let row = if flip { 2 * sphere.quarter - i / n } else { i / n };
                for (f, v) in out.iter_mut().zip(v) {
                    f.sphere[row * n + i % n] = [v[0] * amp, v[1] * amp];
                }
            }
            // For power: a thin board bends the field sharply at the horizon, so crowd nodes there.
            let nodes = gauss(plan.nodes);
            let us: Vec<f64> = nodes.iter().map(|x| x.0.powi(3)).collect();
            let fields: Vec<_> = us.iter().map(|u| side.arriving(*u, &zs)).collect();
            let rays = (0..us.len() * n).map(|i| (k0 * (1.0 - us[i / n].powi(2)).sqrt(), sphere.phi(i % n), i / n)).collect();
            for (i, v) in sweep(rays, &fields).into_iter().enumerate() {
                let (t, w) = nodes[i / n];
                let w = (w * 3.0 * t * t * 2.0 * PI / n as f64).sqrt();
                for (f, v) in out.iter_mut().zip(v) {
                    f.radiated.extend([v[0] * amp * w, v[1] * amp * w]);
                }
            }
        }
        let side = Side::new(media, media.top != Bound::Open, omega);
        let n = plan.ring;
        let mut modes = side.modes(&zs);
        // A place for each mode, whether or not it exists at this frequency.
        for tm in [true, false] {
            for _ in 0..MODES {
                let Some(k) = modes.iter().position(|m| m.0 == tm) else {
                    out.iter_mut().for_each(|f| f.guided.extend(vec![c64::ZERO; n]));
                    continue;
                };
                let (_, b, field) = modes.remove(k);
                let field: Vec<[c64; 3]> = field.iter().map(|v| if tm { [v[0], v[1], c64::ZERO] } else { [c64::ZERO, c64::ZERO, v[0]] }).collect();
                let rays = (0..n).map(|i| (b, 2.0 * PI * i as f64 / n as f64, 0)).collect();
                for v in sweep(rays, &[field]) {
                    for (f, v) in out.iter_mut().zip(v) {
                        f.guided.push(v[usize::from(!tm)] * (2.0 * PI / n as f64).sqrt());
                    }
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn power(v: &[c64]) -> f64 {
        v.iter().map(|x| x.norm_sqr()).sum()
    }
    fn dipole(at: P3, vertical: bool) -> Sources {
        Sources { at: vec![at], vertical: vec![vertical], j: vec![[ONE, c64::ZERO]], ports: 1 }
    }

    #[test]
    fn gauss_rule() {
        for n in [1, 5, 14, 30] {
            let g = gauss(n);
            assert!((g.iter().map(|x| x.1).sum::<f64>() - 1.0).abs() < 1e-12);
            assert!((g.iter().map(|x| x.1 * x.0.powi(2 * n as i32 - 1)).sum::<f64>() * 2.0 * n as f64 - 1.0).abs() < 1e-9);
        }
    }

    /// Textbook: P = eta (k I l)^2 / (6 pi) and directivity 1.5; doubled field over ground.
    #[test]
    fn short_dipole_in_air_and_over_ground() {
        let f = 3e9;
        let k0 = 2.0 * PI * f / C0;
        let p0 = (MU0 / EPS0).sqrt() * (k0 * 1e-3).powi(2) / (6.0 * PI);
        let s = Plan::new(k0 * 1e-3, k0 * 1e-3, [0.0; 2], 1.0);
        for vertical in [false, true] {
            for (bottom, power_ratio, gain) in [(Bound::Open, 1.0, 1.5), (Bound::Ground(c64::ZERO), 2.0, 3.0)] {
                if bottom != Bound::Open && !vertical {
                    continue;
                }
                let media = Media { layers: vec![(1e-3, ONE)], bottom, top: Bound::Open };
                let mut out = [Fields::default()];
                dipole([0.0, 0.0, 0.5e-3], vertical).send(&media, f, &s, &mut out);
                let p = power(&out[0].radiated);
                let peak = out[0].sphere.iter().map(|e| e[0].norm_sqr() + e[1].norm_sqr()).fold(0.0, f64::max);
                println!("vertical {vertical} {bottom:?}: {:.6} {:.5}", p / p0, 4.0 * PI * peak / p);
                assert!((p / p0 / power_ratio - 1.0).abs() < 1e-4 && (4.0 * PI * peak / p / gain - 1.0).abs() < 1e-3);
            }
        }
    }

    /// Published closed form for a horizontal dipole on a thin grounded slab (Jackson and
    /// Alexopoulos 1991): share radiated rather than sent into the surface wave.
    #[test]
    fn surface_wave_share_on_thin_boards() {
        for er in [2.2, 3.66, 10.0] {
            let mut last = 1.0;
            for kh in [0.1, 0.03, 0.01] {
                let f = 5e9;
                let k0 = 2.0 * PI * f / C0 * 1e-3;
                let h = kh / k0;
                let media = Media { layers: vec![(h, c64::new(er, 0.0))], bottom: Bound::Ground(c64::ZERO), top: Bound::Open };
                let mut out = [Fields::default()];
                dipole([0.0, 0.0, h], false).send(&media, f, &Plan::new(k0, k0 * er.sqrt(), [0.0; 2], 0.1), &mut out);
                let (r, g) = (power(&out[0].radiated), power(&out[0].guided));
                let c1 = 1.0 - 1.0 / er + 0.4 / (er * er);
                let want = 1.0 / (1.0 + 0.75 * PI * kh * (1.0 - 1.0 / er).powi(3) / c1);
                let off = (r / (r + g) - want).abs();
                println!("er {er} k0h {kh}: {:.4}, formula {want:.4}", r / (r + g));
                // The formula is the thin limit, so the two must meet there.
                assert!(off < 0.6 * kh && off < last);
                last = off;
            }
        }
    }

    /// A current across two planes sends out a cylindrical wave: P = w mu I^2 h / 4 for a full-height
    /// filament (RMS), in closed form.
    #[test]
    fn filament_between_planes() {
        let (f, h, er) = (3e9, 0.5, 4.0);
        let media = Media { layers: vec![(h, c64::new(er, 0.0))], bottom: Bound::Ground(c64::ZERO), top: Bound::Ground(c64::ZERO) };
        let mut out = [Fields::default()];
        let s = Sources { at: vec![[0.0, 0.0, 0.25 * h], [0.0, 0.0, 0.75 * h]], vertical: vec![true; 2], j: vec![[ONE * (0.5 * h), c64::ZERO]; 2], ports: 1 };
        s.send(&media, f, &Plan::new(0.06, 0.12, [0.0; 2], 1.0), &mut out);
        let want = 2.0 * PI * f * MU0 * h * 1e-3 / 4.0;
        println!("{} {want}", power(&out[0].guided));
        assert!((power(&out[0].guided) / want - 1.0).abs() < 1e-3 && out[0].radiated.is_empty());
    }
}
