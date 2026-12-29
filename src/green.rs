//! Green's functions of a layered board for horizontal and vertical currents.
//!
//! Mixed-potential form (time dependence e^{jwt}, lengths in mm). The reaction of two currents is
//!
//!   jw mu0 <W . J; A>_horizontal + jw mu0 <Wz Jz; Kzz> + jw mu0 (<Wz (rho^ . J); Kzr> + transpose)
//!     + 1/(jw eps0) <div W div J; Phi>
//!
//! with one scalar potential Phi for every orientation, so charge flows from trace to via without
//! special terms. Per spectral sample each kernel follows from TE and TM transmission lines along z:
//!
//!   A   = V_i^h                          Phi = (V_i^e + k0^2 V_i^h) / kr^2
//!   Kzz = -(I_v^h + k0^2 I_v^e) / kr^2 + I_v^e (1/eps + 1/eps')
//!   Kzr = -S1{(I_i^h - I_i^e) / kr}
//!
//! where V_i^h is normalized by jw mu0, V_i^e by 1/(jw eps0), and so on. Static images, found by
//! tracing rays through the layers, carry the singular part in closed form. The smooth rest is a
//! Sommerfeld integral tabulated against distance.
use crate::bessel::{h01, j01};
use crate::materials::{C0, EPS0, MU0};
use faer::c64;
use rayon::prelude::*;
use std::f64::consts::PI;

const ONE: c64 = c64::new(1.0, 0.0);

/// What bounds the layers below or above.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Bound {
    Open,
    /// Ground plane with this surface impedance in ohms.
    Ground(c64),
}

/// Dielectric layers from bottom to top; `Open` ends are air.
#[derive(Clone, Debug)]
pub struct Media {
    /// Thickness in mm and complex relative permittivity.
    pub layers: Vec<(f64, c64)>,
    pub bottom: Bound,
    pub top: Bound,
}

/// Heights at which the kernels are wanted.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Level {
    pub z: f64,
    /// Vertical-current sample (inside a layer) rather than a copper sheet.
    pub vertical: bool,
}

/// Which pair of kernels a level pair needs: scalar potential plus one vector kernel.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Pair {
    /// Horizontal-horizontal: A
    Sheet,
    /// Vertical observation, horizontal source: Kzr
    Mixed,
    /// Vertical-vertical: Kzz
    Barrel,
}

/// Static term: the source mirrored to height `flip * z' + shift`, seen from distance
/// R^2 = rho^2 + d^2. Contributes coefficient / (4 pi R) to Phi, A and Kzz, and
/// -coefficient (1 - d/R) / (2 pi rho) to Kzr. The same set holds throughout a pair of layers.
#[derive(Clone, Copy, Debug)]
pub struct Image {
    pub flip: f64,
    pub shift: f64,
    pub phi: c64,
    pub vec: c64,
}

struct Region {
    /// Interface heights, bottom to top; z[0] is the lower bound.
    z: Vec<f64>,
    eps: Vec<c64>,
    bottom: Bound,
    top: Bound,
    omega: f64,
}

const MAX_IMAGES: usize = 10;

pub struct Green {
    pub levels: Vec<Level>,
    grid: Grid,
    /// For each level pair either way round: where its table is, and height differences of its images.
    slots: Vec<usize>,
    heights: Vec<Vec<f64>>,
    /// For each level pair (observation, source): images and table of (Phi, vector) rests.
    pairs: Vec<Option<PairTable>>,
}

struct PairTable {
    images: Vec<Image>,
    rest: Vec<[c64; 2]>,
}

/// Table spacing: geometric near the origin, uniform once limited by wavelength, with one smooth
/// map from distance to index: `per_log` ln(1 + rho/r0) + rho/step.
#[derive(Clone, Copy, Debug)]
struct Grid {
    r0: f64,
    per_log: f64,
    step: f64,
    n: usize,
}

impl Grid {
    fn new(scale: f64, wavelength: f64, rmax: f64) -> Self {
        let mut g = Self { r0: 0.5 * scale, per_log: 12.0, step: wavelength / 50.0, n: 0 };
        g.n = g.index(rmax).ceil() as usize + 4;
        g
    }
    fn index(&self, r: f64) -> f64 {
        (1.0 + r / self.r0).ln() * self.per_log + r / self.step
    }
    fn rho(&self, i: usize) -> f64 {
        // index() is concave, so Newton from zero climbs monotonically.
        let mut r = 0.0;
        for _ in 0..60 {
            let dr = (i as f64 - self.index(r)) / (self.per_log / (self.r0 + r) + 1.0 / self.step);
            r += dr;
            if dr.abs() < 1e-14 * r {
                break;
            }
        }
        r
    }
}

/// Upward and downward reflection at one spectral point, for one polarization.
struct Lines {
    gamma: Vec<c64>,
    /// Characteristic impedance.
    z: Vec<c64>,
    /// Voltage reflection looking down from the bottom, up from the top, of each layer.
    down: Vec<c64>,
    up: Vec<c64>,
}

impl Region {
    fn n(&self) -> usize {
        self.eps.len()
    }
    /// Thickness, infinite for open ends.
    fn h(&self, i: usize) -> f64 {
        self.z[i + 1] - self.z[i]
    }
    fn layer_of(&self, z: f64) -> usize {
        // On an interface, take the layer below; either side gives the same fields.
        let tol = 1e-9;
        (0..self.n()).find(|&i| z <= self.z[i + 1] + tol).unwrap_or(self.n() - 1)
    }

    fn lines(&self, kr2: c64, tm: bool) -> Lines {
        let k02 = (self.omega / C0 * 1e-3).powi(2);
        let n = self.n();
        let gamma: Vec<c64> = self.eps.iter().map(|e| (kr2 - e * k02).sqrt()).collect();
        let z: Vec<c64> = (0..n).map(|i| if tm { gamma[i] / self.eps[i] } else { gamma[i].inv() }).collect();
        let end = |b: Bound, zi: c64| match b {
            Bound::Open => c64::ZERO,
            Bound::Ground(zs) => {
                let j = c64::new(0.0, 1.0);
                let s = if tm { zs * j * self.omega * EPS0 * 1e-3 } else { zs / (j * self.omega * MU0 * 1e-3) };
                (s - zi) / (s + zi)
            }
        };
        let step = |from: usize, to: usize, beyond: c64| {
            // Reflection from layer `to` whose far side reflects `beyond`.
            let e = if self.h(to).is_finite() { beyond * (-gamma[to] * 2.0 * self.h(to)).exp() } else { c64::ZERO };
            let zin = z[to] * (ONE + e) / (ONE - e);
            (zin - z[from]) / (zin + z[from])
        };
        let (mut down, mut up) = (vec![c64::ZERO; n], vec![c64::ZERO; n]);
        down[0] = end(self.bottom, z[0]);
        for i in 1..n {
            down[i] = step(i, i - 1, down[i - 1]);
        }
        up[n - 1] = end(self.top, z[n - 1]);
        for i in (0..n - 1).rev() {
            up[i] = step(i, i + 1, up[i + 1]);
        }
        Lines { gamma, z, down, up }
    }

    /// (V_i, I_i, I_v) at `z` from unit sources at `zs`.
    fn line_green(&self, l: &Lines, z: f64, n: usize, zs: f64, m: usize) -> (c64, c64, c64) {
        let ex = |i: usize, d: f64| if d.is_finite() { (-l.gamma[i] * d).exp() } else { c64::ZERO };
        let refl = |r: c64, i: usize, d: f64| if r == c64::ZERO { c64::ZERO } else { r * ex(i, d) };
        let (zb, zt) = (self.z[m], self.z[m + 1]);
        // Waves in the source layer. `i` and `v` are the launch signs of the downward wave.
        let den = ONE - refl(l.down[m] * l.up[m], m, 2.0 * (zt - zb));
        let wave = |at: f64, sd: f64| {
            // Returns (voltage, current * Z) at height `at` in layer m for upward launch 1/2, downward sd/2.
            let (dn, up) = (zs - zb, zt - zs);
            // Total upward-going and downward-going amplitudes, referred to the source height.
            let rd = refl(l.down[m], m, 2.0 * dn);
            let ru = refl(l.up[m], m, 2.0 * up);
            let u = (ONE + rd * sd) / den;
            let d = (ONE * sd + ru) / den;
            let above = at >= zs;
            let s = (at - zs).abs();
            // Above the source: upward wave u, plus its reflection; below: downward wave d.
            let (fwd, back) = if above {
                (u * ex(m, s), u * refl(l.up[m], m, 2.0 * up - s))
            } else {
                (d * ex(m, s), d * refl(l.down[m], m, 2.0 * dn - s))
            };
            let sign = if above { 0.5 } else { -0.5 };
            ((fwd + back) * 0.5, (fwd - back) * sign)
        };
        if n == m {
            let ((vi, ii), (_, iv)) = (wave(z, 1.0), wave(z, -1.0));
            return (vi * l.z[m], ii, iv / l.z[m]);
        }
        // Carry the voltage through the layers in between.
        let edge = if n > m { zt } else { zb };
        let (mut vi, mut vv) = (wave(edge, 1.0).0 * l.z[m], wave(edge, -1.0).0);
        let mut i = m;
        loop {
            i = if n > m { i + 1 } else { i - 1 };
            let r = if n > m { l.up[i] } else { l.down[i] };
            let h = self.h(i);
            let den = ONE + refl(r, i, 2.0 * h);
            let s = if i == n { if n > m { z - self.z[i] } else { self.z[i + 1] - z } } else { h };
            let (f, b) = (ex(i, s) / den, refl(r, i, 2.0 * h - s) / den);
            if i == n {
                let sign = if n > m { 1.0 } else { -1.0 };
                let cur = (f - b) * sign / l.z[i];
                return (vi * (f + b), vi * cur, vv * cur);
            }
            vi *= f + b;
            vv *= f + b;
        }
    }

    /// Follow static rays between the layers of two heights, nearest images first.
    fn images(&self, z: f64, zs: f64, kind: Pair) -> Vec<Image> {
        #[derive(Clone, Copy)]
        struct Ray {
            layer: usize,
            up: bool,
            src_up: bool,
            flip: f64,
            shift: f64,
            /// TM and TE amplitudes.
            e: c64,
            h: f64,
        }
        let (n, m) = (self.layer_of(z), self.layer_of(zs));
        let ratio = self.eps[n] / self.eps[m];
        let mut out: Vec<Image> = vec![];
        let mut add = |r: &Ray| {
            let (dir, src) = (if r.up { 1.0 } else { -1.0 }, if r.src_up { 1.0 } else { -1.0 });
            let vec = match kind {
                Pair::Sheet => r.h.into(),
                Pair::Barrel => ((ONE + ratio) * r.e - r.h) * (dir * src),
                Pair::Mixed => (-ratio * r.e + r.h) * (0.5 * dir),
            };
            let phi = r.e / self.eps[m];
            match out.iter_mut().find(|i| i.flip == r.flip && (i.shift - r.shift).abs() < 1e-9) {
                Some(i) => {
                    i.phi += phi;
                    i.vec += vec;
                }
                None => out.push(Image { flip: r.flip, shift: r.shift, phi, vec }),
            }
        };
        let start = Ray { layer: m, up: true, src_up: true, flip: 1.0, shift: 0.0, e: ONE, h: 1.0 };
        if n == m {
            add(&start);
        }
        let mut rays = vec![start, Ray { up: false, src_up: false, ..start }];
        let total: f64 = (0..self.n()).map(|i| self.h(i)).filter(|h| h.is_finite()).sum();
        // Distance from the image to the face the ray meets next.
        let face = |r: &Ray| if r.up { self.z[r.layer + 1] } else { self.z[r.layer] };
        let dist = |r: &Ray| (face(r) - r.flip * zs - r.shift).abs();
        for _ in 0..400 {
            let Some(k) = (0..rays.len()).min_by(|a, b| dist(&rays[*a]).total_cmp(&dist(&rays[*b]))) else { break };
            let r = rays.swap_remove(k);
            if dist(&r) > 4.0 * total {
                break;
            }
            let zi = face(&r);
            let back = Ray { up: !r.up, flip: -r.flip, shift: 2.0 * zi - r.shift, ..r };
            let mut go = |ray: Ray| {
                if ray.layer == n {
                    add(&ray);
                }
                rays.push(ray);
            };
            let next = if r.up { r.layer + 1 } else { r.layer.wrapping_sub(1) };
            if next >= self.n() {
                if let Bound::Ground(_) = if r.up { self.top } else { self.bottom } {
                    go(Ray { e: -r.e, h: -r.h, ..back });
                }
                continue;
            }
            let g = (self.eps[r.layer] - self.eps[next]) / (self.eps[r.layer] + self.eps[next]);
            if (g * r.e).norm() > 1e-3 {
                go(Ray { e: r.e * g, h: 0.0, ..back });
            }
            if r.e.norm() > 1e-3 || r.h != 0.0 {
                go(Ray { layer: next, e: r.e * (ONE + g), ..r });
            }
        }
        out.sort_by(|a, b| a.d(z, zs).total_cmp(&b.d(z, zs)));
        out
    }

    /// Spectral (Phi, vector) kernels.
    fn spectral(&self, kr: c64, e: &Lines, h: &Lines, z: f64, zs: f64, kind: Pair) -> [c64; 2] {
        let k02 = (self.omega / C0 * 1e-3).powi(2);
        let (n, m) = (self.layer_of(z), self.layer_of(zs));
        let (ve, ie, ive) = self.line_green(e, z, n, zs, m);
        let (vh, ih, ivh) = self.line_green(h, z, n, zs, m);
        let kr2 = kr * kr;
        let phi = (ve + vh * k02) / kr2;
        let vec = match kind {
            Pair::Sheet => vh,
            Pair::Barrel => -(ivh + ive * k02) / kr2 + ive * (self.eps[n].inv() + self.eps[m].inv()),
            Pair::Mixed => -(ih - ie) / kr,
        };
        [phi, vec]
    }
}

/// Spectral form of the images; S0 of e^{-kr d}/(2 kr) is 1/(4 pi R).
fn image_spectrum(images: &[Image], kr: c64, z: f64, zs: f64, kind: Pair) -> [c64; 2] {
    let (mut p, mut v) = (c64::ZERO, c64::ZERO);
    for i in images {
        let x = (-kr * i.d(z, zs)).exp();
        p += i.phi * x;
        v += i.vec * x;
    }
    let half = (kr * 2.0).inv();
    [p * half, if kind == Pair::Mixed { -v / kr } else { v * half }]
}

impl Image {
    /// Height difference between the observer and the mirrored source.
    pub fn d(&self, z: f64, zs: f64) -> f64 {
        (z - self.flip * zs - self.shift).abs()
    }

    #[cfg(test)]
    pub fn eval(&self, rho: f64, z: f64, zs: f64, kind: Pair) -> [c64; 2] {
        let d = self.d(z, zs);
        let r = rho.hypot(d);
        let g = 1.0 / (4.0 * PI * r);
        let v = match kind {
            Pair::Mixed if rho < 1e-9 => 0.0,
            // 1 - d/R = rho^2 / (R (R + d))
            Pair::Mixed => -rho / (2.0 * PI * r * (r + d)),
            _ => g,
        };
        [self.phi * g, self.vec * v]
    }
}

/// 16-point Gauss-Legendre on [-1, 1] (positive half).
const GL: [(f64, f64); 8] = [
    (0.0950125098376374, 0.1894506104550685),
    (0.2816035507792589, 0.1826034150449236),
    (0.4580167776572274, 0.1691565193950025),
    (0.6178762444026438, 0.1495959888165767),
    (0.755404408355003, 0.1246289712555339),
    (0.8656312023878318, 0.0951585116824928),
    (0.9445750230732326, 0.0622535239386479),
    (0.9894009349916499, 0.0271524594117541),
];

fn gauss(a: f64, b: f64) -> impl Iterator<Item = (f64, f64)> {
    let (c, h) = (0.5 * (a + b), 0.5 * (b - a));
    GL.iter().flat_map(move |&(x, w)| [(c - h * x, w * h), (c + h * x, w * h)])
}

/// Natural logarithm of ordinary positive numbers, as good as that of the system but in a form for vectors.
#[allow(clippy::excessive_precision)]
#[inline(always)]
pub fn ln<const FMA: bool, const N: usize>(x: [f64; N]) -> [f64; N] {
    // Series of 2 atanh(s) after fdlibm, with x = 2^k m and m within a factor of sqrt 2 of one.
    const L: [f64; 7] = [6.666666666666735130e-01, 3.999999999940941908e-01, 2.857142874366239149e-01, 2.222219843214978396e-01, 1.818357216161805012e-01, 1.531383769920937332e-01, 1.479819860511658591e-01];
    let ma = |a: f64, b: f64, c: f64| if FMA { a.mul_add(b, c) } else { a * b + c };
    let mut out = [0.0; N];
    for i in 0..N {
        let b = x[i].to_bits() + (0x3ff0_0000_0000_0000 - 0x3fe6_a09e_667f_3bcd);
        // The exponent as a number, by way of the lowest bits of a large one.
        let k = f64::from_bits((b >> 52) | 0x4330_0000_0000_0000) - (4503599627370496.0 + 1023.0);
        let m = f64::from_bits((b & 0x000f_ffff_ffff_ffff) + 0x3fe6_a09e_667f_3bcd);
        let f = m - 1.0;
        let s = f / (2.0 + f);
        let z = s * s;
        let r = z * ma(z, ma(z, ma(z, ma(z, ma(z, ma(z, L[6], L[5]), L[4]), L[3]), L[2]), L[1]), L[0]);
        let h = 0.5 * f * f;
        out[i] = ma(k, 6.93147180369123816490e-01, f - (h - ma(s, h + r, k * 1.90821492927058770002e-10)));
    }
    out
}

#[derive(Clone, Copy, PartialEq)]
enum Fun {
    J,
    H1,
    H2,
}

struct Node {
    kr: c64,
    /// Includes kr dkr / (2 pi).
    w: c64,
    fun: Fun,
    near: bool,
    far: bool,
}

impl Green {
    fn region(media: &Media, omega: f64) -> (Region, f64) {
        let (mut z, mut eps) = (vec![0.0], vec![]);
        if media.bottom == Bound::Open {
            (z, eps) = (vec![f64::NEG_INFINITY, 0.0], vec![ONE]);
        }
        let mut y = 0.0;
        for &(h, e) in &media.layers {
            y += h;
            z.push(y);
            eps.push(e);
        }
        if media.top == Bound::Open {
            z.push(f64::INFINITY);
            eps.push(ONE);
        }
        (Region { z, eps, bottom: media.bottom, top: media.top, omega }, y)
    }

    fn kind(o: Level, s: Level, i: usize, j: usize) -> Option<Pair> {
        match (o.vertical, s.vertical) {
            (false, false) if i <= j => Some(Pair::Sheet),
            (true, true) if i <= j => Some(Pair::Barrel),
            (true, false) => Some(Pair::Mixed),
            _ => None,
        }
    }

    /// Which images each level pair (row-major) uses, so that callers can integrate them once and
    /// reuse the result at every frequency. `like[l]` names a level whose set level l shares.
    pub fn image_sets(media: &Media, levels: &[Level], like: &[usize]) -> Vec<Vec<Image>> {
        let (reg, _) = Self::region(media, 1.0);
        let n = levels.len();
        (0..n * n)
            .map(|p| {
                let (i, j) = (p / n, p % n);
                let (a, b) = (levels[like[i]], levels[like[j]]);
                Self::kind(levels[i], levels[j], i, j).map_or(vec![], |k| {
                    let mut v = reg.images(a.z, b.z, k);
                    v.truncate(MAX_IMAGES);
                    v
                })
            })
            .collect()
    }

    #[cfg(test)]
    /// Sub-boards separated by infinite planes are independent; pass one region at a time.
    /// `rmax` is the largest horizontal distance that will be asked for.
    pub fn new(media: &Media, levels: &[Level], f_hz: f64, rmax: f64) -> Self {
        let same: Vec<usize> = (0..levels.len()).collect();
        Self::with_sets(media, levels, f_hz, rmax, &Self::image_sets(media, levels, &same), 1.5)
    }

    /// As `new`, extracting exactly the images in `sets`.
    pub fn with_sets(media: &Media, levels: &[Level], f_hz: f64, rmax: f64, sets: &[Vec<Image>], split: f64) -> Self {
        let omega = 2.0 * PI * f_hz;
        let k0 = omega / C0 * 1e-3;
        let (reg, y) = Self::region(media, omega);
        let height = y.max(1e-3);
        let kmax = reg.eps.iter().map(|e| (e.re * k0 * k0).sqrt()).fold(k0, f64::max);
        let n = levels.len();
        let wanted: Vec<(usize, Pair, Vec<Image>)> = (0..n * n)
            .filter_map(|p| {
                let (i, j) = (p / n, p % n);
                let kind = Self::kind(levels[i], levels[j], i, j)?;
                let all = reg.images(levels[i].z, levels[j].z, kind);
                let coef = |s: &Image| all.iter().find(|a| a.flip == s.flip && (a.shift - s.shift).abs() < 1e-9);
                let images = sets[p].iter().map(|s| coef(s).copied().unwrap_or(Image { phi: c64::ZERO, vec: c64::ZERO, ..*s })).collect();
                Some((p, kind, images))
            })
            .collect();

        // Integration path: over the surface-wave poles from 0 to a; then along the real axis for
        // short distances, or up and down from a (where Hankel functions decay) for long ones.
        let a = 1.5 * kmax;
        let switch = height * split;
        let mut nodes = vec![];
        let lift = (0.5 * k0).min(4.0 / rmax);
        let turns = 2 + (a * rmax / 8.0).ceil() as usize + (kmax / lift).ceil() as usize;
        for p in 0..turns {
            let (t0, t1) = (PI * p as f64 / turns as f64, PI * (p + 1) as f64 / turns as f64);
            for (t, w) in gauss(t0, t1) {
                let kr = c64::new(0.5 * a * (1.0 - t.cos()), lift * t.sin());
                let dk = c64::new(0.5 * a * t.sin(), lift * t.cos());
                nodes.push(Node { kr, w: dk * w, fun: Fun::J, near: true, far: true });
            }
        }
        let (mut t, mut dt) = (0.0, 0.3 * a);
        while t < 42.0 / switch {
            for (x, w) in gauss(t, t + dt) {
                for (s, fun) in [(1.0, Fun::H1), (-1.0, Fun::H2)] {
                    nodes.push(Node { kr: c64::new(a, s * x), w: c64::new(0.0, 0.5 * s * w), fun, near: false, far: true });
                }
            }
            t += dt;
            // Images left in the integrand oscillate along this path.
            dt = t.min(2.5 / height);
        }
        // Real axis until everything the images missed has died away.
        let (mut t, mut dt) = (a, 0.5 * a);
        let probe = |k: f64| {
            let kr = c64::new(k, 0.0);
            let (e, h) = (reg.lines(kr * kr, true), reg.lines(kr * kr, false));
            wanted.iter().map(|(p, kind, im)| {
                let (f, g) = (reg.spectral(kr, &e, &h, levels[p / n].z, levels[p % n].z, *kind), image_spectrum(im, kr, levels[p / n].z, levels[p % n].z, *kind));
                ((f[0] - g[0]).norm() + (f[1] - g[1]).norm()) * k * k
            }).fold(0.0, f64::max)
        };
        while t < 1e4 / height && (t < 4.0 / height || probe(t) > 1e-6 * t) {
            for (x, w) in gauss(t, t + dt) {
                nodes.push(Node { kr: c64::new(x, 0.0), w: c64::new(w, 0.0), fun: Fun::J, near: true, far: false });
            }
            t += dt;
            dt = t.min(8.0 / switch);
        }
        for q in &mut nodes {
            q.w *= q.kr / (2.0 * PI);
        }

        let grid = Grid::new(height.min(20.0 / k0), 2.0 * PI / kmax, rmax);
        // rest[distance][wanted], summed over so many nodes at a time: all at once would take gigabytes
        // where vias pass thick layers.
        let mut rows: Vec<Vec<[c64; 2]>> = vec![vec![[c64::ZERO; 2]; wanted.len()]; grid.n];
        for nodes in nodes.chunks(1024) {
            let spec: Vec<Vec<[c64; 2]>> = nodes
                .par_iter()
                .map(|q| {
                    let kr2 = q.kr * q.kr;
                    let (e, h) = (reg.lines(kr2, true), reg.lines(kr2, false));
                    wanted
                        .iter()
                        .map(|(p, kind, im)| {
                            let (f, g) = (reg.spectral(q.kr, &e, &h, levels[p / n].z, levels[p % n].z, *kind), image_spectrum(im, q.kr, levels[p / n].z, levels[p % n].z, *kind));
                            [(f[0] - g[0]) * q.w, (f[1] - g[1]) * q.w]
                        })
                        .collect()
                })
                .collect();
            rows.par_iter_mut().enumerate().for_each(|(i, sum)| {
                let rho = grid.rho(i);
                let far = rho > switch;
                for (q, s) in nodes.iter().zip(&spec) {
                    if !(if far { q.far } else { q.near }) {
                        continue;
                    }
                    let (b0, b1) = match q.fun {
                        Fun::J => j01(q.kr * rho),
                        Fun::H1 | Fun::H2 if q.kr.im.abs() * rho > 45.0 => continue,
                        Fun::H1 => h01(q.kr * rho, 1.0),
                        Fun::H2 => h01(q.kr * rho, -1.0),
                    };
                    for ((o, s), (_, kind, _)) in sum.iter_mut().zip(s).zip(&wanted) {
                        o[0] += s[0] * b0;
                        o[1] += s[1] * if *kind == Pair::Mixed { b1 } else { b0 };
                    }
                }
            });
        }
        let mut pairs: Vec<Option<PairTable>> = (0..n * n).map(|_| None).collect();
        for (k, (p, _, images)) in wanted.into_iter().enumerate() {
            pairs[p] = Some(PairTable { images, rest: rows.iter().map(|r| r[k]).collect() });
        }
        let slots = (0..n * n).map(|p| if pairs[p].is_some() { p } else { p % n * n + p / n }).collect();
        let heights = pairs.iter().enumerate().map(|(p, t)| t.iter().flat_map(|t| &t.images).map(|i| i.d(levels[p / n].z, levels[p % n].z)).collect()).collect();
        Self { levels: levels.to_vec(), grid, slots, heights, pairs }
    }

    fn pair(&self, obs: usize, src: usize) -> (&PairTable, Pair) {
        let n = self.levels.len();
        let kind = match (self.levels[obs].vertical, self.levels[src].vertical) {
            (false, false) => Pair::Sheet,
            (true, true) => Pair::Barrel,
            (true, false) => Pair::Mixed,
            (false, true) => panic!("mixed kernels take the vertical level as observer"),
        };
        let (i, j) = if kind != Pair::Mixed && obs > src { (src, obs) } else { (obs, src) };
        (self.pairs[i * n + j].as_ref().unwrap(), kind)
    }

    /// Images for observer `obs` and source `src`; symmetric kernels are stored with obs <= src.
    pub fn images(&self, obs: usize, src: usize) -> &[Image] {
        &self.pair(obs, src).0.images
    }

    #[cfg(test)]
    /// Smooth part of (Phi, vector) at horizontal distance `rho`.
    pub fn rest(&self, obs: usize, src: usize, rho: f64) -> [c64; 2] {
        let t = &self.pair(obs, src).0.rest;
        let x = self.grid.index(rho);
        let i = (x as usize).clamp(1, self.grid.n - 3);
        let u = x - i as f64;
        // Four-point Lagrange.
        let c = [-u * (u - 1.0) * (u - 2.0) / 6.0, (u * u - 1.0) * (u - 2.0) / 2.0, -u * (u + 1.0) * (u - 2.0) / 2.0, u * (u * u - 1.0) / 6.0];
        let mut out = [c64::ZERO; 2];
        for (k, c) in c.iter().enumerate() {
            let v = t[i + k - 1];
            out[0] += v[0] * *c;
            out[1] += v[1] * *c;
        }
        out
    }

    /// Name of the table for two levels in either order, for `kernels`.
    pub fn slot(&self, a: usize, b: usize) -> usize {
        self.slots[a * self.levels.len() + b]
    }

    /// As `eval` or, without `IMAGES`, `rest` for many squared distances: real and imaginary part of
    /// Phi, then of the vector.
    pub fn kernels<const IMAGES: bool>(&self, slot: usize, r2: &[f64], out: &mut [[f64; 4]]) {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma") {
            #[target_feature(enable = "avx2,fma")]
            unsafe fn wide<const IMAGES: bool>(g: &Green, slot: usize, r2: &[f64], out: &mut [[f64; 4]]) {
                g.look_up::<true, IMAGES>(slot, r2, out)
            }
            // SAFETY: just checked.
            return unsafe { wide::<IMAGES>(self, slot, r2, out) };
        }
        self.look_up::<{ cfg!(target_arch = "aarch64") }, IMAGES>(slot, r2, out)
    }

    /// FMA: whether the processor has fused multiply-add, which is slow without.
    #[inline(always)]
    fn look_up<const FMA: bool, const IMAGES: bool>(&self, slot: usize, r2: &[f64], out: &mut [[f64; 4]]) {
        const N: usize = 8;
        let ma = |a: f64, b: f64, c: f64| if FMA { a.mul_add(b, c) } else { a * b + c };
        let t = self.pairs[slot].as_ref().unwrap();
        let mixed = self.levels[slot / self.levels.len()].vertical && !self.levels[slot % self.levels.len()].vertical;
        let (scale, step, last) = (1.0 / self.grid.r0, 1.0 / self.grid.step, (self.grid.n - 3) as f64);
        assert!(r2.len() == out.len() && t.rest.len() == self.grid.n && self.grid.n >= 4);
        for (r2, out) in r2.chunks(N).zip(out.chunks_mut(N)) {
            let q: [f64; N] = std::array::from_fn(|i| if i < r2.len() { r2[i] } else { r2[0] });
            let rho = q.map(f64::sqrt);
            let x = ln::<FMA, N>(rho.map(|r| ma(r, scale, 1.0)));
            let x: [f64; N] = std::array::from_fn(|i| ma(x[i], self.grid.per_log, rho[i] * step));
            let at: [f64; N] = x.map(|x| x.max(1.0).min(last));
            let at: [i32; N] = at.map(|x| x as i32);
            let u: [f64; N] = std::array::from_fn(|i| x[i] - f64::from(at[i]));
            // Four-point Lagrange.
            let c0: [f64; N] = u.map(|u| -u * (u - 1.0) * (u - 2.0) * (1.0 / 6.0));
            let c1: [f64; N] = u.map(|u| (u * u - 1.0) * (u - 2.0) * 0.5);
            let c2: [f64; N] = u.map(|u| -u * (u + 1.0) * (u - 2.0) * 0.5);
            let c3: [f64; N] = u.map(|u| u * (u * u - 1.0) * (1.0 / 6.0));
            let mut sum = [[0.0; N]; 4];
            for (im, d) in t.images.iter().zip(&self.heights[slot]).filter(|_| IMAGES) {
                let r: [f64; N] = q.map(|q| ma(*d, *d, q).sqrt());
                let g: [f64; N] = r.map(|r| 1.0 / (4.0 * PI) / r);
                let v: [f64; N] = if mixed { std::array::from_fn(|i| -2.0 * g[i] * rho[i] / (r[i] + d)) } else { g };
                for i in 0..N {
                    sum[0][i] = ma(im.phi.re, g[i], sum[0][i]);
                    sum[1][i] = ma(im.phi.im, g[i], sum[1][i]);
                    sum[2][i] = ma(im.vec.re, v[i], sum[2][i]);
                    sum[3][i] = ma(im.vec.im, v[i], sum[3][i]);
                }
            }
            for (i, o) in out.iter_mut().enumerate() {
                let near = &t.rest[at[i] as usize - 1..at[i] as usize + 3];
                let v = |k: usize| [near[k][0].re, near[k][0].im, near[k][1].re, near[k][1].im];
                let (v0, v1, v2, v3) = (v(0), v(1), v(2), v(3));
                *o = std::array::from_fn(|k| ma(v0[k], c0[i], ma(v1[k], c1[i], ma(v2[k], c2[i], ma(v3[k], c3[i], sum[k][i])))));
            }
        }
    }

    #[cfg(test)]
    /// Full (Phi, vector) kernels.
    pub fn eval(&self, obs: usize, src: usize, rho: f64) -> [c64; 2] {
        let kind = self.pair(obs, src).1;
        let (mut zo, mut zs) = (self.levels[obs].z, self.levels[src].z);
        if kind != Pair::Mixed && obs > src {
            (zo, zs) = (zs, zo); // stored one way round
        }
        let mut v = self.rest(obs, src, rho);
        for i in self.images(obs, src) {
            let e = i.eval(rho, zo, zs, kind);
            v[0] += e[0];
            v[1] += e[1];
        }
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const PEC: Bound = Bound::Ground(c64::ZERO);
    fn at(z: f64) -> Level {
        Level { z, vertical: false }
    }
    fn up(z: f64) -> Level {
        Level { z, vertical: true }
    }
    fn e(r: f64) -> c64 {
        c64::new(r, 0.0)
    }
    /// e^{-jkR} / (4 pi R)
    fn wave(k: c64, rho: f64, d: f64) -> c64 {
        let r = rho.hypot(d);
        (c64::new(0.0, -1.0) * k * r).exp() / (4.0 * PI * r)
    }
    const RHOS: [f64; 7] = [0.01, 0.1, 0.5, 1.7, 6.0, 30.0, 95.0];

    #[test]
    fn homogeneous_space_over_ground_matches_image_theory() {
        // Uniform dielectric between z = 0 and 3 plus "air" of the same permittivity cannot be
        // expressed, so use air layers: every interface must vanish.
        let m = Media { layers: vec![(0.4, ONE), (0.7, ONE)], bottom: PEC, top: Bound::Open };
        let lv = [at(0.4), at(1.1), up(0.2), up(0.9)];
        for f in [1e8, 2.4e9, 1e10] {
            let g = Green::new(&m, &lv, f, 100.0);
            let k = e(2.0 * PI * f / C0 * 1e-3);
            for rho in RHOS {
                for i in 0..4 {
                    for j in 0..4 {
                        let (o, s) = (lv[i], lv[j]);
                        if !o.vertical && s.vertical {
                            continue;
                        }
                        let (d, im) = (wave(k, rho, o.z - s.z), wave(k, rho, o.z + s.z));
                        let [phi, v] = g.eval(i, j, rho);
                        let what = format!("f {f} rho {rho} {i}{j}");
                        // Near ground the two terms cancel; judge against the larger.
                        let tol = 1e-5 * d.norm();
                        assert!((phi - (d - im)).norm() < tol, "phi {what}: {phi} vs {}", d - im);
                        let want = match (o.vertical, s.vertical) { (false, false) => d - im, (true, true) => d + im, _ => c64::ZERO };
                        assert!((v - want).norm() < tol, "vec {what}: {v} vs {want}");
                    }
                }
            }
        }
    }

    #[test]
    fn grounded_slab_static_limit_matches_image_series() {
        // Charge on a grounded slab: image series with ratio (1-er)/(1+er).
        let (er, h) = (4.3, 1.0);
        let m = Media { layers: vec![(h, e(er))], bottom: PEC, top: Bound::Open };
        let g = Green::new(&m, &[at(h)], 1e5, 50.0);
        for rho in [0.05, 0.3, 1.0, 3.0, 9.0] {
            let k = (1.0 - er) / (1.0 + er);
            let mut s = 1.0 / rho;
            for n in 1..200 {
                s += (k.powi(n) - k.powi(n - 1)) / f64::hypot(rho, 2.0 * h * n as f64);
            }
            let (got, want) = (g.eval(0, 0, rho)[0], s / (2.0 * PI * (er + 1.0)));
            assert!((got - want).norm() < 2e-6 / (4.0 * PI * rho), "rho {rho}: {got} vs {want}");
        }
    }

    #[test]
    fn splitting_a_layer_changes_nothing() {
        let (a, b) = (c64::new(4.3, -0.08), c64::new(3.5, -0.07));
        let zs = Bound::Ground(c64::new(0.02, 0.02));
        let one = Media { layers: vec![(0.8, a), (0.2, b)], bottom: zs, top: Bound::Open };
        let two = Media { layers: vec![(0.3, a), (0.5, a), (0.15, b), (0.05, b)], bottom: zs, top: Bound::Open };
        let lv = [at(0.3), at(0.8), at(1.0), up(0.1), up(0.6), up(0.9)];
        let (g1, g2) = (Green::new(&one, &lv, 5e9, 100.0), Green::new(&two, &lv, 5e9, 100.0));
        for rho in RHOS {
            for i in 0..6 {
                for j in 0..6 {
                    if lv[i].vertical || !lv[j].vertical {
                        let (x, y) = (g1.eval(i, j, rho), g2.eval(i, j, rho));
                        let scale = 1.0 / (4.0 * PI * rho.hypot(lv[i].z - lv[j].z));
                        for k in 0..2 {
                            assert!((x[k] - y[k]).norm() < 2e-5 * scale, "{i}{j}[{k}] rho {rho}: {} vs {}", x[k], y[k]);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn near_and_far_paths_agree() {
        // Same quantity by two different contours.
        let m = Media { layers: vec![(0.2, c64::new(4.3, -0.08)), (1.1, c64::new(4.5, -0.09)), (0.02, e(3.5))], bottom: Bound::Open, top: Bound::Open };
        let lv = [at(0.0), at(0.2), at(1.3), up(0.1), up(0.7)];
        let split = |s| Green::with_sets(&m, &lv, 6e9, 60.0, &Green::image_sets(&m, &lv, &[0, 1, 2, 3, 4]), s);
        let (g1, g2) = (split(0.6), split(3.0));
        for rho in [0.9, 1.5, 2.5, 3.5] {
            for i in 0..5 {
                for j in 0..5 {
                    if lv[i].vertical || !lv[j].vertical {
                        let (x, y) = (g1.eval(i, j, rho), g2.eval(i, j, rho));
                        for k in 0..2 {
                            assert!((x[k] - y[k]).norm() < 2e-5 / (4.0 * PI * rho), "{i}{j}[{k}] rho {rho}: {} vs {}", x[k], y[k]);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn potentials_reproduce_the_electric_field() {
        // E_z straight from Maxwell's equations against the potential split, with the
        // derivatives of Phi taken numerically: this fixes every sign in Kzz and Kzr.
        let reg = Region {
            z: vec![0.0, 0.5, 1.3, f64::INFINITY],
            eps: vec![c64::new(4.3, -0.1), c64::new(2.5, -0.02), ONE],
            bottom: PEC,
            top: Bound::Open,
            omega: 2.0 * PI * 2e10,
        };
        let k02 = (reg.omega / C0 * 1e-3).powi(2);
        let d = 1e-4;
        for kr in [c64::new(0.3, 0.05), c64::new(2.0, 0.0), c64::new(1.0, -3.0)] {
            let (e, h) = (reg.lines(kr * kr, true), reg.lines(kr * kr, false));
            for (z, zs) in [(0.2, 0.4), (0.3, 0.1), (0.2, 0.9), (1.0, 0.25), (1.0, 0.7), (1.6, 0.3)] {
                let (n, m) = (reg.layer_of(z), reg.layer_of(zs));
                let (en, em) = (reg.eps[n], reg.eps[m]);
                let (_, ie, ive) = reg.line_green(&e, z, n, zs, m);
                let phi = |z: f64, zs: f64| reg.spectral(kr, &e, &h, z, zs, Pair::Sheet)[0];
                let dz = (phi(z + d, zs) - phi(z - d, zs)) / (2.0 * d);
                let dzz = (phi(z + d, zs + d) - phi(z + d, zs - d) - phi(z - d, zs + d) + phi(z - d, zs - d)) / (4.0 * d * d);
                let mixed = reg.spectral(kr, &e, &h, z, zs, Pair::Mixed)[1] * k02 - kr * dz;
                let barrel = reg.spectral(kr, &e, &h, z, zs, Pair::Barrel)[1] * k02 - dzz;
                let (wm, wb) = (kr * ie / en, kr * kr * ive / (en * em));
                assert!((mixed - wm).norm() < 1e-5 * wm.norm(), "Kzr {z} {zs} {kr}: {mixed} vs {wm}");
                assert!((barrel - wb).norm() < 1e-5 * wb.norm(), "Kzz {z} {zs} {kr}: {barrel} vs {wb}");
            }
        }
    }

    #[test]
    fn table_cost() {
        let m = Media { layers: vec![(0.2, c64::new(4.3, -0.08)), (1.1, c64::new(4.5, -0.09)), (0.2, c64::new(4.3, -0.08)), (0.02, e(3.5))], bottom: PEC, top: Bound::Open };
        let mut lv = vec![at(0.2), at(1.3), at(1.5)];
        lv.extend([0.03, 0.1, 0.17, 0.4, 0.75, 1.1, 1.33, 1.4, 1.47].map(up));
        let t = std::time::Instant::now();
        let g = Green::new(&m, &lv, 2.4e9, 80.0);
        println!("12 levels: {:?}, {} distances", t.elapsed(), g.grid.n);
    }

    /// Between two close planes only currents across the gap can send power away, by the one mode
    /// that fits: Im Kzz = -J0(k rho) / 4h exactly, and nothing in the other kernels.
    #[test]
    fn power_between_planes() {
        let (f, h) = (4e9, 3.0);
        let er = c64::new(3.0, 0.0);
        let media = Media { layers: vec![(1.0, er), (2.0, er)], bottom: Bound::Ground(c64::ZERO), top: Bound::Ground(c64::ZERO) };
        let l = |z: f64, vertical: bool| Level { z, vertical };
        let g = Green::new(&media, &[l(0.21, true), l(0.79, true), l(1.0, false)], f, 30.0);
        let k = 2.0 * PI * f / C0 * 1e-3 * 3f64.sqrt();
        for rho in [0.001, 0.1, 0.5, 2.0, 5.0, 10.0, 25.0] {
            let want = -j01(c64::new(k * rho, 0.0)).0.re / (4.0 * h);
            for (a, b, w) in [(0, 0, want), (0, 1, want), (0, 2, 0.0), (1, 2, 0.0), (2, 2, 0.0)] {
                let x = g.eval(a, b, rho);
                assert!(x[0].im.abs() < 1e-12 && (x[1].im - w).abs() < 1e-6, "{rho} {a} {b}: {x:?}, want {w}");
            }
        }
    }
}
