//! Cells close to each other: potentials of evenly charged polygons, at many points side by side,
//! and the points at which the rest of the kernels is sampled.
use crate::green::ln;
use crate::mesh::P3;

/// Points that are worked on at once.
pub const N: usize = 8;

pub struct Polygon {
    /// Unit normal, and one corner.
    up: P3,
    v: P3,
    edges: [Edge; 4],
    count: usize,
}

#[derive(Clone, Copy, Default)]
struct Edge {
    a: P3,
    /// Unit vectors along the edge and out of the polygon.
    s: P3,
    m: P3,
    len: f64,
}

fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

fn cross(a: P3, b: P3) -> P3 {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn unit(a: P3) -> (P3, f64) {
    let l = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    (a.map(|x| x / l), l)
}

impl Polygon {
    pub fn new(v: &[P3]) -> Self {
        let up = unit(cross(sub(v[1], v[0]), sub(v[2], v[0]))).0;
        let mut edges = [Edge::default(); 4];
        for (k, e) in edges[..v.len()].iter_mut().enumerate() {
            let (s, len) = unit(sub(v[(k + 1) % v.len()], v[k]));
            *e = Edge { a: v[k], s, m: cross(s, up), len };
        }
        Self { up, v: v[0], edges, count: v.len() }
    }

    /// Integrals over the polygon of 1/R and of (r' - p)/R, where p is the point `r` projected onto
    /// its plane. `r` and the result by coordinates.
    pub fn potentials(&self, r: &[[f64; N]; 3]) -> ([f64; N], [[f64; N]; 3]) {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma") {
            #[target_feature(enable = "avx2,fma")]
            unsafe fn wide(p: &Polygon, r: &[[f64; N]; 3]) -> ([f64; N], [[f64; N]; 3]) {
                p.sum::<true>(r)
            }
            // SAFETY: just checked.
            return unsafe { wide(self, r) };
        }
        self.sum::<{ cfg!(target_arch = "aarch64") }>(r)
    }

    /// FMA: whether the processor has fused multiply-add, which is slow without.
    #[inline(always)]
    fn sum<const FMA: bool>(&self, r: &[[f64; N]; 3]) -> ([f64; N], [[f64; N]; 3]) {
        let ma = |a: f64, b: f64, c: f64| if FMA { a.mul_add(b, c) } else { a * b + c };
        let dot = |a: &[[f64; N]; 3], b: P3| -> [f64; N] { std::array::from_fn(|i| ma(a[0][i], b[0], ma(a[1][i], b[1], a[2][i] * b[2]))) };
        let from = |v: P3| -> [[f64; N]; 3] { std::array::from_fn(|k| r[k].map(|x| v[k] - x)) };
        let d = dot(&from(self.v), self.up).map(f64::abs);
        // From the points to the corners, which two edges share.
        let mut corners = [([[0.0; N]; 3], [0.0; N]); 5];
        for (e, c) in self.edges[..self.count].iter().zip(&mut corners) {
            c.0 = from(e.a);
            for i in 0..N {
                c.1[i] = ma(c.0[0][i], c.0[0][i], ma(c.0[1][i], c.0[1][i], c.0[2][i] * c.0[2][i])).sqrt();
            }
        }
        corners[self.count] = corners[0];
        let (mut i0, mut i1) = ([0.0; N], [[0.0; N]; 3]);
        // The product of numbers whose angles are to be added.
        let (mut re, mut im) = ([1.0; N], [0.0; N]);
        for (e, c) in self.edges[..self.count].iter().zip(corners.windows(2)) {
            let (ra, rm, rp) = (&c[0].0, &c[0].1, &c[1].1);
            let (sm, p0) = (dot(ra, e.s), dot(ra, e.m));
            let (mut r02, mut q) = ([0.0; N], [0.0; N]);
            for i in 0..N {
                let sp = sm[i] + e.len;
                r02[i] = ma(p0[i], p0[i], d[i] * d[i]);
                // (R+ + s+)/(R- + s-) without cancellation.
                let (top, bottom) = (rp[i] + sp, rm[i] - sm[i]);
                let (a, b) = if sm[i] > 0.0 { (top, rm[i] + sm[i]) } else if sp < 0.0 { (bottom, rp[i] - sp) } else { (top * bottom, r02[i].max(1e-300)) };
                q[i] = a / b;
            }
            let f = ln::<FMA, N>(q);
            for i in 0..N {
                let sp = sm[i] + e.len;
                // Difference of the angles whose tangents are p0 s / (r0^2 + d R) at both ends.
                let (y1, x1) = (p0[i] * sp, ma(d[i], rp[i], r02[i]));
                let (y2, x2) = (p0[i] * sm[i], ma(d[i], rm[i], r02[i]));
                let (x, y) = (ma(x1, x2, y1 * y2), ma(y1, x2, -(y2 * x1)));
                (re[i], im[i]) = (ma(re[i], x, -(im[i] * y)), ma(re[i], y, im[i] * x));
                // On the line of the edge the logarithm may be endless, but it does not count.
                i0[i] += if p0[i].abs() > 1e-12 * e.len { p0[i] * f[i] } else { 0.0 };
                let v = if r02[i] > 0.0 { r02[i] * f[i] } else { 0.0 };
                let g = 0.5 * ma(sp, rp[i], ma(-sm[i], rm[i], v));
                for k in 0..3 {
                    i1[k][i] = ma(e.m[k], g, i1[k][i]);
                }
            }
        }
        // Together they are the solid angle of the polygon, from nothing to that of a half space.
        let t = angle::<FMA>(im, re);
        for i in 0..N {
            i0[i] -= d[i] * if t[i] < -1e-12 { t[i] + 2.0 * std::f64::consts::PI } else { t[i] };
        }
        (i0, i1)
    }
}

/// A quadrature point: weight, level of its tables, and position in `plane` coordinates.
#[derive(Clone, Copy)]
pub struct Spot {
    pub x: f64,
    pub y: f64,
    pub w: f64,
    pub level: usize,
    pub at: [f64; 2],
}

/// Sets of points that cells need, each kept once.
#[derive(Default)]
pub struct Spots {
    all: Vec<Spot>,
    sets: Vec<std::ops::Range<usize>>,
    known: std::collections::HashMap<(usize, [usize; 2]), u32>,
}

impl Spots {
    /// Number of the set for a cell with so many points along its sides.
    pub fn set(&mut self, cell: usize, counts: [usize; 2], make: impl FnOnce(&mut Vec<Spot>)) -> u32 {
        *self.known.entry((cell, counts)).or_insert_with(|| {
            let from = self.all.len();
            make(&mut self.all);
            self.sets.push(from..self.all.len());
            self.sets.len() as u32 - 1
        })
    }

    pub fn of(&self, set: u32) -> &[Spot] {
        &self.all[self.sets[set as usize].clone()]
    }
}

/// atan2, after Cephes, in a form for vectors.
#[allow(clippy::excessive_precision)]
#[inline(always)]
fn angle<const FMA: bool>(y: [f64; N], x: [f64; N]) -> [f64; N] {
    use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};
    const P: [f64; 5] = [-6.485021904942025371773e1, -1.228866684490136173410e2, -7.500855792314704667340e1, -1.615753718733365076637e1, -8.750608600031904122785e-1];
    const Q: [f64; 5] = [1.945506571482613964425e2, 4.853903996359136964868e2, 4.328810604912902668951e2, 1.650270098316988542046e2, 2.485846490142306297962e1];
    let ma = |a: f64, b: f64, c: f64| if FMA { a.mul_add(b, c) } else { a * b + c };
    let mut out = [0.0; N];
    for i in 0..N {
        let (ax, ay) = (x[i].abs(), y[i].abs());
        let (a, b) = if ax < ay { (ax, ay) } else { (ay, ax) };
        let (base, top, bottom) = if a > 0.66 * b { (FRAC_PI_4, a - b, a + b) } else { (0.0, a, b.max(1e-300)) };
        let t = top / bottom;
        let z = t * t;
        let p = z * ma(z, ma(z, ma(z, ma(z, P[4], P[3]), P[2]), P[1]), P[0]);
        let q = ma(z, ma(z, ma(z, ma(z, z + Q[4], Q[3]), Q[2]), Q[1]), Q[0]);
        let r = base + ma(t, p / q, t);
        let r = if ax < ay { FRAC_PI_2 - r } else { r };
        let r = if x[i] < 0.0 { PI - r } else { r };
        out[i] = if y[i] < 0.0 { -r } else { r };
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn angles_agree_with_the_system() {
        for k in 0..100_000usize {
            let t = k as f64 * 6.28318e-5 - std::f64::consts::PI;
            let r = 10f64.powi(k as i32 % 13 - 6);
            let (y, x) = (r * t.sin(), r * t.cos());
            let got = angle::<true>([y; N], [x; N])[k % N];
            assert!((got - y.atan2(x)).abs() < 5e-16 * (1.0 + got.abs()), "{y} {x}: {got}");
        }
        assert_eq!(angle::<false>([0.0; N], [0.0; N]), [0.0; N]);
    }

    /// The same, one point at a time, in plain words.
    fn slow(r: P3, v: &[P3]) -> (f64, P3) {
        let dot = |a: P3, b: P3| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
        let up = unit(cross(sub(v[1], v[0]), sub(v[2], v[0]))).0;
        let d = dot(sub(r, v[0]), up).abs();
        let (mut i0, mut i1) = (0.0, [0.0; 3]);
        for k in 0..v.len() {
            let (s, len) = unit(sub(v[(k + 1) % v.len()], v[k]));
            let m = cross(s, up);
            let ra = sub(v[k], r);
            let (sm, p0) = (dot(ra, s), dot(ra, m));
            let sp = sm + len;
            let r02 = p0 * p0 + d * d;
            let (rm, rp) = ((r02 + sm * sm).sqrt(), (r02 + sp * sp).sqrt());
            let f = if sm > 0.0 { ((rp + sp) / (rm + sm)).ln() } else if sp < 0.0 { ((rm - sm) / (rp - sp)).ln() } else { ((rp + sp) * (rm - sm) / r02.max(1e-300)).ln() };
            if p0.abs() > 1e-12 * len {
                i0 += p0 * f - d * ((p0 * sp).atan2(r02 + d * rp) - (p0 * sm).atan2(r02 + d * rm));
            }
            let g = 0.5 * (if r02 > 0.0 { r02 * f } else { 0.0 } + sp * rp - sm * rm);
            for i in 0..3 {
                i1[i] += m[i] * g;
            }
        }
        (i0, i1)
    }

    #[test]
    fn vectors_agree_with_single_points() {
        let shapes: [&[P3]; 3] = [
            &[[0.0, 0.0, 1.0], [2.6, 0.0, 1.0], [2.6, 0.1, 1.0], [0.0, 0.1, 1.0]],
            &[[0.3, -0.2, 0.0], [1.1, 0.4, 0.0], [0.2, 0.9, 0.0]],
            &[[1.0, 1.0, -0.5], [1.3, 1.4, -0.5], [1.3, 1.4, 0.7], [1.0, 1.0, 0.7]],
        ];
        for v in shapes {
            let polygon = Polygon::new(v);
            // Corners, points on edges and in line with them, inside, beside, above and far away.
            let mid = |a: P3, b: P3, t: f64| -> P3 { std::array::from_fn(|i| a[i] + t * (b[i] - a[i])) };
            let mut pts = vec![];
            for k in 0..v.len() {
                let (a, b, c) = (v[k], v[(k + 1) % v.len()], v[(k + 2) % v.len()]);
                for t in [0.0, 0.3, 1.0, 1.7, -2.0] {
                    let p = mid(a, b, t);
                    let q = mid(p, c, 0.4);
                    pts.extend([1e-3, 1e-7, 1e-10, 1e-13, -1e-9].map(|h| [q[0], q[1] + 0.6 * h, q[2] + 0.8 * h]));
                    pts.extend([p, q, mid(p, c, -0.1), [p[0] + 1e-9, p[1], p[2] + 0.01], [p[0] - 0.2, p[1] + 0.3, p[2] - 3.0], [p[0] + 90.0, p[1] - 40.0, p[2]]]);
                }
            }
            for p in pts.chunks(N) {
                let r = std::array::from_fn(|k| std::array::from_fn(|i| p[i % p.len()][k]));
                let (i0, i1) = polygon.potentials(&r);
                for (i, p) in p.iter().enumerate() {
                    let (j0, j1) = slow(*p, v);
                    let size = j0.abs() * (1.0 + p[0].abs());
                    assert!((i0[i] - j0).abs() < 1e-12 * (size + 1.0), "{p:?}: {} {j0}", i0[i]);
                    for k in 0..3 {
                        assert!((i1[k][i] - j1[k]).abs() < 1e-11 * (size + 1.0), "{p:?}: {} {}", i1[k][i], j1[k]);
                    }
                }
            }
        }
    }
}
