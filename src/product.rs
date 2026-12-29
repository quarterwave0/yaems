//! A complex symmetric matrix scaled to a diagonal near one, and its product with a few vectors.
//! Large matrices come from memory more slowly than they are worked on, so only one half is read,
//! unless there are many vectors to work on.
use crate::solve::column;
use faer::{Mat, MatRef, c64};
use rayon::prelude::*;

/// D A D, where D makes its diagonal one in size.
pub struct Scaled<'a> {
    pub a: MatRef<'a, c64>,
    pub d: Vec<f64>,
}

/// Columns and rows of a piece that stays in the cache for all vectors.
const COLUMNS: usize = 32;
const ROWS: usize = 256;
/// Numbers side by side.
const N: usize = 4;

/// One vector: as it is, and with real and imaginary parts swapped.
struct Vector {
    x: Vec<f64>,
    swapped: Vec<f64>,
}

/// Sums of columns times the real and times the imaginary parts of a vector, and what comes from
/// the other half.
#[derive(Clone)]
struct Sum {
    re: Vec<f64>,
    im: Vec<f64>,
    y: Vec<c64>,
}

fn flat(z: &[c64]) -> &[f64] {
    // SAFETY: c64 is a pair of f64 in this order.
    unsafe { std::slice::from_raw_parts(z.as_ptr().cast(), 2 * z.len()) }
}

impl<'a> Scaled<'a> {
    pub fn new(a: MatRef<'a, c64>) -> Self {
        Self { a, d: (0..a.nrows()).map(|i| a[(i, i)].norm()).map(|d| if d > 0.0 { 1.0 / d.sqrt() } else { 1.0 }).collect() }
    }

    /// Column `j` from the diagonal down.
    pub fn below(&self, j: usize) -> impl Iterator<Item = c64> + '_ {
        column(self.a, j)[j..].iter().zip(&self.d[j..]).map(move |(a, d)| *a * (*d * self.d[j]))
    }

    /// D b.
    pub fn scale(&self, b: &Mat<c64>) -> Mat<c64> {
        Mat::from_fn(b.nrows(), b.ncols(), |i, j| b[(i, j)] * self.d[i])
    }

    pub fn times(&self, x: &Mat<c64>) -> Mat<c64> {
        let (n, p, threads) = (x.nrows(), x.ncols(), rayon::current_num_threads());
        // As measured on an M4 Pro.
        #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
        if let Some(b) = crate::apple::blas().filter(|_| n >= 64 && !(n >= 1200 && 4 * (p + 1) <= threads)) {
            let x = &self.scale(x);
            return self.scale(&if n < 1200 { b.times(self.a, x, false) } else { b.mirrored(self.a, x, threads.min(4)) });
        }
        // As measured on an i5-9600K, whose cores get less from memory.
        let few = if cfg!(target_arch = "aarch64") { 1 + threads / 4 } else { 8 };
        if n < 1500 || p > few { self.scale(&(self.a * self.scale(x))) } else { self.half(x) }
    }

    fn half(&self, x: &Mat<c64>) -> Mat<c64> {
        let (n, p) = (x.nrows(), x.ncols());
        let xs: Vec<Vector> = (0..p).map(|c| {
            let z: Vec<c64> = x.col_as_slice(c).iter().zip(&self.d).map(|(x, d)| *x * *d).collect();
            Vector { x: flat(&z).to_vec(), swapped: z.iter().flat_map(|z| [z.im, z.re]).collect() }
        }).collect();
        // Pieces of about the same area, two for each thread as some are slower.
        let blocks = n.div_ceil(COLUMNS);
        let parts = if n < 400 { 1 } else { (2 * rayon::current_num_threads()).min(blocks) };
        let edge = |k: usize| (blocks as f64 * (1.0 - (1.0 - k as f64 / parts as f64).sqrt())).round() as usize;
        let sums: Vec<(usize, Vec<Sum>)> = (0..parts).into_par_iter().map(|k| {
            let from = edge(k) * COLUMNS;
            let mut out = vec![Sum { re: vec![0.0; 2 * (n - from.min(n))], im: vec![0.0; 2 * (n - from.min(n))], y: vec![c64::ZERO; n - from.min(n)] }; p];
            for b in edge(k)..edge(k + 1) {
                self.block(b * COLUMNS..((b + 1) * COLUMNS).min(n), from, &xs, &mut out);
            }
            (from, out)
        }).collect();
        let mut y = Mat::<c64>::zeros(n, p);
        for (from, part) in &sums {
            for (c, s) in part.iter().enumerate() {
                for (i, y) in y.col_as_slice_mut(c).iter_mut().skip(*from).enumerate() {
                    *y += s.y[i] + c64::new(s.re[2 * i] - s.im[2 * i + 1], s.re[2 * i + 1] + s.im[2 * i]);
                }
            }
        }
        for c in 0..p {
            y.col_as_slice_mut(c).iter_mut().zip(&self.d).for_each(|(y, d)| *y *= *d);
        }
        y
    }

    /// Columns `cols` from the diagonal down, and as rows of the other half. Sums start at `from`.
    fn block(&self, cols: std::ops::Range<usize>, from: usize, xs: &[Vector], out: &mut [Sum]) {
        let n = self.a.nrows();
        for (v, s) in xs.iter().zip(&mut *out) {
            for j in cols.clone() {
                let a = &column(self.a, j)[..cols.end];
                let at = |i: usize| c64::new(v.x[2 * i], v.x[2 * i + 1]);
                let mut sum = a[j] * at(j);
                for i in j + 1..cols.end {
                    s.y[i - from] += a[i] * at(j);
                    sum += a[i] * at(i);
                }
                s.y[j - from] += sum;
            }
        }
        for start in (cols.end..n).step_by(ROWS) {
            let end = (start + ROWS).min(n);
            // Below a block that is not the last there are whole blocks of columns to the left.
            for j in cols.clone().step_by(4) {
                let a: [&[f64]; 4] = std::array::from_fn(|k| flat(&column(self.a, j + k)[start..end]));
                for (v, s) in xs.iter().zip(&mut *out) {
                    let part = 2 * (start - from)..2 * (end - from);
                    let by = std::array::from_fn(|k| [v.x[2 * (j + k)], v.x[2 * (j + k) + 1]]);
                    let sum = four(a, by, &v.x[2 * start..2 * end], &v.swapped[2 * start..2 * end], &mut s.re[part.clone()], &mut s.im[part]);
                    for (k, z) in sum.into_iter().enumerate() {
                        s.y[j + k - from] += z;
                    }
                }
            }
        }
    }
}

/// Four columns times four numbers `by`, added to `re` and `im`, and their products with `x`.
fn four(a: [&[f64]; 4], by: [[f64; 2]; 4], x: &[f64], swapped: &[f64], re: &mut [f64], im: &mut [f64]) -> [c64; 4] {
    // As many columns at a time as suits the processor.
    const K: usize = if cfg!(target_arch = "aarch64") { 2 } else { 4 };
    let mut sums = [[[0.0; N]; 2]; 4];
    for ((a, by), sums) in a.as_chunks::<K>().0.iter().zip(by.as_chunks().0).zip(sums.as_chunks_mut().0) {
        #[cfg(target_arch = "x86_64")]
        if std::arch::is_x86_feature_detected!("avx2") && std::arch::is_x86_feature_detected!("fma") {
            #[target_feature(enable = "avx2,fma")]
            #[inline(never)]
            unsafe fn wide(a: &[&[f64]; K], by: &[[f64; 2]; K], x: &[f64], swapped: &[f64], re: &mut [f64], im: &mut [f64], sums: &mut [[[f64; N]; 2]; K]) {
                lanes::<true, K>(a, by, x, swapped, re, im, sums);
            }
            // SAFETY: just checked.
            unsafe { wide(a, by, x, swapped, re, im, sums) };
            continue;
        }
        lanes::<{ cfg!(target_arch = "aarch64") }, K>(a, by, x, swapped, re, im, sums);
    }
    sums.map(|[p, q]| c64::new(p[0] - p[1] + p[2] - p[3], q[0] + q[1] + q[2] + q[3]))
}

/// Adds to `sums` lane by lane. What is done with those must stay out of here, as the compiler
/// would otherwise mix the lanes at every step, at half the speed.
/// FMA: whether the processor has fused multiply-add, which is slow without.
#[cfg_attr(target_arch = "x86_64", inline(always))]
#[cfg_attr(not(target_arch = "x86_64"), inline(never))]
fn lanes<const FMA: bool, const K: usize>(a: &[&[f64]; K], by: &[[f64; 2]; K], x: &[f64], swapped: &[f64], re: &mut [f64], im: &mut [f64], sums: &mut [[[f64; N]; 2]; K]) {
    let ma = |a: f64, b: f64, c: f64| if FMA { a.mul_add(b, c) } else { a * b + c };
    let len = x.len();
    let (a, by, mut t) = (a.map(|a| &a[..len]), *by, *sums);
    let (swapped, re, im) = (&swapped[..len], &mut re[..len], &mut im[..len]);
    let whole = len / N * N;
    for i in (0..whole).step_by(N) {
        let get = |s: &[f64]| -> [f64; N] { s[i..i + N].try_into().unwrap() };
        let (vx, vs, mut r, mut m) = (get(x), get(swapped), get(re), get(im));
        for k in 0..K {
            let v = get(a[k]);
            r = std::array::from_fn(|l| ma(v[l], by[k][0], r[l]));
            m = std::array::from_fn(|l| ma(v[l], by[k][1], m[l]));
            t[k][0] = std::array::from_fn(|l| ma(v[l], vx[l], t[k][0][l]));
            t[k][1] = std::array::from_fn(|l| ma(v[l], vs[l], t[k][1][l]));
        }
        re[i..i + N].copy_from_slice(&r);
        im[i..i + N].copy_from_slice(&m);
    }
    for i in whole..len {
        for k in 0..K {
            re[i] = ma(a[k][i], by[k][0], re[i]);
            im[i] = ma(a[k][i], by[k][1], im[i]);
            t[k][0][i % 2] = ma(a[k][i], x[i], t[k][0][i % 2]);
            t[k][1][i % 2] = ma(a[k][i], swapped[i], t[k][1][i % 2]);
        }
    }
    *sums = t;
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(n: usize) -> Mat<c64> {
        Mat::from_fn(n, n, |i, j| {
            let (i, j) = (i.max(j) as f64, i.min(j) as f64);
            c64::new((i * 1.3 + j).sin() + if i == j { 4.0 } else { 0.0 }, (i - 0.7 * j).cos())
        })
    }

    #[test]
    fn agrees_with_the_plain_product() {
        for n in [1, 2, 7, 31, 32, 33, 65, 290, 399, 400, 401, 1023, 1210] {
            let a = sample(n);
            let s = Scaled::new(a.as_ref());
            let full = Mat::from_fn(n, n, |i, j| a[(i, j)] * (s.d[i] * s.d[j]));
            for p in [1, 3, 9] {
                let x = Mat::from_fn(n, p, |i, j| c64::new((i + 3 * j) as f64 % 5.0 - 2.0, (i * (j + 1)) as f64 % 3.0));
                let (got, want) = (s.half(&x), &full * &x);
                assert!((s.times(&x) - &want).norm_l2() < 1e-13 * (n as f64) * (1.0 + x.norm_l2()), "{n} {p}");
                assert!((&got - &want).norm_l2() < 1e-13 * (n as f64) * (1.0 + x.norm_l2()), "{n} {p}");
            }
        }
    }
}
