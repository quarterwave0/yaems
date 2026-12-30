//! Dense complex symmetric systems: factor in single precision without pivoting, then correct in
//! double. Half the work of LU and half the bytes. Where correcting stalls, the same factor speeds up
//! GMRES. Falls back to double, then to pivoted LU.
use faer::linalg::triangular_solve::{solve_lower_triangular_in_place, solve_upper_triangular_in_place};
use faer::traits::ComplexField;
use crate::factor::factor;
use crate::product::Scaled;
use crate::spare::Spare;
use faer::{Mat, MatMut, MatRef, Par, c32, c64};

pub trait Field: ComplexField + Copy + std::ops::Mul<Output = Self> + std::ops::Sub<Output = Self> + std::ops::Div<Output = Self> {
    fn zero() -> Self;
    fn one() -> Self;
    fn root(self) -> Self;
    fn from64(z: c64) -> Self;
    fn to64(self) -> c64;
    /// `factor` in a way that suits the processor better, if there is one.
    fn quick(_a: MatMut<'_, Self>, _par: Par) -> bool {
        false
    }
    /// L^-T L^-1 y in place of `y`.
    fn substitute(l: MatRef<'_, Self>, mut y: MatMut<'_, Self>, par: Par) {
        solve_lower_triangular_in_place(l, y.as_mut(), par);
        solve_upper_triangular_in_place(l.transpose(), y, par);
    }
}
impl Field for c64 {
    fn zero() -> Self {
        c64::ZERO
    }
    fn one() -> Self {
        c64::ONE
    }
    fn root(self) -> Self {
        self.sqrt()
    }
    fn from64(z: c64) -> Self {
        z
    }
    fn to64(self) -> c64 {
        self
    }
}
impl Field for c32 {
    fn zero() -> Self {
        c32::ZERO
    }
    fn one() -> Self {
        c32::ONE
    }
    fn root(self) -> Self {
        self.sqrt()
    }
    fn from64(z: c64) -> Self {
        c32::new(z.re as f32, z.im as f32)
    }
    fn to64(self) -> c64 {
        c64::new(self.re as f64, self.im as f64)
    }
    #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
    fn quick(a: MatMut<'_, Self>, par: Par) -> bool {
        // Even on many threads it is mostly one that works.
        a.nrows() >= 100 && crate::apple::blas().map(|b| b.factor(a, par.degree() >= 4)).is_some()
    }
    #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
    fn substitute(l: MatRef<'_, Self>, mut y: MatMut<'_, Self>, par: Par) {
        if let Some(b) = crate::apple::blas().filter(|_| l.nrows() >= 600) {
            return b.substitute(l, y);
        }
        solve_lower_triangular_in_place(l, y.as_mut(), par);
        solve_upper_triangular_in_place(l.transpose(), y, par);
    }
}

/// The first columns of a factor: L of the square at the top, and what it leaves below.
#[cfg(all(target_os = "macos", target_arch = "aarch64"))]
pub fn panel(a: MatMut<'_, c32>, par: Par) {
    if let Some(b) = crate::apple::blas() {
        return b.columns(a, par.degree() >= 4);
    }
    let n = a.ncols();
    let (mut top, mut low) = a.split_at_row_mut(n);
    factor(top.as_mut(), par);
    solve_lower_triangular_in_place(top.as_ref(), low.as_mut().transpose_mut(), par);
}

/// What `f` makes of `r` in place, in the precision of T.
fn converted<T: Field>(r: &Mat<c64>, f: impl FnOnce(MatMut<'_, T>)) -> Mat<c64> {
    let mut y = Mat::<T>::from_fn(r.nrows(), r.ncols(), |i, j| T::from64(r[(i, j)]));
    f(y.as_mut());
    Mat::from_fn(r.nrows(), r.ncols(), |i, j| y[(i, j)].to64())
}

/// Factor here and refine; None if that stalls.
fn refined<T: Field>(a: &Scaled, b: &Mat<c64>, par: Par, spare: &Spare) -> Option<Mat<c64>> {
    let n = b.nrows();
    let mut l = spare.matrix::<T>(n, n);
    par_columns(l.as_mut(), |j, col| {
        let (above, below) = col.split_at_mut(j);
        above.fill(T::zero());
        below.iter_mut().zip(a.below(j)).for_each(|(x, z)| *x = T::from64(z));
    });
    if !T::quick(l.as_mut(), par) {
        factor(l.as_mut(), par);
    }
    corrected(a, b, &|r| converted(r, |y| T::substitute(l.as_ref(), y, par)))
}

/// Refine until the residual is tiny, with `solve` for a rough inverse; None if it stalls.
fn corrected(a: &Scaled, b: &Mat<c64>, solve: &dyn Fn(&Mat<c64>) -> Mat<c64>) -> Option<Mat<c64>> {
    let n = b.nrows();
    let size = b.norm_l2();
    let mut x = Mat::<c64>::zeros(n, b.ncols());
    let (mut r, mut last) = (b.clone(), f64::INFINITY);
    loop {
        let left = r.norm_l2() / size;
        if left < 1e-11 {
            return Some(x);
        }
        // Where more than a few rounds like the last one are missing, a search among all of them
        // is quicker and more certain.
        let gain = left / last;
        if left.is_nan() || gain > 0.3 || gain > 0.0 && left * gain.powi(4) > 1e-11 {
            if left < 1e-9 {
                return Some(x);
            }
            // As good a start as any, unless it got worse.
            if left.is_nan() || left > 1.0 {
                x = Mat::zeros(n, b.ncols());
            }
            return krylov(a, b, x, solve);
        }
        // Every round gains about as much, so the last one need not be checked if it goes far beyond.
        let sure = last.is_finite() && left * (left / last) < 1e-12;
        last = left;
        // Scale so that single precision sees numbers near one.
        let mut dx = solve(&Mat::from_fn(n, r.ncols(), |i, j| r[(i, j)] / (left * size)));
        dx *= faer::Scale(c64::new(left * size, 0.0));
        x += dx;
        if sure {
            return Some(x);
        }
        r = b - a.times(&x);
    }
}

/// GMRES on every column at once, with `solve` as preconditioner; None if that is no good either.
fn krylov(a: &Scaled, b: &Mat<c64>, mut x: Mat<c64>, solve: &dyn Fn(&Mat<c64>) -> Mat<c64>) -> Option<Mat<c64>> {
    const STEPS: usize = 25;
    let (n, p) = (b.nrows(), b.ncols());
    let size: Vec<f64> = (0..p).map(|c| b.col(c).norm_l2().max(1e-300)).collect();
    let dot = |a: &Mat<c64>, b: &Mat<c64>, c: usize| a.col(c).adjoint() * b.col(c);
    for _ in 0..3 {
        let r = b - a.times(&x);
        let start: Vec<f64> = (0..p).map(|c| r.col(c).norm_l2()).collect();
        let off = |c: usize, left: f64| left / size[c];
        if start.iter().enumerate().all(|(c, l)| off(c, *l) < 1e-10) {
            return Some(x);
        }
        let mut v = vec![Mat::from_fn(n, p, |i, c| r[(i, c)] / start[c].max(1e-300))];
        let mut z: Vec<Mat<c64>> = vec![];
        // Per column: the triangle left of the Hessenberg matrix, its rotations, and the residual.
        let mut tri: Vec<Vec<Vec<c64>>> = vec![vec![]; p];
        let mut turn: Vec<Vec<(f64, c64)>> = vec![vec![]; p];
        let mut g: Vec<Vec<c64>> = start.iter().map(|s| vec![c64::new(*s, 0.0)]).collect();
        for k in 0..STEPS {
            z.push(solve(&v[k]));
            let mut w = a.times(&z[k]);
            for c in 0..p {
                let mut h = vec![c64::ZERO; k + 1];
                // Twice, as once is not enough for matrices this close to singular.
                for (j, u) in v.iter().enumerate().chain(v.iter().enumerate()) {
                    let d = dot(u, &w, c);
                    h[j] += d;
                    for i in 0..n {
                        w[(i, c)] -= d * u[(i, c)];
                    }
                }
                let next = w.col(c).norm_l2();
                for i in 0..n {
                    w[(i, c)] /= next.max(1e-300);
                }
                for (j, (cs, sn)) in turn[c].iter().enumerate() {
                    let (s, t) = (h[j], h[j + 1]);
                    h[j] = s * *cs + *sn * t;
                    h[j + 1] = t * *cs - sn.conj() * s;
                }
                let len = h[k].norm().hypot(next).max(1e-300);
                let one = if h[k].norm() > 0.0 { h[k] / h[k].norm() } else { c64::ONE };
                let (cs, sn) = (h[k].norm() / len, one * (next / len));
                h[k] = one * len;
                turn[c].push((cs, sn));
                tri[c].push(h);
                let last = g[c][k];
                g[c][k] = last * cs;
                g[c].push(-sn.conj() * last);
            }
            v.push(w);
            let worst = (0..p).map(|c| off(c, g[c][k + 1].norm())).fold(0.0, |a, b| if b.is_nan() { f64::NAN } else { f64::max(a, b) });
            if worst.is_nan() {
                return None;
            }
            // Slow going means that the factor is of little use.
            if k == 3 && worst > 1e-3 || k == 9 && worst > 1e-6 {
                return None;
            }
            if worst < 1e-11 {
                break;
            }
        }
        for c in 0..p {
            let k = z.len();
            let mut y = g[c][..k].to_vec();
            for i in (0..k).rev() {
                for j in i + 1..k {
                    let d = tri[c][j][i] * y[j];
                    y[i] -= d;
                }
                y[i] /= tri[c][i][i];
            }
            for (z, y) in z.iter().zip(y) {
                for i in 0..n {
                    x[(i, c)] += y * z[(i, c)];
                }
            }
        }
    }
    let r = b - a.times(&x);
    (0..p).all(|c| r.col(c).norm_l2() / size[c] < 1e-9).then_some(x)
}

/// Column `j` of a matrix stored by columns.
pub fn column<T>(a: MatRef<'_, T>, j: usize) -> &[T] {
    a.try_as_col_major().expect("matrices are stored by columns").col(j).as_slice()
}

/// Run over columns in parallel.
pub fn par_columns<T: Send>(m: MatMut<'_, T>, f: impl Fn(usize, &mut [T]) + Sync) {
    use rayon::prelude::*;
    let m = m.try_as_col_major_mut().expect("owned matrices are column major");
    m.par_col_iter_mut().enumerate().for_each(|(j, c)| f(j, c.as_slice_mut()));
}

/// Solve A X = B for complex symmetric A, scaled to a diagonal of about one, factoring in single
/// precision, on a GPU if there is one and it pays. None if that is not enough.
pub fn single(a: MatRef<'_, c64>, b: &Mat<c64>, spare: &Spare) -> Option<Mat<c64>> {
    let par = faer::get_global_parallelism();
    let device = crate::gpu::device_for(a.nrows());
    let a = &Scaled::new(a);
    let b = &a.scale(b);
    let on_device = device.and_then(|d| {
        let l = std::cell::RefCell::new(d.factor(a, par)?);
        let good = std::cell::Cell::new(true);
        let x = corrected(a, b, &|r| converted(r, |y| good.set(good.get() && l.borrow_mut().substitute(y, par))));
        good.get().then_some(x)
    });
    // Only where the device failed, as here it would come out the same.
    let x = on_device.unwrap_or_else(|| refined::<c32>(a, b, par, spare));
    // What follows takes twice as much.
    if let (None, Some(d)) = (&x, device) {
        d.rest();
    }
    x.map(|x| a.scale(&x))
}

/// The same in double precision, by pivoted LU where that does not help either.
pub fn double(a: MatRef<'_, c64>, b: &Mat<c64>, spare: &Spare) -> Mat<c64> {
    let a = &Scaled::new(a);
    let b = &a.scale(b);
    a.scale(&refined::<c64>(a, b, faer::get_global_parallelism(), spare).unwrap_or_else(|| {
        spare.clear();
        pivoted(Mat::from_fn(b.nrows(), b.nrows(), |i, j| a.a[(i, j)] * (a.d[i] * a.d[j])), b)
    }))
}

/// A^-1 B in the memory of A, where the library's own would take three times that.
fn pivoted(mut a: Mat<c64>, b: &Mat<c64>) -> Mat<c64> {
    use faer::dyn_stack::{MemBuffer, MemStack};
    use faer::linalg::lu::partial_pivoting::{factor, solve};
    let (n, par, mut x) = (a.nrows(), faer::get_global_parallelism(), b.clone());
    let need = factor::lu_in_place_scratch::<usize, c64>(n, n, par, Default::default()).or(solve::solve_in_place_scratch::<usize, c64>(n, x.ncols(), par));
    let mut room = MemBuffer::new(need);
    let (mut to, mut from) = (vec![0usize; n], vec![0usize; n]);
    let rows = factor::lu_in_place(a.as_mut(), &mut to, &mut from, par, MemStack::new(&mut room), Default::default()).1;
    solve::solve_in_place(a.as_ref(), a.as_ref(), rows, x.as_mut(), par, MemStack::new(&mut room));
    x
}

#[cfg(test)]
mod tests {
    use super::*;
    use faer::linalg::solvers::Solve;

    fn triangle(n: usize) -> Mat<c32> {
        Mat::from_fn(n, n, |i, j| c32::new((i as f32 * 1.3 + j as f32).sin(), (i as f32 - 0.7 * j as f32).cos()) * if i == j { 1.0 } else { 0.5 / n as f32 })
    }

    fn library(l: MatRef<'_, c32>, mut y: MatMut<'_, c32>) {
        solve_lower_triangular_in_place(l, y.as_mut(), faer::get_global_parallelism());
        solve_upper_triangular_in_place(l.transpose(), y, faer::get_global_parallelism());
    }

    #[test]
    fn pivots_as_the_library_does() {
        for n in [1, 2, 33, 300] {
            // Nothing on the diagonal, so that it does not go without.
            let a = Mat::from_fn(n, n, |i, j| if i == j && n > 1 { c64::ZERO } else { c64::new((i as f64 * 1.3 + j as f64).sin(), (i as f64 - 0.7 * j as f64).cos()) + if i + j + 1 == n { c64::new(5.0, 0.0) } else { c64::ZERO } });
            let b = Mat::from_fn(n, 3, |i, j| c64::new((i + j) as f64, 1.0));
            let off = (pivoted(a.clone(), &b) - a.partial_piv_lu().solve(&b)).norm_l2() / b.norm_l2();
            assert!(off < 1e-10, "{n}: {off}");
        }
    }

    #[test]
    fn substitutes_as_the_library_does() {
        for n in [1, 100, 600, 768, 769, 1025, 1100] {
            for p in [1, 3] {
                let (l, r) = (triangle(n), Mat::from_fn(n, p, |i, j| c32::new((i + 3 * j) as f32 % 5.0 - 2.0, (i * (j + 1)) as f32 % 3.0)));
                let (mut one, mut two) = (r.clone(), r);
                <c32 as Field>::substitute(l.as_ref(), one.as_mut(), Par::Seq);
                library(l.as_ref(), two.as_mut());
                let off = (&one - &two).norm_l2() / two.norm_l2();
                assert!(off < 3e-6, "{n} {p}: {off}");
            }
        }
    }

    #[test]
    fn solves_symmetric_systems_of_any_quality() {
        for (n, small) in [(5, 1.0), (130, 1.0), (301, 1e-5), (301, 1e-9), (301, 0.0)] {
            let g = |i: usize, j: usize| c64::new(((i * 7 + j * 7 + i * j) as f64).sin(), (((i + 1) * (j + 1)) as f64).cos()) * 0.02;
            // `small` pulls one pivot towards zero, so that no factorization without pivoting works.
            let a = Mat::from_fn(n, n, |i, j| if i == j { c64::new(if i == 0 { small } else { 1.0 }, 0.3 * f64::from(u8::from(i != 0))) } else { g(i, j) });
            let b = Mat::from_fn(n, 2, |i, j| c64::new((i + j) as f64, 1.0));
            let x = { let s = Spare::default(); single(a.as_ref(), &b, &s).unwrap_or_else(|| double(a.as_ref(), &b, &s)) };
            let r = &b - &a * &x;
            assert!(r.norm_l2() < 1e-8 * b.norm_l2(), "{n} {small} {}", r.norm_l2() / b.norm_l2());
        }
    }

    /// Too close to singular for single precision alone, as boards are at low frequency.
    #[test]
    fn krylov_rescues_a_poor_factor() {
        for tiny in [1e-6, 1e-7, 1e-8] {
            // Large values with a common null space, small ones without.
            let n = 200;
            let a = Mat::from_fn(n, n, |i, j| {
                let one = match i.abs_diff(j) { 0 => c64::new(1.0, 0.0), 1 => c64::new(-0.5, 0.0), 199 => c64::new(-0.5, 0.0), _ => c64::ZERO };
                one + c64::new(tiny * (-0.1 * i.abs_diff(j) as f64).exp(), 0.1 * tiny)
            });
            let b = Mat::from_fn(n, 3, |i, j| c64::new(((i + 3) * (j + 1)) as f64 % 7.0, 1.0));
            let x = refined::<c32>(&Scaled { a: a.as_ref(), d: vec![1.0; n] }, &b, Par::Seq, &Spare::default()).unwrap();
            let r = &b - &a * &x;
            assert!(r.norm_l2() < 1e-8 * b.norm_l2(), "{tiny} {}", r.norm_l2() / b.norm_l2());
        }
    }
}
