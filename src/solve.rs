//! Dense complex symmetric systems: factor in single precision without pivoting, then correct in
//! double. Half the work of LU and half the bytes. Where correcting stalls, the same factor speeds up
//! GMRES. Falls back to double, then to pivoted LU.
use faer::linalg::matmul::triangular::{BlockStructure, matmul as tri_matmul};
use faer::linalg::triangular_solve::{solve_lower_triangular_in_place, solve_upper_triangular_in_place};
use faer::linalg::solvers::Solve;
use faer::traits::ComplexField;
use faer::{Accum, Mat, MatMut, MatRef, Par, c32, c64};

pub trait Field: ComplexField + Copy {
    fn root(self) -> Self;
    fn from64(z: c64) -> Self;
    fn to64(self) -> c64;
}
impl Field for c64 {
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
    fn root(self) -> Self {
        self.sqrt()
    }
    fn from64(z: c64) -> Self {
        c32::new(z.re as f32, z.im as f32)
    }
    fn to64(self) -> c64 {
        c64::new(self.re as f64, self.im as f64)
    }
}

/// A = L L^T (no conjugation) in the lower triangle.
pub fn factor<T: Field + std::ops::Mul<Output = T> + std::ops::Sub<Output = T> + std::ops::Div<Output = T>>(mut a: MatMut<'_, T>, minus: T, par: Par) {
    let n = a.nrows();
    if n <= 48 {
        for j in 0..n {
            let mut d = a[(j, j)];
            for k in 0..j {
                d -= a[(j, k)] * a[(j, k)];
            }
            let d = d.root();
            a[(j, j)] = d;
            for k in 0..j {
                let f = a[(j, k)];
                for i in j + 1..n {
                    a[(i, j)] = a[(i, j)] - a[(i, k)] * f;
                }
            }
            for i in j + 1..n {
                a[(i, j)] /= d;
            }
        }
        return;
    }
    let (mut a11, _, mut a21, mut a22) = a.split_at_mut(n / 2, n / 2);
    factor(a11.as_mut(), minus, par);
    solve_lower_triangular_in_place(a11.as_ref(), a21.as_mut().transpose_mut(), par);
    tri_matmul(a22.as_mut(), BlockStructure::TriangularLower, Accum::Add, a21.as_ref(), BlockStructure::Rectangular, a21.as_ref().transpose(), BlockStructure::Rectangular, minus, par);
    factor(a22, minus, par);
}

/// L^-T L^-1 r.
fn substitute<T: Field>(l: MatRef<'_, T>, r: &Mat<c64>, par: Par) -> Mat<c64> {
    let mut y = Mat::<T>::from_fn(r.nrows(), r.ncols(), |i, j| T::from64(r[(i, j)]));
    solve_lower_triangular_in_place(l, y.as_mut(), par);
    solve_upper_triangular_in_place(l.transpose(), y.as_mut(), par);
    Mat::from_fn(r.nrows(), r.ncols(), |i, j| y[(i, j)].to64())
}

/// Factor here and refine; None if that stalls.
fn refined<T: Field + std::ops::Mul<Output = T> + std::ops::Sub<Output = T> + std::ops::Div<Output = T>>(a: &Mat<c64>, b: &Mat<c64>, minus: T, par: Par) -> Option<Mat<c64>> {
    let n = a.nrows();
    let mut l = Mat::<T>::zeros(n, n);
    par_columns(l.as_mut(), |j, col| {
        for (i, x) in col.iter_mut().enumerate().skip(j) {
            *x = T::from64(a[(i, j)]);
        }
    });
    factor(l.as_mut(), minus, par);
    corrected(a, b, &|r| substitute(l.as_ref(), r, par))
}

/// Refine until the residual is tiny, with `solve` for a rough inverse; None if it stalls.
fn corrected(a: &Mat<c64>, b: &Mat<c64>, solve: &dyn Fn(&Mat<c64>) -> Mat<c64>) -> Option<Mat<c64>> {
    let n = a.nrows();
    let size = b.norm_l2();
    let mut x = Mat::<c64>::zeros(n, b.ncols());
    let (mut r, mut last) = (b.clone(), f64::INFINITY);
    for _ in 0..12 {
        let left = r.norm_l2() / size;
        if left < 1e-11 {
            return Some(x);
        }
        if left.is_nan() || left > 0.3 * last {
            if left < 1e-9 {
                return Some(x);
            }
            // As good a start as any, unless it got worse.
            if left.is_nan() || left > 1.0 {
                x = Mat::zeros(n, b.ncols());
            }
            return krylov(a, b, x, solve);
        }
        last = left;
        // Scale so that single precision sees numbers near one.
        let mut dx = solve(&Mat::from_fn(n, r.ncols(), |i, j| r[(i, j)] / (left * size)));
        dx *= faer::Scale(c64::new(left * size, 0.0));
        x += dx;
        r = b - a * &x;
    }
    None
}

/// GMRES on every column at once, with `solve` as preconditioner; None if that is no good either.
fn krylov(a: &Mat<c64>, b: &Mat<c64>, mut x: Mat<c64>, solve: &dyn Fn(&Mat<c64>) -> Mat<c64>) -> Option<Mat<c64>> {
    const STEPS: usize = 25;
    let (n, p) = (b.nrows(), b.ncols());
    let size: Vec<f64> = (0..p).map(|c| b.col(c).norm_l2().max(1e-300)).collect();
    let dot = |a: &Mat<c64>, b: &Mat<c64>, c: usize| a.col(c).adjoint() * b.col(c);
    for _ in 0..3 {
        let r = b - a * &x;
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
            let mut w = a * &z[k];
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
    let r = b - a * &x;
    (0..p).all(|c| r.col(c).norm_l2() / size[c] < 1e-9).then_some(x)
}

/// Run over columns in parallel.
pub fn par_columns<T: Send>(m: MatMut<'_, T>, f: impl Fn(usize, &mut [T]) + Sync) {
    use rayon::prelude::*;
    let m = m.try_as_col_major_mut().expect("owned matrices are column major");
    m.par_col_iter_mut().enumerate().for_each(|(j, c)| f(j, c.as_slice_mut()));
}

/// Solve A X = B for complex symmetric A with a diagonal scaled to about one, factoring in single
/// precision, on a GPU if there is one and it pays. None if that is not enough.
pub fn single(a: &Mat<c64>, b: &Mat<c64>) -> Option<Mat<c64>> {
    let par = faer::get_global_parallelism();
    let device = crate::gpu::device().filter(|d| a.nrows() >= d.least());
    match device.and_then(|d| crate::gpu::factor(d, a, par)) {
        Some(mut l) => {
            let l = l.get();
            corrected(a, b, &|r| substitute(l, r, par))
        }
        None => refined(a, b, c32::new(-1.0, 0.0), par),
    }
}

/// The same in double precision, if need be with pivoting.
pub fn double(a: &Mat<c64>, b: &Mat<c64>) -> Mat<c64> {
    refined(a, b, c64::new(-1.0, 0.0), faer::get_global_parallelism()).unwrap_or_else(|| {
        a.partial_piv_lu().solve(b)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solves_symmetric_systems_of_any_quality() {
        for (n, small) in [(5, 1.0), (130, 1.0), (301, 1e-5), (301, 1e-9), (301, 0.0)] {
            let g = |i: usize, j: usize| c64::new(((i * 7 + j * 7 + i * j) as f64).sin(), (((i + 1) * (j + 1)) as f64).cos()) * 0.02;
            // `small` pulls one pivot towards zero, so that no factorization without pivoting works.
            let a = Mat::from_fn(n, n, |i, j| if i == j { c64::new(if i == 0 { small } else { 1.0 }, 0.3 * f64::from(u8::from(i != 0))) } else { g(i, j) });
            let b = Mat::from_fn(n, 2, |i, j| c64::new((i + j) as f64, 1.0));
            let x = single(&a, &b).unwrap_or_else(|| double(&a, &b));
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
            let x = refined(&a, &b, c32::new(-1.0, 0.0), Par::Seq).unwrap();
            let r = &b - &a * &x;
            assert!(r.norm_l2() < 1e-8 * b.norm_l2(), "{tiny} {}", r.norm_l2() / b.norm_l2());
        }
    }

    #[test]
    #[ignore]
    fn speed() {
        for n in [1000, 2500, 5000, 9000] {
            let a = Mat::from_fn(n, n, |i, j| if i == j { c64::new(1.0, 0.2) } else { c64::new(0.1, 0.05) * (-(i as f64 - j as f64).abs() * 0.05).exp() });
            let b = Mat::from_fn(n, 4, |i, j| c64::new((i + j) as f64, 1.0));
            let t = std::time::Instant::now();
            let x = single(&a, &b).unwrap();
            let t1 = t.elapsed();
            let t = std::time::Instant::now();
            let y = a.partial_piv_lu().solve(&b);
            println!("{n}: symmetric {t1:.0?}, LU {:.0?}, difference {:.1e}", t.elapsed(), (&x - &y).norm_l2() / y.norm_l2());
        }
    }
}
