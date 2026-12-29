//! Factors of complex symmetric matrices without pivoting, by halves. Nearly all of the work is in
//! products, which the library does fastest by far when both sides are stored by columns.
use crate::solve::Field;
use faer::linalg::matmul::matmul;
use faer::linalg::matmul::triangular::{BlockStructure, matmul as half_matmul};
use faer::linalg::triangular_solve::solve_lower_triangular_in_place;
use faer::{Accum, Mat, MatMut, MatRef, Par};

/// A = L L^T (no conjugation) in the lower triangle.
pub fn factor<T: Field>(mut a: MatMut<'_, T>, par: Par) {
    let n = a.nrows();
    if n <= 32 {
        // In a square of its own, where columns lie one after the other.
        let mut s = [[T::zero(); 32]; 32];
        for j in 0..n {
            for i in j..n {
                s[j][i] = a[(i, j)];
            }
        }
        for j in 0..n {
            let (done, rest) = s.split_at_mut(j);
            let col = &mut rest[0];
            for k in done.iter() {
                let f = k[j];
                for (x, k) in col[j..n].iter_mut().zip(&k[j..n]) {
                    *x -= *k * f;
                }
            }
            let d = col[j].root();
            col[j] = d;
            let r = T::one() / d;
            for x in &mut col[j + 1..n] {
                *x *= r;
            }
        }
        for j in 0..n {
            for i in j..n {
                a[(i, j)] = s[j][i];
            }
        }
        return;
    }
    let k = (n / 2).next_multiple_of(16);
    let (mut a11, _, mut a21, mut a22) = a.split_at_mut(k, k);
    factor(a11.as_mut(), par);
    // More pieces than threads, for those that are held up by something else.
    let pieces = if par.degree() > 1 { Par::rayon(2 * par.degree()) } else { Par::Seq };
    divide(a21.as_mut(), a11.as_ref(), pieces);
    subtract(a22.as_mut(), a21.as_ref(), pieces);
    factor(a22, par);
}

/// Two jobs side by side, each in its share of the pieces.
fn two(pieces: Par, a: impl FnOnce(Par) + Send, b: impl FnOnce(Par) + Send) {
    let of = |n: usize| if n > 1 { Par::rayon(n) } else { Par::Seq };
    let n = pieces.degree();
    if n > 1 {
        rayon::join(|| a(of(n.div_ceil(2))), || b(of(n / 2)));
    } else {
        a(pieces);
        b(pieces);
    }
}

/// Where to cut so that both sides of `two` get what they can do.
fn cut(len: usize, pieces: Par) -> usize {
    (len * pieces.degree().div_ceil(2) / pieces.degree()).next_multiple_of(16).min(len)
}

/// Too little work to be shared.
const LITTLE: usize = 1 << 17;

/// X of X L^T = A, in place of A.
fn divide<T: Field>(mut a: MatMut<'_, T>, l: MatRef<'_, T>, pieces: Par) {
    let (m, n) = (a.nrows(), a.ncols());
    if pieces.degree() > 1 && m * n * n > LITTLE && m > 64 {
        let (up, down) = a.split_at_row_mut(cut(m, pieces));
        return two(pieces, |p| divide(up, l, p), |p| divide(down, l, p));
    }
    if n > 16 {
        let k = (n / 2).next_multiple_of(16);
        let (mut left, mut right) = a.split_at_col_mut(k);
        divide(left.as_mut(), l.submatrix(0, 0, k, k), Par::Seq);
        product(right.as_mut(), left.as_ref(), l.submatrix(k, 0, n - k, k), Par::Seq);
        return divide(right, l.submatrix(k, k, n - k, n - k), Par::Seq);
    }
    if m < 2 * n {
        return solve_lower_triangular_in_place(l, a.transpose_mut(), Par::Seq);
    }
    // So narrow that a product with the inverse is faster, in pieces that stay in the cache.
    let mut inverse = Mat::<T>::identity(n, n);
    solve_lower_triangular_in_place(l, inverse.as_mut(), Par::Seq);
    let inverse = inverse.transpose().to_owned();
    for from in (0..m).step_by(512) {
        let mut x = a.as_mut().subrows_mut(from, 512.min(m - from));
        let old = x.as_ref().to_owned();
        matmul(x.as_mut(), Accum::Replace, old.as_ref(), inverse.as_ref(), T::one(), Par::Seq);
    }
}

/// C -= A A^T in the lower triangle.
fn subtract<T: Field>(c: MatMut<'_, T>, a: MatRef<'_, T>, pieces: Par) {
    let (n, minus) = (c.nrows(), T::zero() - T::one());
    if n <= 128 {
        return half_matmul(c, BlockStructure::TriangularLower, Accum::Add, a, BlockStructure::Rectangular, a.transpose(), BlockStructure::Rectangular, minus, Par::Seq);
    }
    let k = (n / 2).next_multiple_of(16);
    let (c11, _, c21, c22) = c.split_at_mut(k, k);
    let (up, down) = a.split_at_row(k);
    two(pieces, |p| product(c21, down, up, p), |p| two(p, |p| subtract(c11, up, p), |p| subtract(c22, down, p)));
}

/// C -= A B^T.
fn product<T: Field>(mut c: MatMut<'_, T>, a: MatRef<'_, T>, b: MatRef<'_, T>, pieces: Par) {
    const SIDE: usize = 384;
    let (m, n, k) = (c.nrows(), c.ncols(), a.ncols());
    if pieces.degree() > 1 && m * n * k > LITTLE {
        if m > n {
            let at = cut(m, pieces);
            let ((c1, c2), (a1, a2)) = (c.split_at_row_mut(at), a.split_at_row(at));
            return two(pieces, |p| product(c1, a1, b, p), |p| product(c2, a2, b, p));
        }
        let at = cut(n, pieces);
        let ((c1, c2), (b1, b2)) = (c.split_at_col_mut(at), b.split_at_row(at));
        return two(pieces, |p| product(c1, a, b1, p), |p| product(c2, a, b2, p));
    }
    let minus = T::zero() - T::one();
    if n * k <= 10_000 {
        return matmul(c, Accum::Add, a, b.transpose(), minus, Par::Seq);
    }
    // B^T by columns, a part at a time.
    let mut room = vec![T::zero(); SIDE.min(k) * SIDE.min(n)];
    for i in (0..k).step_by(SIDE) {
        for j in (0..n).step_by(SIDE) {
            let (high, wide) = (SIDE.min(k - i), SIDE.min(n - j));
            for (from, some) in room[..high * wide].chunks_mut(16 * high).enumerate() {
                for r in 0..high {
                    let row = &crate::solve::column(b, i + r)[j + 16 * from..];
                    some[r..].iter_mut().step_by(high).zip(row).for_each(|(x, y)| *x = *y);
                }
            }
            matmul(c.as_mut().subcols_mut(j, wide), Accum::Add, a.subcols(i, high), MatRef::from_column_major_slice(&room[..high * wide], high, wide), minus, Par::Seq);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use faer::{c32, c64};

    fn check<T: Field>(good: f64) {
        for n in [2, 31, 33, 100, 257, 700, 1030] {
            let a = Mat::from_fn(n, n, |i, j| {
                let (i, j) = (i.max(j) as f64, i.min(j) as f64);
                T::from64(if i == j { c64::new(3.0, 1.0) } else { c64::new((i * 1.3 + j).sin(), (i - 0.7 * j).cos()) * (1.0 / (1.0 + i - j)) })
            });
            for par in [Par::Seq, Par::rayon(3), Par::rayon(8)] {
                // Nothing above the diagonal may be read, neither here nor afterwards.
                let mut l = Mat::from_fn(n, n, |i, j| if i >= j { a[(i, j)] } else { T::from64(c64::new(f64::NAN, 0.0)) });
                factor(l.as_mut(), par);
                let mut x = Mat::<T>::identity(n, 2);
                T::substitute(l.as_ref(), x.as_mut(), par);
                let left = Mat::from_fn(n, n, |i, j| a[(i, j)].to64()) * Mat::from_fn(n, 2, |i, j| x[(i, j)].to64()) - Mat::<c64>::identity(n, 2);
                assert!(left.norm_l2() < good * n as f64, "{n}: {}", left.norm_l2());
                let l = Mat::from_fn(n, n, |i, j| if i >= j { l[(i, j)].to64() } else { c64::ZERO });
                let off = Mat::from_fn(n, n, |i, j| a[(i, j)].to64()) - &l * l.transpose();
                assert!(off.norm_l2() < good * n as f64, "{n}: {}", off.norm_l2());
            }
        }
    }

    #[test]
    fn makes_the_matrix_again() {
        check::<c32>(1e-6);
        check::<c64>(1e-14);
    }
}
