//! Factoring large matrices with the help of a GPU. The processor does the narrow panels, the
//! device the products, which are nearly all of the work.
//!
//! A backend implements `Device` and `Work`; the rest of the program does not know which one runs.
//! Everything is single precision, as some devices have nothing better. `solve` corrects that.
use faer::{Mat, MatMut, MatRef, Par, c32, c64};
use std::ops::Range;
use std::sync::OnceLock;

/// A processor that multiplies matrices faster than this one.
pub trait Device: Send + Sync {
    /// Systems smaller than this are quicker without it.
    fn least(&self) -> usize;
    /// Room for an n x n matrix to be factored in panels of `width`. None if there is not enough.
    fn begin(&self, n: usize, width: usize) -> Option<Box<dyn Work + '_>>;
    /// Give back memory kept for the next matrix.
    fn rest(&self);
}

/// One matrix in memory of the host, or copied there by `wait`.
pub trait Work {
    /// The matrix. Columns with a pending update must be left alone until waited for.
    fn host(&mut self) -> MatMut<'_, c32>;
    /// Take over a finished panel: columns `panel` below row `panel.end`. At most two are in use.
    fn panel(&mut self, panel: Range<usize>);
    /// Queue A -= P P^T (no conjugation) for the last panel P, in columns `cols` from row
    /// `cols.start` down. Queued work is done in order.
    fn update(&mut self, cols: Range<usize>);
    /// Start what is queued.
    fn submit(&mut self);
    /// Wait for everything that was submitted before the last `but` submissions. False if it failed.
    fn wait(&mut self, but: usize) -> bool;
}

/// The device to use, unless there is none, YAEMS_GPU is 0 or the call wants none.
pub fn device() -> Option<&'static dyn Device> {
    static DEVICE: OnceLock<Option<Box<dyn Device>>> = OnceLock::new();
    DEVICE.get_or_init(|| {
        if crate::compute::gpu_wanted() == Some(false) {
            return None;
        }
        #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
        return crate::metal::open();
        #[cfg(not(all(target_os = "macos", target_arch = "aarch64")))]
        None
    }).as_deref().filter(|_| crate::compute::gpu_allowed())
}

/// L of A = L L^T, wherever the device keeps it.
pub struct Factor<'a>(Box<dyn Work + 'a>);

impl Factor<'_> {
    pub fn get(&mut self) -> MatRef<'_, c32> {
        use faer::reborrow::IntoConst;
        self.0.host().into_const()
    }
}

/// Factor the lower triangle of `a`; None if the device gives up.
pub fn factor<'a>(device: &'a dyn Device, a: &Mat<c64>, par: Par) -> Option<Factor<'a>> {
    use faer::linalg::triangular_solve::solve_lower_triangular_in_place;
    let n = a.nrows();
    let width = if n < 6000 { 256 } else { 512 };
    let mut w = device.begin(n, width)?;
    crate::solve::par_columns(w.host(), |j, col| {
        for (x, z) in col.iter_mut().zip(a.col_as_slice(j)).skip(j) {
            *x = c32::new(z.re as f32, z.im as f32);
        }
    });
    let mut at = 0;
    while at < n {
        let end = (at + width).min(n);
        {
            let all = w.host();
            let (mut top, mut low) = all.submatrix_mut(at, at, n - at, end - at).split_at_row_mut(end - at);
            crate::solve::factor(top.as_mut(), c32::new(-1.0, 0.0), par);
            solve_lower_triangular_in_place(top.as_ref(), low.as_mut().transpose_mut(), par);
        }
        if end < n {
            w.panel(at..end);
            // The next panel first, so that work on it can go on beside the rest.
            let next = (end + width).min(n);
            w.update(end..next);
            w.submit();
            // Strips waste some work above the diagonal, but too many of them are slow.
            let strip = ((n - next) / 6).max(width);
            let mut from = next;
            while from < n {
                let to = if n - from < 2 * strip { n } else { from + strip };
                w.update(from..to);
                from = to;
            }
            // Nothing is left to go on beside once the next panel is the last.
            if next < n {
                w.submit();
            }
            if !w.wait(usize::from(next < n)) {
                return None;
            }
        }
        at = end;
    }
    w.wait(0).then_some(Factor(w))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample(n: usize) -> Mat<c64> {
        Mat::from_fn(n, n, |i, j| if i == j { c64::new(1.0, 0.2) } else { c64::new(0.1, 0.05) * (-(i as f64 - j as f64).abs() * 0.05).exp() })
    }

    /// Every size of last panel, and the same factor as without a device.
    #[test]
    fn device_agrees_with_processor() {
        let Some(d) = device() else { return };
        for n in [100, 256, 257, 700, 1300] {
            let a = sample(n);
            let mut f = factor(d, &a, Par::rayon(0)).unwrap();
            let mut l = Mat::<c32>::from_fn(n, n, |i, j| c32::new(a[(i, j)].re as f32, a[(i, j)].im as f32));
            crate::solve::factor(l.as_mut(), c32::new(-1.0, 0.0), Par::Seq);
            let g = f.get();
            let off = (0..n).flat_map(|j| (j..n).map(move |i| (i, j))).map(|(i, j)| (g[(i, j)] - l[(i, j)]).norm()).fold(0.0, f32::max);
            assert!(off < 1e-5, "{n}: {off}");
        }
    }

    #[test]
    #[ignore]
    fn speed() {
        let d = device().expect("a GPU");
        for n in [1500, 2500, 4000, 6500, 9600, 15700] {
            let a = sample(n);
            let mut best = [f64::MAX; 2];
            for _ in 0..3 {
                let t = std::time::Instant::now();
                drop(factor(d, &a, faer::get_global_parallelism()).unwrap());
                best[0] = best[0].min(t.elapsed().as_secs_f64());
                let t = std::time::Instant::now();
                let mut l = Mat::<c32>::zeros(n, n);
                crate::solve::par_columns(l.as_mut(), |j, col| for i in j..n { col[i] = c32::new(a[(i, j)].re as f32, a[(i, j)].im as f32) });
                crate::solve::factor(l.as_mut(), c32::new(-1.0, 0.0), faer::get_global_parallelism());
                best[1] = best[1].min(t.elapsed().as_secs_f64());
            }
            println!("{n}: device {:.0} ms, processor {:.0} ms", best[0] * 1e3, best[1] * 1e3);
        }
    }
}
