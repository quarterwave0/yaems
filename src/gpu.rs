//! Factoring large matrices on a GPU.
//!
//! A backend implements `Device` and `Factor`; the rest of the program does not know which one runs.
//! Everything is single precision, as some devices have nothing better. `solve` corrects that.
use crate::product::Scaled;
use faer::{MatMut, Par, c32};
use std::sync::OnceLock;

/// A processor that multiplies matrices faster than this one.
pub trait Device: Send + Sync {
    /// Whether it has room for so many unknowns and is quicker, as things are now.
    fn suits(&self, unknowns: usize) -> bool;
    /// L of A = L L^T (no conjugation) from the lower triangle; None if the device gives up.
    fn factor<'a>(&'a self, a: &Scaled, par: Par) -> Option<Box<dyn Factor + 'a>>;
    /// Give back memory kept for the next matrix.
    fn rest(&self);
}

/// L, wherever the device keeps it.
pub trait Factor {
    /// L^-T L^-1 y in place of `y`. False if the device failed.
    fn substitute(&mut self, y: MatMut<'_, c32>, par: Par) -> bool;
}

static DEVICE: OnceLock<Option<Box<dyn Device>>> = OnceLock::new();

/// Starting a device can take a quarter of a second, more than it saves on systems smaller than
/// this. They use one that already runs.
pub const START: usize = 1600;

/// The device to use for so many unknowns, if that is quicker.
pub fn device_for(unknowns: usize) -> Option<&'static dyn Device> {
    if unknowns < START && DEVICE.get().is_none() { None } else { device().filter(|d| d.suits(unknowns)) }
}

/// Gives back what the device keeps for the next matrix, once dropped.
pub struct Rest;

impl Drop for Rest {
    fn drop(&mut self) {
        if let Some(Some(d)) = DEVICE.get() {
            d.rest();
        }
    }
}

/// The device to use, unless there is none, YAEMS_GPU is 0 or the call wants none.
pub fn device() -> Option<&'static dyn Device> {
    DEVICE.get_or_init(|| {
        if crate::compute::gpu_wanted() == Some(false) {
            return None;
        }
        #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
        return crate::metal::open();
        #[cfg(any(target_os = "linux", windows))]
        return crate::cuda::open();
        #[allow(unreachable_code)]
        None
    }).as_deref().filter(|_| crate::compute::gpu_allowed())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::solve::Field;
    use faer::{Mat, c64};

    fn sample(n: usize) -> Mat<c64> {
        Mat::from_fn(n, n, |i, j| if i == j { c64::new(1.0, 0.2) } else { c64::new(0.1, 0.05) / (1.0 + (i as f64 - j as f64).abs()) })
    }

    fn single(a: &Mat<c64>) -> Mat<c32> {
        Mat::from_fn(a.nrows(), a.nrows(), |i, j| c32::new(a[(i, j)].re as f32, a[(i, j)].im as f32))
    }

    /// Every size of last panel, and the same answer as without a device.
    #[test]
    fn device_agrees_with_processor() {
        let Some(d) = device() else { return };
        for n in [100, 256, 257, 511, 700, 1300] {
            let a = sample(n);
            let mut l = single(&a);
            crate::factor::factor(l.as_mut(), Par::Seq);
            let mut f = d.factor(&Scaled { a: a.as_ref(), d: vec![1.0; n] }, Par::rayon(0)).unwrap();
            for p in [1, 4, 6] {
                let mut y = Mat::from_fn(n, p, |i, j| c32::new((i + 3 * j) as f32 % 5.0 - 2.0, (i * (j + 1)) as f32 % 3.0));
                let mut want = y.clone();
                assert!(f.substitute(y.as_mut(), Par::Seq));
                c32::substitute(l.as_ref(), want.as_mut(), Par::Seq);
                let off = (&y - &want).norm_l2() / want.norm_l2();
                assert!(off < 1e-5, "{n} x {p}: {off}");
            }
        }
    }
}
