//! Frequency-dependent dielectric and conductor models.
use faer::c64;

pub const C0: f64 = 299_792_458.0;
pub const MU0: f64 = 4e-7 * std::f64::consts::PI;
pub const EPS0: f64 = 1.0 / (MU0 * C0 * C0);
pub const COPPER_SIGMA: f64 = 5.8e7;

/// Relative permittivity given at one frequency, extended causally to all others
/// with the wideband Debye (Djordjevic-Sarkar) model.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dielectric {
    pub er: f64,
    pub tand: f64,
    pub at_ghz: f64,
}

impl Dielectric {
    pub const AIR: Self = Self { er: 1.0, tand: 0.0, at_ghz: 1.0 };

    /// Complex relative permittivity, negative imaginary part = loss.
    pub fn eps(&self, f_hz: f64) -> c64 {
        if self.tand == 0.0 {
            return c64::new(self.er, 0.0);
        }
        const F1: f64 = 1e3;
        const F2: f64 = 1e12;
        // ln((F2 + jf) / (F1 + jf))
        let k = |f: f64| {
            let re = 0.5 * ((F2 * F2 + f * f) / (F1 * F1 + f * f)).ln();
            let im = (f / F2).atan() - (f / F1).atan();
            (re, im)
        };
        let (r0, i0) = k(self.at_ghz * 1e9);
        let d = -self.er * self.tand / i0;
        let (r, i) = k(f_hz);
        c64::new(self.er + d * (r - r0), d * i)
    }
}

pub fn skin_depth(f_hz: f64, sigma: f64) -> f64 {
    1.0 / (std::f64::consts::PI * f_hz * MU0 * sigma).sqrt()
}

/// Surface resistance in ohms per square, with Hammerstad's roughness factor (`rough` = RMS, metres).
pub fn surface_resistance(f_hz: f64, sigma: f64, rough: f64) -> f64 {
    let d = skin_depth(f_hz, sigma);
    let k = 1.0 + std::f64::consts::FRAC_2_PI * (1.4 * (rough / d).powi(2)).atan();
    k / (sigma * d)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn debye_matches_anchor_and_is_causal() {
        let d = Dielectric { er: 4.3, tand: 0.02, at_ghz: 1.0 };
        let e = d.eps(1e9);
        assert!((e.re - 4.3).abs() < 1e-12 && (-e.im / e.re - 0.02).abs() < 1e-12);
        assert!(d.eps(1e8).re > e.re && d.eps(1e10).re < e.re);
        assert!((-d.eps(1e10).im / d.eps(1e10).re - 0.02).abs() < 0.002);
    }
    #[test]
    fn copper_at_1ghz() {
        assert!((skin_depth(1e9, COPPER_SIGMA) - 2.09e-6).abs() < 0.01e-6);
        let rs = surface_resistance(1e9, COPPER_SIGMA, 0.0);
        assert!((rs - 8.25e-3).abs() < 0.02e-3);
        assert!((surface_resistance(1e12, COPPER_SIGMA, 1e-5) / surface_resistance(1e12, COPPER_SIGMA, 0.0) - 2.0).abs() < 0.01);
    }
}
