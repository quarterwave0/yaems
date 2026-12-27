//! Bessel functions of orders 0 and 1 for complex argument with Re z >= 0, to about 1e-10.
use faer::c64;
use std::f64::consts::{EULER_GAMMA, FRAC_PI_4, PI};

const SWITCH: f64 = 12.0;
const J: c64 = c64::new(0.0, 1.0);

/// [J0, J1, Y0, Y1] by power series.
fn series(z: c64) -> [c64; 4] {
    let q = -(z * z) * 0.25;
    let (mut t, mut j0, mut j1, mut s0, mut s1) = (c64::new(1.0, 0.0), c64::ZERO, c64::ZERO, c64::ZERO, c64::ZERO);
    let mut h = 0.0;
    for k in 0..80 {
        let k1 = (k + 1) as f64;
        j0 += t;
        s0 += t * h;
        j1 += t / k1;
        s1 += t / k1 * (2.0 * h + 1.0 / k1);
        h += 1.0 / k1;
        t *= q / (k1 * k1);
        if t.norm() < 1e-18 * j0.norm().max(1e-3) {
            break;
        }
    }
    let half = z * 0.5;
    let l = half.ln() + EULER_GAMMA;
    let j1 = j1 * half;
    let y0 = (l * j0 - s0) * (2.0 / PI);
    let y1 = (l * j1 * 2.0 - z.inv() * 2.0 - half * s1) / PI;
    [j0, j1, y0, y1]
}

/// Asymptotic Hankel function: sign +1 for the first kind, -1 for the second.
fn hankel_far(z: c64, order: usize, sign: f64) -> c64 {
    let mu = 4.0 * (order * order) as f64;
    let step = J * sign / (z * 8.0);
    let (mut t, mut s, mut last) = (c64::new(1.0, 0.0), c64::new(1.0, 0.0), 1.0);
    for k in 1..40 {
        let o = (2 * k - 1) as f64;
        t *= step * ((mu - o * o) / k as f64);
        let m = t.norm();
        if m > last || m < 1e-17 {
            break;
        }
        s += t;
        last = m;
    }
    let phase = z - (order as f64 * 2.0 + 1.0) * FRAC_PI_4;
    (z.inv() * (2.0 / PI)).sqrt() * (J * sign * phase).exp() * s
}

/// (J0, J1)
pub fn j01(z: c64) -> (c64, c64) {
    if z.norm() < SWITCH {
        let s = series(z);
        (s[0], s[1])
    } else {
        let f = |n| (hankel_far(z, n, 1.0) + hankel_far(z, n, -1.0)) * 0.5;
        (f(0), f(1))
    }
}

/// Hankel functions of the first (sign = 1) or second (sign = -1) kind, orders 0 and 1.
pub fn h01(z: c64, sign: f64) -> (c64, c64) {
    // The series loses H to cancellation once H is much smaller than J.
    if z.norm() < SWITCH && z.im * sign < 9.0 {
        let s = series(z);
        (s[0] + J * sign * s[2], s[1] + J * sign * s[3])
    } else {
        (hankel_far(z, 0, sign), hankel_far(z, 1, sign))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn known_values_wronskian_and_continuity() {
        let r = |x: f64| c64::new(x, 0.0);
        assert!((j01(r(1.0)).0.re - 0.7651976865579666).abs() < 1e-14);
        assert!((j01(r(1.0)).1.re - 0.4400505857449335).abs() < 1e-14);
        assert!((h01(r(1.0), 1.0).0.im - 0.08825696421567697).abs() < 1e-14);
        assert!((h01(r(1.0), 1.0).1.im + 0.7812128213002887).abs() < 1e-14);
        assert!((j01(r(20.0)).0.re - 0.1670246643405832).abs() < 1e-12);
        for z in [c64::new(0.1, 0.3), c64::new(3.0, 3.0), c64::new(11.0, 4.0), c64::new(13.0, 2.0), c64::new(1.0, 5.0), c64::new(0.5, 30.0)] {
            // J1 H0 - J0 H1 = +-2j / (pi z)
            let ((j0, j1), (h0, h1)) = (j01(z), h01(z, 1.0));
            let w = (j1 * h0 - j0 * h1) * z * PI / (J * 2.0);
            assert!((w - 1.0).norm() < 2e-8, "{z} {w}");
        }
    }
}
