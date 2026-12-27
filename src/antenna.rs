//! Stored far fields and what they say: gain, beam, polarization, pattern cuts.
use crate::far::Sphere;
use crate::sim::Far;
use crate::tools::num;
use faer::c64;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;
use std::fmt::Write;

/// Far fields at the support frequencies of a sweep, for ports that radiate a noticeable share of
/// the power they take in, however little that is.
#[derive(Clone, Serialize, Deserialize)]
pub struct Pattern {
    sphere: Sphere,
    ports: Vec<Option<Port>>,
}

#[derive(Clone, Serialize, Deserialize)]
struct Port {
    /// sqrt(W/sr) per count, for a wave of 1 W into the port.
    unit: f64,
    /// Per support frequency: re, im of theta and phi components, direction by direction.
    e: Vec<Vec<i16>>,
}

/// Field over the sphere for some excitation.
pub struct Field {
    sphere: Sphere,
    e: Vec<[c64; 2]>,
}

fn power(e: &[c64; 2]) -> f64 {
    e[0].norm_sqr() + e[1].norm_sqr()
}
pub fn dbi(x: f64) -> f64 {
    10.0 * x.max(1e-10).log10()
}

impl Pattern {
    /// Keeps the ports that `radiates` picks; None if there is none.
    pub fn new(far: &Far, radiates: impl Fn(usize) -> bool) -> Option<Self> {
        let ports: Vec<Option<Port>> = far.pattern.iter().enumerate().map(|(k, p)| {
            let peak = p.iter().flatten().map(power).fold(0.0, f64::max).sqrt();
            if !radiates(k) || peak == 0.0 {
                return None;
            }
            let unit = peak / 32000.0;
            let e = p.iter().map(|e| e.iter().flatten().flat_map(|x| [x.re, x.im]).map(|x| (x / unit).round() as i16).collect()).collect();
            Some(Port { unit, e })
        }).collect();
        ports.iter().any(Option::is_some).then_some(Self { sphere: far.sphere, ports })
    }

    pub fn has(&self, port: usize) -> bool {
        self.ports.get(port).is_some_and(Option::is_some)
    }

    /// Field for waves `drive` (port, amplitude in sqrt(W)); `weights` give the share of each
    /// support frequency.
    pub fn field(&self, weights: &[c64], drive: &[(usize, c64)]) -> Field {
        let mut e = vec![[c64::ZERO; 2]; self.sphere.len()];
        for (p, a) in drive {
            let Some(Some(p)) = self.ports.get(*p) else { continue };
            for (w, v) in weights.iter().zip(&p.e) {
                let k = w * a * p.unit;
                for (e, v) in e.iter_mut().zip(v.as_chunks::<4>().0) {
                    e[0] += k * c64::new(v[0].into(), v[1].into());
                    e[1] += k * c64::new(v[2].into(), v[3].into());
                }
            }
        }
        Field { sphere: self.sphere, e }
    }
}

impl Field {
    /// Radiated watts, from the stored directions. Slightly high for thin boards, whose field drops
    /// to zero within the last step before the horizon.
    pub fn power(&self) -> f64 {
        let (q, n) = (self.sphere.quarter, self.sphere.around);
        let ring = |r: usize| self.e[r * n..(r + 1) * n].iter().map(power).sum::<f64>() * 2.0 * PI / n as f64 * self.sphere.theta(r).sin();
        let h = 0.5 * PI / q as f64;
        // Simpson over each half.
        [0, q].iter().map(|r0| (0..=q).map(|i| ring(r0 + i) * if i == 0 || i == q { 1.0 } else if i % 2 == 1 { 4.0 } else { 2.0 }).sum::<f64>() * h / 3.0).sum()
    }

    /// Strongest direction: W/sr, row, column. Of directions equal to within 0.02 dB, the first.
    pub fn peak(&self) -> (f64, usize, usize) {
        let p = self.e.iter().map(power).fold(0.0, f64::max);
        let k = self.e.iter().position(|e| power(e) >= 0.995 * p).unwrap_or(0);
        (p, k / self.sphere.around, k % self.sphere.around)
    }

    /// W/sr towards an angle in degrees, theta from -180 to 180.
    pub fn towards(&self, theta: f64, phi: f64) -> f64 {
        let (theta, phi) = if theta < 0.0 { (-theta, phi + 180.0) } else { (theta, phi) };
        let (q, n) = (self.sphere.quarter, self.sphere.around);
        let (r, c) = ((theta / 90.0 * q as f64).clamp(0.0, 2.0 * q as f64), phi.rem_euclid(360.0) / 360.0 * n as f64);
        let (r0, c0) = ((r as usize).min(2 * q - 1), c as usize);
        let (u, v) = (r - r0 as f64, c - c0 as f64);
        let at = |i: usize, j: usize| power(&self.e[i * n + j % n]);
        (at(r0, c0) * (1.0 - v) + at(r0, c0 + 1) * v) * (1.0 - u) + (at(r0 + 1, c0) * (1.0 - v) + at(r0 + 1, c0 + 1) * v) * u
    }

    /// Width in degrees of the stretch around a direction within 3 dB of `top`, along the great
    /// circle that leaves it in the theta direction or across that.
    fn beam(&self, top: f64, theta: f64, phi: f64, across: bool) -> f64 {
        let ((st, ct), (sp, cp)) = (theta.to_radians().sin_cos(), phi.to_radians().sin_cos());
        let r = [st * cp, st * sp, ct];
        let t = if across { [-sp, cp, 0.0] } else { [ct * cp, ct * sp, -st] };
        let level = |d: f64| {
            let (s, c) = d.to_radians().sin_cos();
            let v = [0, 1, 2].map(|k| c * r[k] + s * t[k]);
            self.towards(v[2].clamp(-1.0, 1.0).acos().to_degrees(), v[1].atan2(v[0]).to_degrees()) - 0.5 * top
        };
        let edge = |dir: f64| {
            let out = (1..=180).map(f64::from).find(|d| level(dir * d) < 0.0);
            out.map_or(180.0, |d| {
                let (a, b) = (level(dir * (d - 1.0)), level(dir * d));
                d - 1.0 + a / (a - b)
            })
        };
        edge(1.0) + edge(-1.0)
    }

    /// How much weaker than at its peak it is at theta 0, in words, if that is more than 3 dB. "Toward
    /// theta 45" alone does not tell a reader that two halves of an array cancel in the middle.
    pub fn sag(&self) -> Option<String> {
        let less = -dbi(self.towards(0.0, 0.0) / self.peak().0.max(1e-300)).max(-60.0);
        (less > 3.0).then(|| format!("{less:.0} dB less straight out from the board (theta 0)"))
    }

    /// Direction of the beam, its widths and polarization.
    pub fn describe(&self) -> String {
        let (top, row, col) = self.peak();
        let (theta, phi) = (self.sphere.theta(row).to_degrees(), self.sphere.phi(col).to_degrees());
        let mut out = String::new();
        let steep = theta <= 30.0 || theta >= 150.0;
        let pole = row == 0 || row == 2 * self.sphere.quarter;
        write!(out, "toward theta {}", num(theta)).unwrap();
        if !pole {
            write!(out, " phi {}", num(phi)).unwrap();
        }
        if let Some(s) = self.sag() {
            write!(out, ", {s}").unwrap();
        }
        let wide = |w: f64| if w >= 359.0 { "all round".into() } else { format!("{w:.0} deg") };
        if steep {
            write!(out, "; 3 dB beam {} in plane phi {}, {} across it", wide(self.beam(top, theta, phi, false)), num(phi % 180.0), wide(self.beam(top, theta, phi, true))).unwrap();
        } else {
            let n = self.sphere.around;
            let least = self.e[row * n..(row + 1) * n].iter().map(power).fold(f64::MAX, f64::min);
            write!(out, "; 3 dB beam {} in theta, drops {:.0} dB around phi", wide(self.beam(top, theta, phi, false)), dbi(top / least.max(1e-12 * top)).min(99.0)).unwrap();
        }
        let e = &self.e[row * self.sphere.around + col];
        let x = e[0].conj() * e[1];
        // Handedness as IEEE counts it, looking along the wave.
        let s3 = 2.0 * x.im / top;
        let axial = 20.0 * (1.0 / (0.5 * s3.abs().clamp(1e-9, 1.0).asin()).tan()).log10();
        if axial < 20.0 {
            write!(out, "; {} {}, axial ratio {axial:.1} dB", if s3 < 0.0 { "right-hand" } else { "left-hand" }, if axial <= 3.0 { "circular" } else { "elliptical" }).unwrap();
        } else {
            let tilt = 0.5 * (2.0 * x.re).atan2(e[0].norm_sqr() - e[1].norm_sqr()).to_degrees();
            if steep {
                let a = if theta < 90.0 { phi + tilt } else { phi - tilt };
                write!(out, "; linear, E along phi {:.0}", a.rem_euclid(180.0).round() % 180.0).unwrap();
            } else if tilt.abs() < 20.0 {
                out += "; linear, E in the theta direction (vertical to the board)";
            } else if tilt.abs() > 70.0 {
                out += "; linear, E in the phi direction (parallel to the board)";
            } else {
                write!(out, "; linear, E tilted {:.0} deg from theta towards phi", tilt).unwrap();
            }
        }
        out
    }

    /// Gain table in planes of constant phi; `scale` turns W/sr into gain.
    pub fn cuts(&self, phis: &[f64], step: f64, below: bool, scale: f64) -> String {
        let mut out = String::from("theta");
        for p in phis {
            write!(out, "\tphi {}", num(*p)).unwrap();
        }
        let end = if below { 180.0 } else { 90.0 };
        let n = (end / step).floor() as i32;
        for k in -n..=n {
            let t = k as f64 * step;
            write!(out, "\n{}", num(t)).unwrap();
            for p in phis {
                let g = dbi(self.towards(t, *p) * scale);
                if g < -60.0 { out += "\t<-60" } else { write!(out, "\t{g:.1}").unwrap() }
            }
        }
        out
    }

    /// Every stored direction: theta, phi, gain by component in dBi and their phases.
    pub fn csv(&self, scale: f64) -> String {
        let mut out = String::from("theta_deg,phi_deg,gain_theta_dbi,gain_phi_dbi,phase_theta_deg,phase_phi_deg\n");
        for (k, e) in self.e.iter().enumerate() {
            let (r, c) = (k / self.sphere.around, k % self.sphere.around);
            let g = |x: c64| dbi(x.norm_sqr() * scale).max(-99.0);
            writeln!(out, "{:.2},{:.2},{:.2},{:.2},{:.1},{:.1}", self.sphere.theta(r).to_degrees(), self.sphere.phi(c).to_degrees(), g(e[0]), g(e[1]), e[0].arg().to_degrees(), e[1].arg().to_degrees()).unwrap();
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const I: c64 = c64::new(0.0, 1.0);

    /// A crossed pair of short dipoles, the second lagging by a quarter turn.
    fn turnstile(second: c64) -> Field {
        let sphere = Sphere { quarter: 18, around: 36 };
        let e = (0..sphere.len()).map(|k| {
            let (t, p) = (sphere.theta(k / 36), sphere.phi(k % 36));
            [(p.cos() + second * p.sin()) * t.cos(), second * p.cos() - p.sin()]
        }).collect();
        Field { sphere, e }
    }

    #[test]
    fn beam_and_polarization() {
        // cos^2 beam of a dipole along x: 90 deg wide along it, all round across it.
        let f = turnstile(c64::ZERO);
        let d = f.describe();
        assert!(d.contains("90 deg in plane phi 0") && d.contains("all round across it") && d.contains("E along phi 0"), "{d}");
        assert!((f.power() - 8.0 * PI / 3.0).abs() < 1e-3, "{}", f.power());
        assert!((f.towards(-30.0, 0.0) - 0.75).abs() < 1e-3 && (f.towards(150.0, 180.0) - 0.75).abs() < 1e-3);
        // A round 20 degree beam looks round from anywhere.
        for (t0, p0) in [(20.0, 40.0), (30.0, 250.0), (60.0, 10.0)] {
            let sphere = Sphere { quarter: 36, around: 72 };
            let dir = |t: f64, p: f64| [t.sin() * p.cos(), t.sin() * p.sin(), t.cos()];
            let c = dir(f64::to_radians(t0), f64::to_radians(p0));
            let e = (0..sphere.len()).map(|k| {
                let d = dir(sphere.theta(k / 72), sphere.phi(k % 72));
                let off = (0..3).map(|i| d[i] * c[i]).sum::<f64>().clamp(-1.0, 1.0).acos().to_degrees();
                [c64::new(0.5f64.powf(0.5 * (off / 10.0).powi(2)), 0.0), c64::ZERO]
            }).collect();
            let f = Field { sphere, e };
            for across in [false, true] {
                let w = f.beam(1.0, t0, p0, across);
                assert!((w - 20.0).abs() < 1.5, "{t0} {p0} {across}: {w}");
            }
        }
        assert!(turnstile(c64::new(1.0, 0.0)).describe().contains("E along phi 45"));
        // Two halves in antiphase leave nothing in the middle.
        let sphere = Sphere { quarter: 18, around: 36 };
        let split = Field { sphere, e: (0..sphere.len()).map(|k| [c64::new((2.0 * sphere.theta(k / 36)).sin() * sphere.phi(k % 36).cos(), 0.0), c64::ZERO]).collect() };
        assert!(split.describe().contains("60 dB less straight out") && f.sag().is_none(), "{}", split.describe());
        // y lagging x turns from x to y: counterclockwise seen from above, right-hand going up.
        let d = turnstile(-I).describe();
        assert!(d.contains("right-hand") && d.contains("axial ratio 0.0"), "{d}");
        assert!(turnstile(I * 0.5).describe().contains("left-hand elliptical, axial ratio 6.0"));
    }
}
