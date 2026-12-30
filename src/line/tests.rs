use super::*;
use serde_json::json;

fn stack(v: serde_json::Value) -> Stack {
    Stack::parse(&v, 1.0).unwrap()
}
fn geom(w: f64, s: Option<f64>, gap: Option<f64>) -> Geometry {
    Geometry { layer: "top".into(), w, s, gap, ..Default::default() }
}
fn single(l: &Line) -> Mode {
    match l.modes { Modes::Single(m) => m, _ => panic!() }
}
fn pair(l: &Line) -> (Mode, Mode) {
    match l.modes { Modes::Pair { odd, even } => (odd, even), _ => panic!() }
}
/// K(k)/K'(k) by the arithmetic-geometric mean.
fn k_ratio(k: f64) -> f64 {
    let agm = |mut a: f64, mut b: f64| { for _ in 0..40 { (a, b) = ((a + b) / 2.0, (a * b).sqrt()); } a };
    agm(1.0, k) / agm(1.0, (1.0 - k * k).sqrt())
}
const ETA: f64 = 376.730313668;

/// Hammerstad-Jensen (1980), zero-thickness microstrip: Z0 in air and effective permittivity.
fn hammerstad(u: f64, er: f64) -> (f64, f64) {
    let f = 6.0 + (2.0 * PI - 6.0) * (-(30.666 / u).powf(0.7528)).exp();
    let z = ETA / (2.0 * PI) * (f / u + (1.0 + 4.0 / (u * u)).sqrt()).ln();
    let a = 1.0 + ((u.powi(4) + (u / 52.0).powi(2)) / (u.powi(4) + 0.432)).ln() / 49.0 + (1.0 + (u / 18.1).powi(3)).ln() / 18.7;
    let b = 0.564 * ((er - 0.9) / (er + 3.0)).powf(0.053);
    (z, (er + 1.0) / 2.0 + (er - 1.0) / 2.0 * (1.0 + 10.0 / u).powf(-a * b))
}

#[test]
fn microstrip_matches_hammerstad_jensen() {
    for er in [2.2, 4.3, 10.2] {
        for u in [0.2, 0.5, 1.0, 2.0, 5.0, 10.0] {
            let st = stack(json!([{"copper":"top","t":1e-4},{"er":er,"h":1.0},{"copper":"gnd","plane":true}]));
            let m = single(&analyze(&st, &geom(u, None, None), 1e6).unwrap());
            let (z, e) = hammerstad(u, er);
            println!("er {er} u {u}: Z {:.3} vs {:.3} ({:+.2}%), eeff {:.4} vs {e:.4} ({:+.2}%)", m.z, z / e.sqrt(), (m.z / z * e.sqrt() - 1.0) * 100.0, m.eeff, (m.eeff / e - 1.0) * 100.0);
            assert!((m.z / z * e.sqrt() - 1.0).abs() < 0.006);
            assert!((m.eeff / e - 1.0).abs() < 0.008);
        }
    }
}

#[test]
fn stripline_matches_conformal_mapping() {
    // Zero-thickness centred strip: Z0 = eta / (4 sqrt(er)) K(k')/K(k), k = tanh(pi w / 2b).
    let t = 1e-4;
    let st = stack(json!([{"copper":"a","plane":true,"sigma":1e15},{"er":3.0,"h":0.5},{"copper":"top","t":t,"sigma":1e15},{"er":3.0,"h":0.5},{"copper":"b","plane":true,"sigma":1e15}]));
    for w in [0.1, 0.3, 1.0, 3.0] {
        let k = (PI * w / 2.0 / (1.0 + t)).tanh();
        let z = ETA / (4.0 * 3f64.sqrt()) / k_ratio(k);
        let m = single(&analyze(&st, &geom(w, None, None), 1e9).unwrap());
        println!("w {w}: {:.4} vs {z:.4}", m.z);
        assert!((m.z / z - 1.0).abs() < 0.003);
        assert!((m.eeff - 3.0).abs() < 1e-3);
    }
}

#[test]
fn coupled_stripline_matches_cohn() {
    let t = 1e-4;
    let st = stack(json!([{"copper":"a","plane":true},{"er":1.0,"h":0.5},{"copper":"top","t":t},{"er":1.0,"h":0.5},{"copper":"b","plane":true}]));
    for (w, s) in [(0.5, 0.05), (0.5, 0.2), (1.0, 0.5)] {
        let (a, b) = ((PI * w / 2.0 / (1.0 + t)).tanh(), PI * (w + s) / 2.0 / (1.0 + t));
        let (ke, ko) = (a * b.tanh(), a / b.tanh());
        let (odd, even) = pair(&analyze(&st, &geom(w, Some(s), None), 1e9).unwrap());
        let (ze, zo) = (ETA / 4.0 / k_ratio(ke), ETA / 4.0 / k_ratio(ko));
        println!("w {w} s {s}: even {:.3} vs {ze:.3}, odd {:.3} vs {zo:.3}", even.z, odd.z);
        assert!((even.z / ze - 1.0).abs() < 0.003);
        assert!((odd.z / zo - 1.0).abs() < 0.005);
    }
}

#[test]
fn cpw_in_air_matches_conformal_mapping() {
    // No plane, no substrate effect: Z0 = eta/4 K(k')/K(k), k = w / (w + 2 gap).
    let st = stack(json!([{"copper":"top","t":1e-4},{"er":1.0,"h":1.0}]));
    for (w, g) in [(1.0, 0.2), (0.5, 0.5)] {
        let z = ETA / 4.0 / k_ratio(w / (w + 2.0 * g));
        let m = single(&analyze(&st, &geom(w, None, Some(g)), 1e9).unwrap());
        println!("cpw {w} {g}: {:.3} vs {z:.3}", m.z);
        assert!((m.z / z - 1.0).abs() < 0.01);
    }
}

#[test]
fn dielectric_loss_matches_filling_factor_formula() {
    let f = 1e9;
    for (w, er) in [(0.2, 4.0), (0.4, 4.0), (0.2, 10.0)] {
        // The formulas are for perfect copper.
        let st = stack(json!([{"copper":"top","sigma":1e15},{"er":er,"tand":0.01,"h":0.2},{"copper":"gnd","plane":true,"sigma":1e15}]));
        let s = Section::build(&st, &geom(w, None, None)).unwrap();
        let Ok(Modes::Single(m)) = s.solve(1e6, 0.5) else { panic!() };
        // Loss scales with f and the formula takes the static eeff, so evaluate both at 1 MHz.
        let er = s.mats[1].eps(1e6);
        let want = PI * 1e6 / C0 * er.re * (m.eeff - 1.0) / (m.eeff.sqrt() * (er.re - 1.0)) * (-er.im / er.re) * DB * 1e-3;
        println!("w {w} er {er}: diel loss {:.4e} vs {want:.4e}", m.loss_d);
        assert!((m.loss_d / want - 1.0).abs() < 0.03, "{f}");
    }
}

#[test]
fn conductor_loss_matches_wheeler_incremental_inductance() {
    // R = (Rs / mu0) dL/dn when every conductor surface recedes by dn.
    let (h, t, d) = (0.2, 0.035, 0.0002);
    for (w, s) in [(0.1, None), (0.4, None), (2.0, None), (0.2, Some(0.15))] {
        let z = |n: f64| {
            let st = stack(json!([{"copper":"top","t":t-2.0*n},{"er":1.0,"h":h+2.0*n},{"copper":"gnd","plane":true}]));
            let g = geom(w - 2.0 * n, s.map(|s| s + 2.0 * n), None);
            let sec = Section::build(&st, &g).unwrap();
            (sec.solve(1e10, 0.3).unwrap().target_z(), sec.solve(1e10, 0.5).unwrap())
        };
        let (zp, zm, (z0, modes)) = (z(d).0, z(-d).0, z(0.0));
        let rs = surface_resistance(1e10, 5.8e7, 0.0);
        let r = rs / MU0 * (zp - zm) / C0 / (2.0 * d * 1e-3);
        let want = r / (2.0 * z0) * DB * 1e-3;
        let got = match modes { Modes::Single(m) => m.loss_c, Modes::Pair { odd, .. } => odd.loss_c };
        println!("w {w} s {s:?}: cond loss {got:.4e} vs {want:.4e} ({:+.1}%)", (got / want - 1.0) * 100.0);
        assert!((got / want - 1.0).abs() < 0.06);
    }
}

#[test]
fn synthesis_round_trips_and_flip_is_symmetric() {
    let st = stack(json!([{"er":3.5,"tand":0.02,"h":0.02,"mask":true},{"copper":"top"},{"er":4.3,"tand":0.02,"h":0.2},{"copper":"l2","plane":true},
        {"er":4.5,"h":1.0},{"copper":"l3","plane":true},{"er":4.3,"tand":0.02,"h":0.2},{"copper":"bot"},{"er":3.5,"tand":0.02,"h":0.02,"mask":true}]));
    for (g, z) in [(geom(0.3, None, None), 50.0), (geom(0.2, Some(0.15), None), 90.0), (geom(0.3, None, Some(0.2)), 50.0), (geom(0.15, Some(0.15), Some(0.2)), 100.0)] {
        let t0 = std::time::Instant::now();
        let got = synthesize(&st, &g, 2.4e9, Var::W, z, (0.05, 3.0), crate::design::Unit::of(1.0)).unwrap();
        let dt = t0.elapsed();
        let l = analyze(&st, &got, 2.4e9).unwrap();
        println!("w {:.4} -> {:.3} err {:.2e} {:?}", got.w, l.target_z(), l.err, dt);
        assert!((l.target_z() / z - 1.0).abs() < 1e-3);
        let bot = analyze(&st, &Geometry { layer: "bot".into(), ..got }, 2.4e9).unwrap();
        assert!((bot.target_z() / l.target_z() - 1.0).abs() < 1e-6);
    }
}

#[test]
fn error_estimate_covers_finer_mesh() {
    let st = stack(json!([{"er":3.5,"h":0.02,"mask":true},{"copper":"top"},{"er":4.3,"h":0.2},{"copper":"l2","plane":true}]));
    for g in [geom(0.36, None, None), geom(0.2, Some(0.15), None), geom(0.1, Some(0.1), Some(0.1)), geom(0.3, None, Some(0.15))] {
        let s = Section::build(&st, &g).unwrap();
        let l = analyze(&st, &g, 1e9).unwrap();
        let n = s.problem.mesh(s.lmin, 1.0).unwrap().len();
        let n2 = s.problem.mesh(s.lmin * 0.5, 0.5).unwrap().len();
        let t0 = std::time::Instant::now();
        s.solve(1e9, 0.5).unwrap();
        let dt = t0.elapsed();
        let best = s.solve(1e9, 0.2).unwrap().target_z();
        println!("panels {n}/{n2} ({dt:?}): {:.4} err {:.2e}, true {:.2e}", l.target_z(), l.err, l.target_z() / best - 1.0);
        assert!((l.target_z() / best - 1.0).abs() < l.err.max(5e-4));
    }
}

/// Field inside the copper slows a line on a thin layer: with a thin skin its reactance equals the
/// resistance, so the inductance grows by R / w.
#[test]
fn inductance_inside_copper_counts() {
    let make = |sigma: f64| {
        let st = stack(json!([{"copper":"top","sigma":sigma},{"er":4.3,"h":0.1},{"copper":"gnd","plane":true,"sigma":sigma}]));
        single(&analyze(&st, &geom(0.2, None, None), 2e9).unwrap())
    };
    let (real, ideal) = (make(5.8e7), make(1e15));
    let r = real.loss_c / DB * 1e3 * 2.0 * real.z;
    let want = 1.0 + r / (2.0 * PI * 2e9 * ideal.z * ideal.eeff.sqrt() / C0);
    println!("eeff {:.4} vs {:.4} with perfect copper, ratio {:.4}, expected {want:.4}", real.eeff, ideal.eeff, real.eeff / ideal.eeff);
    assert!((real.eeff / ideal.eeff - want).abs() < 1e-3 && want > 1.01);
}

/// Tiny or huge dimensions once filled the machine's memory; now they fail at once. The most extreme
/// lines that boards have stay far from the limit.
#[test]
fn absurd_dimensions_fail_fast() {
    let st = |h: f64| stack(json!([{"er":3.5,"h":0.02,"mask":true},{"copper":"top"},{"er":4.3,"h":h},{"copper":"gnd","plane":true}]));
    let t = std::time::Instant::now();
    for v in [1e-300, 1e-12, 1e-6, 1e6, 1e300] {
        for g in [geom(v, None, None), geom(0.3, Some(v), None), geom(0.3, None, Some(v)), geom(v, Some(v), Some(v))] {
            let _ = analyze(&st(0.2), &g, 1e9);
        }
    }
    assert!(analyze(&st(0.2), &geom(1e-300, None, None), 1e9).is_err());
    println!("absurd ones took {:?}", t.elapsed());
    let mut most = 0;
    for h in [0.05, 0.2, 1.6, 6.0] {
        for g in [geom(0.05, None, None), geom(20.0, None, None), geom(0.05, Some(0.05), Some(0.05)), geom(15.0, Some(0.05), Some(0.05)), geom(0.05, Some(5.0), Some(5.0))] {
            let s = Section::build(&st(h), &g).unwrap();
            most = most.max(s.problem.mesh(s.lmin * 0.5, 0.5).unwrap().len());
        }
    }
    println!("{most} panels at most");
    assert!(most < bem::MOST / 2);
}
