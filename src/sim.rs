//! From a design to S-parameters: mesh, calibrate the ports, sweep adaptively.
use crate::design::{Design, Outline, Port, Return, Shape, Via};
use crate::far::{Fields, Plan, Sphere};
use crate::known::Known;
use crate::line::{self, Geometry};
use crate::materials::C0;
use crate::mesh::{self, Mesh, Region, Settings};
use crate::mom::Solver;
use faer::{Mat, c64, linalg::solvers::Solve};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::f64::consts::PI;

const ONE: c64 = c64::new(1.0, 0.0);

/// The dense matrix takes 32 bytes per unknown squared while solving: 10 GB here.
const MAX_UNKNOWNS: usize = 18_000;
/// How the error for more begins to say so.
const LIMIT: &str = " unknowns, limit ";
/// Beyond these a simplified mesh is used, at `sketch` and at `design`.
const USUAL: (usize, usize) = (8_000, 12_000);

#[derive(Clone, Copy, Debug, PartialEq, Deserialize, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Fidelity {
    Sketch,
    Design,
    Signoff,
}

impl Fidelity {
    /// Cells per wavelength at the top frequency, edge strip fraction, barrel sides, sweep tolerance.
    fn mesh(self) -> (f64, f64, usize, f64) {
        match self {
            Fidelity::Sketch => (10.0, 0.15, 4, 0.02),
            Fidelity::Design => (18.0, 0.15, 4, 0.005),
            Fidelity::Signoff => (crate::mesh::SIGNOFF, 0.08, 8, 0.001),
        }
    }
}

type Two = [c64; 4];

fn mul(a: &Two, b: &Two) -> Two {
    [a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2], a[2] * b[1] + a[3] * b[3]]
}
fn inverse(a: &Two) -> Two {
    let d = (a[0] * a[3] - a[1] * a[2]).inv();
    [a[3] * d, -a[1] * d, -a[2] * d, a[0] * d]
}
/// Chain (ABCD) matrix of a two-port from its admittances.
fn chain(y: &Mat<c64>) -> Two {
    let (y11, y12, y21, y22) = (y[(0, 0)], y[(0, 1)], y[(1, 0)], y[(1, 1)]);
    let d = -y21.inv();
    [y22 * d, d, (y11 * y22 - y12 * y21) * d, y11 * d]
}

/// Two lengths of plain line with this port at both ends. Their difference isolates the port.
struct Calibration {
    width: f64,
    /// Characteristic impedance from the cross-section solver, at the middle of the band.
    zc: f64,
    parts: Vec<Solver>,
    len: [f64; 2],
    /// Layer height under the port, mm.
    h: f64,
    /// All that the results depend on, but for the frequency.
    key: std::sync::Arc<str>,
}

/// What the port adds in front of the true reference plane, and the line's propagation constant.
#[derive(Clone)]
pub struct ErrorBox {
    pub chain: Two,
    #[cfg_attr(not(test), allow(dead_code))]
    pub gamma: c64,
    /// True impedance of the line over that of its thin-sheet mesh. Calibration scales everything
    /// by this, which is how traces get the effect of their thickness.
    pub scale: f64,
}

impl Calibration {
    fn new(d: &Design, port: &Port, width: f64, back: usize, f: (f64, f64), set: &Settings) -> Result<Self, String> {
        let name = |i: usize| d.stack.name(i).to_owned();
        // Between two planes both carry the return current, whichever the port refers to.
        let mut stack = d.stack.clone();
        if let crate::stack::Layer::Copper { plane, .. } = &mut stack.0[back] {
            *plane = true;
        }
        let geo = Geometry { layer: name(port.layer), w: width, aside: true, ..Default::default() };
        let l = line::analyze(&stack, &geo, (f.0 * f.1).sqrt())?;
        let line::Modes::Single(m) = l.modes else { unreachable!() };
        let h: f64 = {
            let (a, b) = (port.layer.min(back), port.layer.max(back));
            d.stack.0[a..b].iter().map(|l| if let crate::stack::Layer::Diel { h, .. } = l { *h } else { 0.0 }).sum()
        };
        // The ports couple directly over short lines: 4 heights leaves 3% error in eeff, 8 leaves
        // 0.9%, 16 leaves 0.2%. On electrically thick layers they also radiate at each other (see
        // `port_error`). Lines of 48 heights would average that out, but it then ripples faster
        // than the sweep can follow. The extra length stays below half a wavelength over the band.
        let wave = C0 * 1e3 / f.1 / m.eeff.sqrt();
        let l0 = (12.0 * h).max(1.5 * width).max(0.5);
        let extra = (0.3 * wave).min(l0).max(0.1 * l0);
        let len = [l0, l0 + extra];
        let (mut parts, mut key) = (vec![], format!("{} {len:?} {set:?}", m.z));
        let most = |n: f64| format!("too large: port {} is {} wide, and the line that calibrates it would take {n:.0}{LIMIT}{MAX_UNKNOWNS}. Feed wide copper through a narrower trace, with the port at its end", port.id, d.unit.len(width));
        let cells = 2.0 * len[1] * width / (set.hmax * set.hmax);
        if cells > 4.0 * MAX_UNKNOWNS as f64 {
            return Err(most(cells));
        }
        for x in len {
            let mut s = d.clone().bare();
            let end = |id: u32, x: f64| Port { id, at: [x, 0.0], layer: port.layer, back: Return::Layer(back), z0: 50.0 };
            s.shapes = vec![Shape { layer: port.layer, net: None, outline: Outline::Path { pts: vec![[0.0, 0.0], [x, 0.0]], width }, cut: false, tie: false, pour: None, number: 0 }];
            // The return must be a solid plane for the standard to be a plain line.
            if let crate::stack::Layer::Copper { plane, .. } = &mut s.stack.0[back] {
                *plane = true;
            }
            s.ports = vec![end(1, 0.0), end(2, x)];
            let r = mesh::regions(&s).into_iter().find(|r| r.sheets.iter().any(|s| s.0 == port.layer)).unwrap();
            let m = mesh::build(&s, &r, set, &[])?;
            if m.bases.len() > MAX_UNKNOWNS {
                return Err(most(m.bases.len() as f64));
            }
            key += &format!("{:?}{:?}{:?}", s.stack, s.shapes, s.ports);
            parts.push(Solver::new(s, r, m));
        }
        Ok(Self { width, zc: m.z, parts, len, h, key: key.into() })
    }

    /// Whether there is room for the matrices of several at once.
    fn small(&self) -> bool {
        self.parts.iter().all(|s| s.mesh.bases.len() < 700)
    }

    fn solve(&self, f: f64) -> ErrorBox {
        static BOXES: Known<(std::sync::Arc<str>, u64), ErrorBox> = Known::new();
        let key = (self.key.clone(), f.to_bits());
        BOXES.get(&key).unwrap_or_else(|| {
            let e = self.work_out(f);
            BOXES.put(key, e.clone(), 5000);
            e
        })
    }

    fn work_out(&self, f: f64) -> ErrorBox {
        let t = beside(&self.parts, self.small(), |s| chain(&s.solve(f, 1.0).0));
        // t2 t1^-1 = E line(extra) E^-1: eigenvalues e^{+-g extra}, eigenvectors E (+-Zc, 1).
        let q = mul(&t[1], &inverse(&t[0]));
        let half = (q[0] + q[3]) * 0.5;
        let root = (half * half - ONE).sqrt();
        let extra = self.len[1] - self.len[0];
        let (mut e1, mut e2) = (half + root, half - root);
        // e^{+g l} has positive phase (and grows).
        if e1.im < e2.im {
            std::mem::swap(&mut e1, &mut e2);
        }
        let gamma = e1.ln() / extra;
        let ratio = |e: c64| if (e - q[0]).norm() > (e - q[3]).norm() { q[1] / (e - q[0]) } else { (e - q[3]) / q[2] };
        let (r1, r2) = (ratio(e1), ratio(e2));
        // t1 = [r1 r2; 1 1] diag(a^2 e^{g l}, b^2 e^{-g l}) [1 r1; -1 -r2] / 2 Zc.
        let g = (gamma * self.len[0]).exp();
        let (p, s) = (t[0][2] * 2.0 * self.zc, t[0][0] * 2.0 * self.zc);
        let a2 = (s - r2 * p) / (r1 - r2) / g;
        let b2 = (s - r1 * p) / (r1 - r2) * g;
        let a = a2.sqrt();
        // a b (r1 - r2) = 2 Zc fixes the relative sign.
        let b = c64::new(2.0 * self.zc, 0.0) / ((r1 - r2) * a);
        debug_assert!((b * b - b2).norm() < 1e-3 * b2.norm());
        let z = 2.0 * self.zc;
        let mut e = [(a * r1 - b * r2) / z, (a * r1 + b * r2) * 0.5, (a - b) / z, (a + b) * 0.5];
        if e[0].re < 0.0 {
            e = e.map(|x| -x);
        }
        // The box is a step from the meshed impedance to the true one, then the port's shunt
        // capacitance and series inductance. Those leave the first entry alone.
        let scale = 1.0 / e[0].norm_sqr();
        ErrorBox { chain: e, gamma, scale }
    }
}

pub struct Model {
    design: Design,
    solvers: Vec<Solver>,
    /// What real clearance holes add where signal vias cross planes.
    holes: Vec<Crossing>,
    cals: Vec<Calibration>,
    /// Calibration of each port, if it has one.
    cal_of: Vec<Option<usize>>,
    pub unknowns: usize,
    /// The same, or those of a line that calibrates a port, if larger.
    pub largest: usize,
    /// Port, width and impedance of each port trace that has no other copper beside it.
    pub traces: Vec<(u32, f64, f64)>,
    /// Lowest frequency this mesh can handle: below it charge and current terms drown each other.
    pub floor: f64,
    pub tol: f64,
    plan: Plan,
    /// Whether a solid plane hides the space above and below the simulated copper.
    pub shut: [bool; 2],
    /// Cells per wavelength at the top of the band.
    pub cells: f64,
    /// Frequencies to solve side by side where these are known.
    at_once: usize,
}

/// One frequency: scattering between the ports, and what is needed to get at the currents.
struct Solution {
    s: Mat<c64>,
    /// Per region: currents for 1 V at each port and link, and the voltages there for a unit wave
    /// into each port of the design.
    parts: Vec<(Mat<c64>, Mat<c64>)>,
    /// Voltages and currents at the ports as meshed, for the same waves.
    raw: (Mat<c64>, Mat<c64>),
}

/// Systems with fewer unknowns are solved at several frequencies at once where these are known and
/// there is room for that.
pub const AT_ONCE: usize = 1200;

/// Weight of an error in the sums of currents, against one in S, when deciding whether to go on.
const PROBE: f64 = 0.3;

/// What a simulation will take, known before the slow part.
pub struct Size {
    /// The board is too large for the usual mesh; copper away from signals has less detail.
    pub simple: bool,
    pub unknowns: usize,
    pub dropped: usize,
    /// Vias whose clearance holes are only modelled roughly.
    pub rough: usize,
    pub seconds: f64,
    /// GB that the step ahead takes, and the most that any step takes.
    pub memory: f64,
    pub peak: f64,
    /// Another step comes before the last, and takes what is not known yet.
    pub more: bool,
    /// Lowest frequency this can be solved at, Hz.
    pub floor: f64,
    /// Error of S from ports that radiate, at the top of the band.
    pub port: f64,
}

/// GB for a step of the work, by its largest system: 32 bytes per unknown squared for that, 0.05 for
/// everything else, and what the GPU keeps.
fn takes(largest: usize, systems: f64) -> f64 {
    systems + 0.05 + if crate::gpu::device_for(largest).is_some() { 0.15 } else { 0.0 }
}

pub struct Sweep {
    pub fit: Rational,
    pub far: Far,
    pub samples: Vec<f64>,
    /// Largest disagreement between the last two fits.
    pub err: f64,
}

/// Links treat a plane as closing right up to the via. A real clearance hole has less capacitance
/// and more inductance. This is that difference for one signal via, or two whose holes are close
/// enough to interact, summed over the planes they cross.
#[derive(Debug)]
struct Crossing {
    vias: Vec<usize>,
    planes: Vec<usize>,
    l: Mat<f64>,
    c: Mat<f64>,
}

impl Crossing {
    /// The crossings of a board and what surrounds each, equal surroundings sharing a number. Vias
    /// that end on a plane right behind the one they cross have none.
    fn plan(d: &Design, links: &[(usize, usize)]) -> Result<Vec<(Vec<usize>, Vec<usize>, Option<Local>)>, String> {
        let hole = |k: usize| d.vias[k].pad / 2.0 + d.vias[k].clear.unwrap_or(0.2);
        let planes = |k: usize| links.iter().filter(|l| l.0 == k).map(|l| l.1).collect::<Vec<_>>();
        let apart = |i: usize, j: usize| (d.vias[i].at[0] - d.vias[j].at[0]).hypot(d.vias[i].at[1] - d.vias[j].at[1]);
        let mut left: Vec<usize> = links.iter().map(|l| l.0).collect();
        left.dedup();
        let mut out = vec![];
        while let Some(i) = left.first().copied() {
            left.remove(0);
            let mate = left.iter().copied().filter(|j| planes(*j) == planes(i) && apart(i, *j) < 1.25 * (hole(i) + hole(*j))).min_by(|a, b| apart(i, *a).total_cmp(&apart(i, *b)));
            left.retain(|j| Some(*j) != mate);
            let vias: Vec<usize> = [Some(i), mate].into_iter().flatten().collect();
            let local = Local::new(d, &vias, &planes(i))?;
            out.push((vias, planes(i), local));
        }
        Ok(out)
    }

    /// `room` sets aside so many GB in place of what was set aside before. Also returns the most that
    /// was, or would have been had none of the crossings been known.
    fn solve(d: &Design, plan: Vec<(Vec<usize>, Vec<usize>, Option<Local>)>, set: &Settings, stop: &dyn Fn() -> bool, room: &dyn Fn(f64) -> Result<(), String>) -> Result<(Vec<Crossing>, f64), String> {
        type Found = (Mat<f64>, Mat<f64>, f64);
        static HOLES: Known<String, Found> = Known::new();
        // Also those that the next call must work out again.
        let mut known: Vec<(String, Found)> = vec![];
        let mut most = 0f64;
        let mut out = vec![];
        for (vias, planes, local) in plan {
            let Some(local) = local else { continue };
            if stop() {
                return Err("cancelled".into());
            }
            let key = format!("{local:?} {set:?}");
            let (l, c, gb) = match HOLES.get(&key).or_else(|| Some(known.iter().find(|k| k.0 == key)?.1.clone())) {
                Some(x) => x,
                None => {
                    let at = d.vias[vias[0]].at;
                    let (x, steady) = local.solve(set, room).map_err(|e| format!("via at {}, modelling its way through the planes: {e}", d.unit.at(at)))?;
                    if steady {
                        HOLES.put(key, x.clone(), 1000);
                    } else {
                        known.push((key, x.clone()));
                    }
                    x
                }
            };
            most = most.max(gb);
            out.push(Crossing { vias, planes, l, c });
        }
        Ok((out, most))
    }
}

/// The surroundings of one crossing: the real stackup, short straight traces, and the planes either
/// solid or drawn with their holes.
#[derive(Debug)]
struct Local {
    stack: Vec<serde_json::Value>,
    /// Names of the crossed planes, and of the layers where the signal arrives and leaves.
    planes: Vec<String>,
    ends: [String; 2],
    /// Height of the traces above their plane, the larger of the two.
    h: f64,
    er: f64,
    /// Per via: position across the traces, drill, pad, clearance, trace widths.
    vias: Vec<(f64, f64, f64, f64, [f64; 2])>,
    span: [String; 2],
}

/// The same for each of `list`, side by side or one after the other.
fn beside<T: Sync, R: Send>(list: &[T], side: bool, f: impl Fn(&T) -> R + Sync) -> Vec<R> {
    if side { list.par_iter().map(&f).collect() } else { list.iter().map(f).collect() }
}

/// How the error of a model starts that takes more memory than it may.
const LARGE: &str = "too large for the memory free now";

impl Local {
    fn new(d: &Design, vias: &[usize], planes: &[usize]) -> Result<Option<Self>, String> {
        use crate::stack::Layer;
        let (v, first, last) = (&d.vias[vias[0]], planes[0], *planes.last().unwrap());
        let touches = |v: &Via, l: usize| {
            d.shapes.iter().filter(|s| s.layer == l && !s.cut).filter_map(|s| match &s.outline {
                Outline::Path { pts, width } if pts.iter().any(|p| (p[0] - v.at[0]).hypot(p[1] - v.at[1]) < v.pad / 2.0) => Some(*width),
                _ => None,
            }).reduce(f64::max)
        };
        // Where a trace meets the via, or else the copper layer nearest to the plane, but not beyond
        // another plane. A plane of the via's own net on the way ends it.
        let own = |l: usize| d.stack.is_plane(l) && d.stack.plane_net(l) == v.net.as_deref();
        if (first..=last).any(own) {
            return Ok(None);
        }
        let side = |ls: Vec<usize>, plane: usize| -> Result<Option<usize>, String> {
            let near: Vec<usize> = ls.iter().copied().take_while(|l| !d.stack.is_plane(*l)).filter(|l| matches!(d.stack.0[*l], Layer::Copper { .. })).collect();
            if let Some(l) = near.iter().copied().find(|l| touches(v, *l).is_some()).or(near.first().copied()) {
                return Ok(Some(l));
            }
            if ls.iter().any(|l| own(*l)) {
                return Ok(None);
            }
            let net = d.stack.plane_net(plane).unwrap_or("");
            Err(format!("via at {} {} but runs into plane \"{}\", which is net {net}, and to no copper beyond it. If it should connect there, give it \"net\": \"{net}\"; if not, end it before the plane with from or to", d.unit.at(v.at), v.net.as_ref().map_or("has no net".into(), |n| format!("is on net {n}")), d.stack.name(plane)))
        };
        let (Some(above), Some(below)) = (side((v.span.0..first).rev().collect(), first)?, side((last + 1..=v.span.1).collect(), last)?) else { return Ok(None) };
        let ends = [above, below];
        let gap = |a: usize, b: usize| {
            d.stack.0[a.min(b)..a.max(b)].iter().fold((0.0, 0.0), |s, l| if let Layer::Diel { mat, h, .. } = l { (s.0 + h, s.1 + h / mat.er) } else { s })
        };
        let (g0, g1) = (gap(ends[0], first), gap(ends[1], last));
        let dist = |k: usize| (d.vias[k].at[0] - v.at[0]).hypot(d.vias[k].at[1] - v.at[1]);
        let stack = d.stack.0.iter().map(|l| match l {
            Layer::Copper { name, t, plane, .. } => json!({"copper": name, "t": t, "plane": plane}),
            Layer::Diel { mat, h, mask } => json!({"er": mat.er, "h": h, "mask": mask}),
        }).collect();
        let name = |l: usize| d.stack.name(l).to_owned();
        Ok(Some(Local {
            stack,
            planes: planes.iter().map(|p| name(*p)).collect(),
            ends: ends.map(name),
            h: g0.0.max(g1.0),
            er: (g0.0 / g0.1).max(g1.0 / g1.1),
            vias: vias.iter().map(|k| {
                let q = &d.vias[*k];
                // Leave a gap between the traces of a pair.
                let room = if vias.len() > 1 { 0.8 * dist(vias[1]) } else { f64::INFINITY };
                ((dist(*k) * 1e4).round() / 1e4, q.drill, q.pad, q.clear.unwrap_or(0.2), ends.map(|l| touches(q, l).unwrap_or(q.pad).min(room)))
            }).collect(),
            span: [name(v.span.0), name(v.span.1)],
        }))
    }

    /// Inductances, capacitances and the GB it took, and whether they would come out the same with
    /// more memory.
    fn solve(&self, set: &Settings, room: &dyn Fn(f64) -> Result<(), String>) -> Result<((Mat<f64>, Mat<f64>, f64), bool), String> {
        let m = self.vias.len();
        let hole = self.vias.iter().map(|v| v.2 / 2.0 + v.3).fold(0.0, f64::max);
        let spread = self.vias.last().unwrap().0;
        // Ports closer to the hole than this disturb it.
        let x = hole + 2.0 * self.h.max(hole);
        let rim = x + spread / 2.0 + 2.0 * self.h.max(hole);
        let cell = self.h.max(hole) * if set.strip < 0.1 { 0.5 } else { 1.0 };
        let f = 0.05 * C0 * 1e3 / (2.0 * PI * x * self.er.sqrt());
        let refs = [&self.planes[0], self.planes.last().unwrap()];
        let end = crate::compute::deadline();
        // Total capacitance (ends alike) and inductance (ends opposed) between two layers.
        let total = |solid: bool, layers: [usize; 2], wave: f64, gate: &dyn Fn(&Size) -> Result<(), String>| -> Result<(Mat<f64>, Mat<f64>), String> {
            let _until = crate::compute::until(end);
            let mut stack = self.stack.clone();
            let (mut copper, mut vias, mut ports) = (vec![], vec![], vec![]);
            for p in &self.planes {
                if solid {
                    continue;
                }
                stack.iter_mut().filter(|l| l["copper"] == **p).for_each(|l| l["plane"] = json!(false));
                copper.push(json!({"layer": p, "net": "G", "pour": true, "circle": [0, spread / 2.0, rim]}));
            }
            for (k, side) in [(0, -1.0), (1, 1.0)] {
                let e = layers[k];
                for (i, v) in self.vias.iter().enumerate() {
                    let (y, w) = (v.0, v.4[e] / 2.0);
                    copper.push(json!({"layer": self.ends[e], "net": format!("S{i}"), "rect": [f64::min(0.0, side * x), y - w, f64::max(0.0, side * x), y + w]}));
                    ports.push(json!({"id": 1 + i + k * m, "at": [side * x, y], "layer": self.ends[e], "ref": refs[e]}));
                }
            }
            if layers[0] != layers[1] {
                for (i, v) in self.vias.iter().enumerate() {
                    vias.push(json!({"at": [0, v.0], "from": self.span[0], "to": self.span[1], "drill": v.1, "pad": v.2, "clear": v.3, "net": format!("S{i}")}));
                }
            }
            if self.planes.len() > 1 {
                // The planes meet at a ring of ground vias.
                let (r, drill) = (hole + spread / 2.0 + self.h.max(hole), self.vias[0].1);
                for k in 0..12 {
                    let t = (k as f64 + 0.5) * PI / 6.0;
                    let y = spread / 2.0 + r * t.sin();
                    // None below a trace, where the ports are.
                    if self.vias.iter().any(|v| (v.0 - y).abs() < drill + v.4[0].max(v.4[1]) / 2.0) {
                        continue;
                    }
                    vias.push(json!({"at": [r * t.cos(), y], "from": refs[0], "to": refs[1], "drill": drill, "pad": 1.5 * drill, "net": "G"}));
                }
            }
            for p in stack.iter_mut().filter(|l| l["plane"] == true) {
                p["net"] = json!("G");
            }
            let fine = Settings { hmax: set.hmax.min(cell), wave, strip: 0.08, barrel: 8, ..*set };
            let d = Design::parse(&json!({"stackup": stack, "copper": copper, "vias": vias, "ports": ports}))?;
            let model = Model::build(d, (f, f), Fidelity::Signoff, 1.0, Some(if solid { *set } else { fine }), &|| false, gate)?;
            // The result goes back inside a mesh, ahead of its calibration, so undo ours.
            let k: Vec<f64> = model.cal_of.iter().map(|c| c.map_or(1.0, |c| model.cals[c].solve(f).scale.sqrt())).collect();
            let y = model.admittance(f);
            let y = Mat::from_fn(2 * m, 2 * m, |i, j| y[(i, j)] * (k[i] * k[j]));
            let part = |s: f64| Mat::from_fn(m, m, |i, j| y[(i, j)] + y[(i + m, j + m)] + (y[(i, j + m)] + y[(i + m, j)]) * s);
            let (even, odd) = (part(1.0), part(-1.0) * faer::Scale(c64::new(0.25, 0.0)));
            let w = 2.0 * PI * f;
            let z = odd.partial_piv_lu().solve(Mat::<c64>::identity(m, m));
            Ok((Mat::from_fn(m, m, |i, j| z[(i, j)].im / w), Mat::from_fn(m, m, |i, j| even[(i, j)].im / w)))
        };
        // Ports read a little differently over drawn copper; lines without the via show how much.
        let jobs = [[0, 1], [0, 0], [1, 1]].map(|layers| [(false, layers), (true, layers)]).concat();
        // Their sizes come first, as nothing slow happens until then. Small ones go side by side, as
        // many as take no more than the largest or 0.5 GB, and the others one by one.
        let all = |wave: f64| -> Result<(Vec<(Mat<f64>, Mat<f64>)>, f64), String> {
            let sizes = beside(&jobs, true, |(solid, layers)| {
                let size = std::cell::Cell::new(None);
                match total(*solid, *layers, wave, &|s| { size.set(Some(s.memory)); Err(String::new()) }) {
                    Err(e) => size.get().ok_or(e),
                    Ok(_) => unreachable!("ends at its size"),
                }
            }).into_iter().collect::<Result<Vec<f64>, _>>()?;
            let gb = sizes.iter().copied().fold(0.0, f64::max).max(sizes.iter().sum::<f64>().min(0.5));
            room(gb).map_err(|e| if e.contains(LARGE) { format!("{LARGE}: this needs {gb:.1} GB, and {:.1} GB may be used. Close other programs or wait for other simulations, use a smaller clear, or draw the plane as copper with a hole in it", crate::compute::memory().max(crate::compute::ALWAYS)) } else { e })?;
            let (mut got, mut k) = (vec![], 0);
            while k < jobs.len() {
                let mut sum = 0.0;
                let n = sizes[k..].iter().take_while(|s| { sum += **s; sum <= gb }).count().max(1);
                got.extend(beside(&jobs[k..k + n], true, |(solid, layers)| total(*solid, *layers, wave, &|_| Ok(()))));
                k += n;
            }
            Ok((got.into_iter().collect::<Result<_, _>>()?, gb))
        };
        // Cells shrink next to a long wave, as signoff wants it, until there are too many.
        let short = set.wave.min(45.0 * set.hmax.min(cell));
        let got = all(set.wave);
        let steady = !got.as_ref().is_err_and(|e| e.contains(LARGE));
        let (got, gb) = match got {
            Err(e) if short < set.wave && (e.contains(LARGE) || e.contains(LIMIT)) => all(short)?,
            got => got?,
        };
        let part = |f: fn(&(Mat<f64>, Mat<f64>)) -> &Mat<f64>| {
            let change = |k: usize| f(&got[2 * k]) - f(&got[2 * k + 1]);
            change(0) - (change(1) + change(2)) * faer::Scale(0.5)
        };
        Ok(((part(|x| &x.0), part(|x| &x.1), gb), steady))
    }
}

impl Model {
    #[cfg(test)]
    pub fn new(design: Design, band: (f64, f64), fidelity: Fidelity) -> Result<Self, String> {
        Self::build(design, band, fidelity, 1.0, None, &|| false, &|_| Ok(()))
    }

    /// `stop` is polled between steps. `gate` sees the size once it is known, before anything slow,
    /// and may refuse.
    /// `detail` makes all cells smaller than usual, to see what that changes.
    pub fn with(design: Design, band: (f64, f64), fidelity: Fidelity, detail: f64, stop: &dyn Fn() -> bool, gate: &dyn Fn(&Size) -> Result<(), String>) -> Result<Self, String> {
        Self::build(design, band, fidelity, detail, None, stop, gate)
    }

    fn build(design: Design, band: (f64, f64), fidelity: Fidelity, detail: f64, exact: Option<Settings>, stop: &dyn Fn() -> bool, gate: &dyn Fn(&Size) -> Result<(), String>) -> Result<Self, String> {
        if design.ports.is_empty() {
            return Err("a simulation needs at least one port".into());
        }
        let (cells, strip, barrel, tol) = fidelity.mesh();
        let (cells, strip) = (cells * detail, strip / detail);
        let er = design.stack.0.iter().map(|l| if let crate::stack::Layer::Diel { mat, .. } = l { mat.er } else { 1.0 }).fold(1.0, f64::max);
        // Fields in a mixed board travel a little faster than in its densest layer.
        let wave = C0 * 1e3 / band.1 / er.sqrt();
        // Ports this tall radiate like antennas, and `port_error` passes 0.25.
        for p in &design.ports {
            let Return::Layer(back) = p.back else { continue };
            let h: f64 = design.stack.0[p.layer.min(back)..p.layer.max(back)].iter().map(|l| if let crate::stack::Layer::Diel { h, .. } = l { *h } else { 0.0 }).sum();
            let most = 0.1 * C0 * 1e3;
            if h * band.1 > most {
                return Err(format!("port {} stands {} above its ref, too tall at {:.4} GHz for S-parameters to mean anything. Use a nearer ref, or stay below {:.3} GHz; check \"units\" if the layers should be thinner", p.id, design.unit.len(h), band.1 / 1e9, most / h / 1e9));
            }
        }
        // Regions with ports, then any reached from them by a signal via through a plane. A region
        // is meshed again when a neighbour turns out to feed it through more vias.
        // Meshing alone would take forever on a board typed in the wrong unit.
        let h = wave / cells;
        let (mut area, mut edge) = (0.0, 0.0);
        for p in design.shapes.iter().map(|s| s.outline.polygon()) {
            for (a, b) in p.iter().zip(p.iter().cycle().skip(1)) {
                area += 0.5 * (a[0] * b[1] - a[1] * b[0]);
                edge += (a[0] - b[0]).hypot(a[1] - b[1]);
            }
        }
        if area.abs() / (h * h) + edge / h > 20.0 * MAX_UNKNOWNS as f64 {
            return Err(format!("far too large: {:.0} mm2 of copper with {:.0} mm of edges, on a board where the shortest wavelength is {wave:.1} mm. Are the lengths in mm (or \"units\" set)?", area.abs(), edge));
        }
        // Vias are cut into cells no taller than wide, and every two heights take a table.
        let tall: f64 = design.stack.0.iter().map(|l| if let crate::stack::Layer::Diel { h, .. } = l { *h } else { 0.0 }).sum();
        if tall / h > 200.0 {
            return Err(format!("the stackup is {} thick, {:.0} of the shortest wavelengths on the board, too much to solve. Check h and units, or lower the top frequency", design.unit.len(tall), tall / wave));
        }
        let mesh = |set: &Settings| -> Result<Vec<(Region, Mesh)>, String> {
        let all = mesh::regions(&design);
        let mut seeds: Vec<usize> = vec![];
        let mut meshes: Vec<Option<(Mesh, Vec<usize>)>> = vec![None; all.len()];
        loop {
            let mut found = seeds.clone();
            for (r, slot) in all.iter().zip(&mut meshes) {
                if stop() {
                    return Err("cancelled".into());
                }
                let top = r.top.unwrap_or(0);
                let bottom = r.bottom.unwrap_or(usize::MAX);
                let mine: Vec<usize> = seeds.iter().copied().filter(|k| design.vias[*k].span.0 < bottom && design.vias[*k].span.1 > top).collect();
                let ported = design.ports.iter().any(|p| r.sheets.iter().any(|s| s.0 == p.layer));
                if (ported || !mine.is_empty()) && slot.as_ref().is_none_or(|m| m.1 != mine) {
                    let m = mesh::build(&design, r, set, &mine)?;
                    found.extend(&m.signal);
                    *slot = Some((m, mine));
                }
            }
            found.sort_unstable();
            found.dedup();
            if found == seeds {
                break;
            }
            seeds = found;
        }
        Ok(all.into_iter().zip(meshes).filter_map(|(r, m)| Some((r, m?.0))).collect())
        };
        let count = |r: &[(Region, Mesh)]| r.iter().map(|r| r.1.bases.len()).sum::<usize>();
        // Given settings mean this is the model of a single hole, which must not correct itself.
        let mut set = exact.unwrap_or(Settings { hmax: wave / cells, wave, strip, barrel, thrift: false });
        // A mesh with less detail away from the signals, for boards that would not run otherwise. It
        // comes first, as the usual one takes long to make for such boards: skip that where the
        // result is known to be too large. On boards that allow both, it is 0.6 of the size or more.
        let most = if fidelity == Fidelity::Sketch { USUAL.0 } else { USUAL.1 };
        let coarse = Settings { thrift: true, ..set };
        let spare = if exact.is_none() && fidelity != Fidelity::Signoff { mesh(&coarse).unwrap_or_default() } else { vec![] };
        let mut regions = if count(&spare) > 7 * most / 8 { vec![] } else { mesh(&set)? };
        let simple = !spare.is_empty() && (regions.is_empty() || count(&regions) > most);
        if simple {
            (set, regions) = (coarse, spare);
        }
        // Resonances of wide copper scatter by 0.3% on the usual cells and 0.1% on these. Lines do not
        // need them, but on a small board they cost next to nothing.
        if exact.is_none() && fidelity == Fidelity::Design && count(&regions) <= 2500 {
            let fine = Settings { hmax: wave / 24.0, ..set };
            let better = mesh(&fine)?;
            if count(&better) <= 2500 {
                (set, regions) = (fine, better);
            }
        }
        // A coil and a capacitor resonate with the copper between them, which a low band alone would
        // not have resolved: by up to 5% off in frequency.
        let few = |r: &[(Region, Mesh)]| count(r) as f64 <= 2500.0 * detail * detail;
        if let Some(span) = design.trap().filter(|_| exact.is_none() && fidelity != Fidelity::Sketch && few(&regions)) {
            for k in [2.0, 3.0, 4.5] {
                let fine = Settings { hmax: k * span / detail, ..set };
                if fine.hmax >= set.hmax {
                    break;
                }
                let better = mesh(&fine)?;
                if few(&better) {
                    (set, regions) = (fine, better);
                    break;
                }
            }
        }
        let unknowns = count(&regions);
        let edge = |c: &mesh::Cell| (0..3).map(|i| (0..3).map(|k| (c.v[i + 1][k] - c.v[i][k]).powi(2)).sum::<f64>().sqrt()).filter(|l| *l > 0.0).fold(f64::MAX, f64::min);
        // Measured on the test boards: errors above 0.3 dB at k h = 1.2e-6, none visible at 5e-6.
        let mut edges: Vec<f64> = regions.iter().flat_map(|r| &r.1.cells).map(edge).collect();
        edges.sort_by(f64::total_cmp);
        // A few slivers do no harm; typical small cells do.
        let floor = 6e-6 * C0 * 1e3 / (2.0 * PI) / edges.get(edges.len() / 50).copied().unwrap_or(1.0);
        let dropped = regions.iter().map(|r| r.1.dropped).sum();
        if unknowns > MAX_UNKNOWNS {
            return Err(format!("too large: {unknowns}{LIMIT}{MAX_UNKNOWNS}. Lower the top frequency, {}or leave out copper far from the ports", if fidelity == Fidelity::Sketch { "" } else { "use fidelity \"sketch\", " }));
        }
        let mut links: Vec<(usize, usize)> = regions.iter().flat_map(|r| r.1.links.iter().map(|l| (l.0, l.1))).collect();
        links.sort_unstable();
        links.dedup();
        let crossings = if exact.is_none() { Crossing::plan(&design, &links)? } else { vec![] };
        let rough = crossings.iter().filter(|c| c.2.is_none()).count();
        let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
        for v in regions.iter().flat_map(|r| &r.1.cells).flat_map(|c| c.v) {
            for k in 0..2 {
                (lo[k], hi[k]) = (lo[k].min(v[k]), hi[k].max(v[k]));
            }
        }
        let k0 = 2.0 * PI * band.1 / C0 * 1e-3;
        let plan = Plan::new(k0, k0 * er.sqrt(), [0.5 * (lo[0] + hi[0]), 0.5 * (lo[1] + hi[1])], 0.5 * (hi[0] - lo[0]).hypot(hi[1] - lo[1]));
        let kinds: std::collections::HashSet<String> = crossings.iter().filter_map(|c| c.2.as_ref().map(|l| format!("{l:?}"))).collect();
        // Far apart means long tables over distance and many directions, however little copper there is.
        let far = k0 * er.sqrt() * (hi[0] - lo[0]).hypot(hi[1] - lo[1]);
        // Lines as wide as the ports, solved on their own to calibrate them. Under wide copper they can
        // be larger than the board.
        let spare = std::sync::Arc::<crate::spare::Spare>::default();
        let mut lines: Vec<(&Port, f64, usize)> = vec![];
        let mut cal_of = vec![];
        for (k, p) in design.ports.iter().enumerate() {
            let Return::Layer(back) = p.back else {
                cal_of.push(None);
                continue;
            };
            let (_, m) = regions.iter().find(|r| !r.1.ports[k].is_empty()).ok_or(format!("port {}: could not connect it to the copper", p.id))?;
            let w = m.widths[k];
            let i = lines.iter().position(|l| l.0.layer == p.layer && l.2 == back && (l.1 / w - 1.0).abs() < 0.02);
            cal_of.push(Some(i.unwrap_or(lines.len())));
            if i.is_none() {
                lines.push((p, w, back));
            }
        }
        if stop() {
            return Err("cancelled".into());
        }
        let end = crate::compute::deadline();
        let cals = lines.par_iter().map(|(p, w, back)| {
            let _until = crate::compute::until(end);
            let mut c = Calibration::new(&design, p, *w, *back, band, &set)?;
            c.parts.iter_mut().for_each(|s| s.spare = spare.clone());
            Ok(c)
        }).collect::<Vec<Result<Calibration, String>>>().into_iter().collect::<Result<Vec<_>, _>>()?;
        let lines = cals.iter().flat_map(|c| &c.parts).map(|s| s.mesh.bases.len()).max().unwrap_or(0);
        let largest = unknowns.max(lines);
        // Kernels are tabulated for every two heights, from more wave numbers the thinner a layer is
        // next to all of them.
        let (mut tables, mut kept) = (0.0, 0.0);
        for (r, m) in &regions {
            let heights = m.cells.iter().map(|c| (c.center[2] * 1e6) as i64).collect::<std::collections::HashSet<_>>().len() as f64;
            let thin = r.media.iter().map(|l| l.0).fold(f64::MAX, f64::min);
            tables += 2.0 * heights * heights * (1200.0 + 500.0 * r.height() / thin);
            kept += 2.0 * heights * heights * (1200.0 + 8.0 * far);
        }
        let one = 32e-9 * ((largest as f64).powi(2) + kept);
        let at_once = if largest < AT_ONCE && band.0 < band.1 && takes(largest, 5.0 * one) < crate::compute::memory().max(crate::compute::ALWAYS) { 5 } else { 1 };
        let memory = takes(largest, one * at_once as f64) + 1.5e-6 * (design.ports.len() * plan.sphere.len()) as f64;
        let turns = (hi[0] - lo[0]).hypot(hi[1] - lo[1]) * er.sqrt() * (band.1 - band.0) / (C0 * 1e3);
        let seconds = Self::estimate(largest, 2.6e-6 * far * far + 5e-8 * tables) * if band.0 == band.1 { 1.0 } else { 14f64.max(8.0 + 3.0 * turns) } + 1.5 * kinds.len() as f64;
        let port = port_error(&cals, band.1);
        let gate = |memory: f64, peak: f64, seconds: f64, more: bool| gate(&Size { unknowns, simple, dropped, rough, memory, peak, more, seconds, floor, port });
        gate(memory, memory, seconds, !kinds.is_empty())?;
        let traces = design.ports.iter().zip(&cal_of).filter_map(|(p, c)| {
            let c: &Calibration = &cals[(*c)?];
            // Neighbours within four heights would change it.
            let inside = |poly: &[[f64; 2]]| crate::design::edge_distance(poly, p.at) < 0.02;
            let clear = 4.0 * (c.len[0] / 12.0) + c.width / 2.0;
            let alone = design.shapes.iter().filter(|s| s.layer == p.layer && !s.cut).all(|s| {
                let poly = s.outline.polygon();
                s.pour.is_none() && (inside(&poly) || crate::design::edge_distance(&poly, p.at) > clear)
            });
            alone.then_some((p.id, c.width, c.zc))
        }).collect();
        let (holes, gb) = Crossing::solve(&design, crossings, &set, stop, &|gb| gate(gb, memory.max(gb), 0.0, false))?;
        if gb > 0.0 {
            gate(memory, memory.max(gb), 0.0, false)?;
        }
        let solvers: Vec<Solver> = regions.into_iter().map(|(r, m)| {
            let mut s = Solver::new(design.clone(), r, m);
            s.spare = spare.clone();
            s
        }).collect();
        let open = |f: fn(&Region) -> Option<usize>| solvers.iter().any(|s| f(s.region()).is_none());
        let shut = [!open(|r| r.top), !open(|r| r.bottom)];
        Ok(Self { design, solvers, holes, cals, cal_of, unknowns, largest, traces, floor, tol, plan, shut, cells: wave / set.hmax, at_once })
    }

    /// Rough seconds per frequency, measured on a 12-core laptop, with those that the kernels take.
    fn estimate(unknowns: usize, kernels: f64) -> f64 {
        let n = unknowns as f64;
        let device = crate::gpu::device_for(unknowns).is_some();
        let slower = crate::compute::speedup(12) / crate::compute::speedup(crate::compute::threads());
        0.01 + slower * (kernels + 1.5e-8 * n * n + if device { 0.0 } else { 2.6e-12 * n * n * n }) + if device { 0.35e-12 * n * n * n } else { 0.0 }
    }

    fn solve(&self, f: f64) -> (Mat<c64>, Solution) {
        let n = self.design.ports.len();
        // Nodes: the ports, then every place a signal via crosses a plane.
        let mut links: Vec<(usize, usize)> = self.solvers.iter().flat_map(|s| s.mesh.links.iter().map(|l| (l.0, l.1))).collect();
        links.sort_unstable();
        links.dedup();
        let mut full = Mat::<c64>::zeros(n + links.len(), n + links.len());
        let w = 2.0 * PI * f;
        let boxes: Vec<ErrorBox> = beside(&self.cals, self.cals.iter().all(|c| c.small()), |c| c.solve(f));
        // Calibration multiplies all impedances by this. Parts have their true values, so
        // they go in divided by it. Holes were worked out for the mesh, before calibration.
        let scale = (self.cal_of.iter().map(|c| c.map_or(0.0, |c| boxes[c].scale.ln())).sum::<f64>() / n.max(1) as f64).exp();
        // Inductance or capacitance between two links: only within a crossing, on the same plane.
        let shared = |of: fn(&Crossing) -> &Mat<f64>, a: (usize, usize), b: (usize, usize)| {
            let x = if a.1 == b.1 { self.holes.iter().find(|x| x.vias.contains(&a.0) && x.vias.contains(&b.0)) } else { None };
            x.map_or(0.0, |x| {
                let at = |v: usize| x.vias.iter().position(|k| *k == v).unwrap();
                of(x)[(at(a.0), at(b.0))] / x.planes.len() as f64
            })
        };
        let mut found = vec![];
        for s in &self.solvers {
            let (mut y, cur) = s.solve(f, 1.0 / scale);
            let mut gap = Mat::<c64>::identity(y.nrows(), y.nrows());
            if !self.holes.is_empty() && !s.mesh.links.is_empty() {
                // Half the inductance on either side of the plane.
                let id = |k: usize| k.checked_sub(n).map(|k| (s.mesh.links[k].0, s.mesh.links[k].1));
                let z = Mat::from_fn(y.nrows(), y.nrows(), |i, j| match (id(i), id(j)) {
                    (Some(a), Some(b)) => c64::new(0.0, w * 0.5 * shared(|x| &x.l, a, b)),
                    _ => c64::ZERO,
                });
                let m = Mat::<c64>::identity(y.nrows(), y.nrows()) + &y * &z;
                y = m.partial_piv_lu().solve(&y);
                gap -= z * &y;
            }
            let at: Vec<usize> = (0..n).chain(s.mesh.links.iter().map(|l| n + links.binary_search(&(l.0, l.1)).unwrap())).collect();
            for (i, a) in at.iter().enumerate() {
                for (j, b) in at.iter().enumerate() {
                    full[(*a, *b)] += y[(i, j)];
                }
            }
            found.push((cur, gap, at));
        }
        // The hole has one voltage seen from both sides, and no current stays in it.
        let mut y = full.submatrix(0, 0, n, n).to_owned();
        // Voltages at all nodes for 1 V at each port.
        let mut nodes = Mat::from_fn(n + links.len(), n, |i, j| if i == j { ONE } else { c64::ZERO });
        if !links.is_empty() {
            let k = links.len();
            let mut inner = full.submatrix(n, n, k, k).to_owned();
            for i in 0..k {
                for j in 0..k {
                    inner[(i, j)] += c64::new(0.0, w * shared(|x| &x.c, links[i], links[j]));
                }
            }
            let v = inner.partial_piv_lu().solve(full.submatrix(n, 0, k, n));
            y -= full.submatrix(0, n, n, k) * &v;
            nodes.submatrix_mut(n, 0, k, n).copy_from(-v);
        }
        let e: Vec<Two> = self.cal_of.iter().map(|c| c.map_or([ONE, c64::ZERO, c64::ZERO, ONE], |c| boxes[c].chain)).collect();
        let id = |i: usize, j: usize| if i == j { ONE } else { c64::ZERO };
        let left = Mat::from_fn(n, n, |i, j| id(i, j) * e[i][3] - y[(i, j)] * e[j][1]);
        let right = Mat::from_fn(n, n, |i, j| y[(i, j)] * e[j][0] - id(i, j) * e[i][2]);
        let meshed = y;
        let y = left.partial_piv_lu().solve(&right);
        let r: Vec<f64> = self.design.ports.iter().map(|p| p.z0.sqrt()).collect();
        let yn = Mat::from_fn(n, n, |i, j| y[(i, j)] * (r[i] * r[j]));
        let (a, b) = (Mat::from_fn(n, n, |i, j| id(i, j) + yn[(i, j)]), Mat::from_fn(n, n, |i, j| id(i, j) - yn[(i, j)]));
        let s = a.partial_piv_lu().solve(&b);
        // Behind the calibration, for a unit wave into port j.
        let raw = Mat::from_fn(n, n, |i, j| e[i][0] * (id(i, j) + s[(i, j)]) * r[i] + e[i][1] * (id(i, j) - s[(i, j)]) / r[i]);
        let nodes = nodes * &raw;
        let parts = found.into_iter().map(|(cur, gap, at)| {
            let v = Mat::from_fn(at.len(), n, |i, j| nodes[(at[i], j)]);
            (cur, gap * v)
        }).collect();
        let amps = meshed * &raw;
        (y, Solution { s, parts, raw: (raw, amps) })
    }

    /// Error in S at `f` from ports radiating at each other, which calibration cannot tell from the
    /// design. Lossless lines of six lengths on two layers gain or lose up to this much.
    pub fn port_error(&self, f: f64) -> f64 {
        port_error(&self.cals, f)
    }

    /// Admittance at the ports with their own parasitics removed.
    pub fn admittance(&self, f: f64) -> Mat<c64> {
        self.solve(f).0
    }

    #[cfg(test)]
    pub fn scattering(&self, f: f64) -> Mat<c64> {
        self.solve(f).1.s
    }

    /// A few random sums of all currents, for a unit wave into each port. A resonator that ports barely
    /// reach hardly shows in S until its very peak, but its currents tell from afar.
    fn probes(&self, x: &Solution) -> Vec<c64> {
        const SUMS: usize = 6;
        let mut out = vec![];
        let mut seed = 1u64;
        for (cur, v) in &x.parts {
            let mut sums = Mat::<c64>::zeros(SUMS, cur.ncols());
            for i in 0..cur.nrows() {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                for k in 0..SUMS {
                    let sign = if seed >> (40 + k) & 1 == 0 { 1.0 } else { -1.0 };
                    for j in 0..cur.ncols() {
                        sums[(k, j)] += cur[(i, j)] * sign;
                    }
                }
            }
            let per = 1.0 / (cur.nrows().max(1) as f64).sqrt();
            let sums = sums * v;
            out.extend((0..sums.ncols()).flat_map(|j| (0..SUMS).map(move |k| (k, j))).map(|(k, j)| sums[(k, j)] * (per * self.design.ports[j].z0.sqrt())));
        }
        out
    }

    /// Radiated and guided fields for a unit wave into each port.
    fn fields(&self, f: f64, x: &Solution) -> Vec<Fields> {
        let n = self.design.ports.len();
        let mut out: Vec<Fields> = (0..n).map(|j| Fields { volts: x.raw.0.col(j).iter().copied().collect(), amps: x.raw.1.col(j).iter().copied().collect(), ..Default::default() }).collect();
        for (s, (cur, v)) in self.solvers.iter().zip(&x.parts) {
            let media = s.media(f);
            let kmax = media.layers.iter().map(|l| l.1.re).fold(1.0, f64::max).sqrt() * 2.0 * PI * f / C0 * 1e-3;
            s.sources(&(cur * v), kmax).send(&media, f, &self.plan, &mut out);
        }
        out
    }

    #[cfg(test)]
    pub fn sweep(&self, band: (f64, f64), stop: &dyn Fn() -> bool) -> Option<Sweep> {
        self.sweep_until(band, stop, None).ok()
    }

    /// Where a coil and a capacitor on the board resonate, wherever they are: so sharply that a wide
    /// sweep may pass by.
    fn tuned(&self, band: (f64, f64)) -> Vec<f64> {
        let of = |pick: fn(&crate::design::Element) -> Option<f64>| self.design.parts.iter().filter_map(move |p| pick(&p.element)).collect::<Vec<f64>>();
        let (l, c) = (of(|e| if let crate::design::Element::L { h, .. } = e { Some(*h) } else { None }), of(|e| if let crate::design::Element::C { f, .. } = e { Some(*f) } else { None }));
        // Few points make a sketch, and coils also resonate with their pads, which have some 0.3 pF.
        let pads: Vec<f64> = if self.cells < 15.0 { c.iter().map(|c| c + 0.3e-12).chain([0.3e-12]).collect() } else { vec![] };
        let c = [c, pads].concat();
        let mut out: Vec<f64> = l.iter().flat_map(|l| c.iter().map(move |c| 0.5 / PI / (l * c).sqrt())).filter(|f| *f > band.0 && *f < band.1).collect();
        out.sort_by(f64::total_cmp);
        out.dedup_by(|b, a| *b < 1.03 * *a);
        out
    }

    /// Solve at a few frequencies, fit, and add points where successive fits disagree. Past the
    /// deadline it settles for what it has.
    pub fn sweep_until(&self, band: (f64, f64), stop: &dyn Fn() -> bool, deadline: Option<std::time::Instant>) -> Result<Sweep, String> {
        let n = self.design.ports.len();
        let flat = |m: Mat<c64>| (0..n * n).map(|k| m[(k / n, k % n)]).collect::<Vec<_>>();
        let (f0, f1) = band;
        let mut fs: Vec<f64> = vec![];
        let mut ys: Vec<Vec<c64>> = vec![];
        let mut far: Vec<Vec<Fields>> = vec![];
        let one = |f: f64| {
            let x = self.solve(f).1;
            if (0..n * n).any(|k| !x.s[(k / n, k % n)].norm().is_finite()) {
                return Err(format!("no valid result at {} GHz; check part values and port impedances", f / 1e9));
            }
            let far = self.fields(f, &x);
            let probes = self.probes(&x);
            Ok::<_, String>((flat(x.s).into_iter().chain(probes).collect(), far))
        };
        let first: Vec<f64> = if f1 / f0 - 1.0 < 1e-9 { vec![f0] } else { (0..5).map(|k| 0.5 * (f0 + f1) - 0.5 * (f1 - f0) * (PI * k as f64 / 4.0).cos()).collect() };
        // Small systems keep few threads busy, so take these all at once.
        for fs_now in first.chunks(self.at_once) {
            if stop() {
                return Err("cancelled".into());
            }
            for (f, r) in fs_now.iter().zip(beside(fs_now, true, |f| one(*f))) {
                let (y, e) = r?;
                ys.push(y);
                far.push(e);
                fs.push(*f);
            }
        }
        if first.len() == 1 {
            let fit = Rational::fit(&fs, &ys);
            return Ok(Sweep { far: Far::new(&fit, &fs, far, self.plan.sphere), fit: fit.first(n * n), samples: fs, err: 0.0 });
        }
        let mut grid: Vec<f64> = (0..=400).map(|i| f0 + (f1 - f0) * i as f64 / 400.0).collect();
        let mut tuned = self.tuned(band);
        let plain = tuned.is_empty();
        // Compare fits with and without the newest point.
        let mut last = Rational::fit(&fs[..4], &ys[..4]);
        let mut fit = Rational::fit(&fs, &ys);
        let mut calm = 0;
        loop {
            let gap = |f: f64| {
                let (a, b) = (fit.eval(f), last.eval(f));
                let most = |a: &[c64], b: &[c64]| a.iter().zip(b).map(|(a, b)| (a - b).norm()).fold(0.0, f64::max);
                most(&a[..n * n], &b[..n * n]).max(PROBE * most(&a[n * n..], &b[n * n..]))
            };
            let room = (f1 - f0) / 400.0;
            let (mut f, err) = grid.iter().filter(|f| fs.iter().all(|s| (*s - **f).abs() > if plain { room } else { room.min(0.004 * **f) })).map(|f| (*f, gap(*f))).fold((f0, 0.0), |b, x| if x.1 > b.1 { x } else { b });
            calm = if err < self.tol { calm + 1 } else { 0 };
            // Once all else is settled, look where a resonance would be sharp.
            let look = calm >= 2 && err > 0.0 && fs.len() < 120;
            tuned.retain(|t| !look || fs.iter().all(|s| (s / t - 1.0).abs() > 0.02));
            if let Some(t) = tuned.first().filter(|_| look && deadline.is_none_or(|t| std::time::Instant::now() < t)) {
                f = *t;
                grid.extend([-0.08, -0.04, -0.02, -0.01, -0.005, 0.005, 0.01, 0.02, 0.04, 0.08].map(|k| t * (1.0 + k)).into_iter().filter(|f| *f > f0 && *f < f1));
            } else if calm >= 2 || fs.len() >= 120 || deadline.is_some_and(|t| std::time::Instant::now() > t) || err == 0.0 {
                return Ok(Sweep { far: Far::new(&fit, &fs, far, self.plan.sphere), fit: fit.first(n * n), samples: fs, err });
            }
            if stop() {
                return Err("cancelled".into());
            }
            let (y, e) = one(f)?;
            ys.push(y);
            far.push(e);
            fs.push(f);
            last = std::mem::replace(&mut fit, Rational::fit(&fs, &ys));
        }
    }
}

fn port_error(cals: &[Calibration], f: f64) -> f64 {
    cals.iter().map(|c| 25.0 * (c.h * f / (C0 * 1e3)).powi(2)).fold(0.0, f64::max)
}

/// Far fields of every port, carried between frequencies by the poles of the S-parameters.
pub struct Far {
    pub power: Power,
    /// Per port and support frequency of the fit.
    pub pattern: Vec<Vec<Vec<[c64; 2]>>>,
    pub sphere: Sphere,
}

/// Power taken in, radiated and guided for a unit wave into each port: per port, products of the
/// fields at each pair of support frequencies.
#[derive(Clone, Serialize, Deserialize, Default)]
pub struct Power {
    #[serde(with = "rows")]
    taken: Vec<Vec<c64>>,
    #[serde(with = "rows")]
    radiated: Vec<Vec<c64>>,
    #[serde(with = "rows")]
    guided: Vec<Vec<c64>>,
}

impl Far {
    fn new(fit: &Rational, samples: &[f64], fields: Vec<Vec<Fields>>, sphere: Sphere) -> Self {
        let at: Vec<&Vec<Fields>> = fit.x.iter().map(|x| &fields[samples.iter().position(|f| f == x).unwrap()]).collect();
        let ports = fields[0].len();
        type Pick = fn(&Fields) -> &Vec<c64>;
        let gram = |l: Pick, r: Pick| {
            (0..ports).map(|p| at.iter().flat_map(|a| at.iter().map(move |b| l(&a[p]).iter().zip(r(&b[p])).map(|(a, b)| a.conj() * b).sum::<c64>())).collect()).collect()
        };
        let power = Power { taken: gram(|f| &f.volts, |f| &f.amps), radiated: gram(|f| &f.radiated, |f| &f.radiated), guided: gram(|f| &f.guided, |f| &f.guided) };
        Self { power, pattern: (0..ports).map(|p| at.iter().map(|a| a[p].sphere.clone()).collect()).collect(), sphere }
    }
}

impl Power {
    /// Watts taken in, radiated and guided per watt sent into the port, before calibration.
    pub fn eval(&self, fit: &Rational, f: f64, port: usize) -> [f64; 3] {
        let c = fit.weights(f);
        let m = c.len();
        [&self.taken, &self.radiated, &self.guided].map(|g| g.get(port).map_or(0.0, |g| (0..m * m).map(|k| (c[k / m].conj() * g[k] * c[k % m]).re).sum()))
    }
}

/// Vector-valued rational interpolant in barycentric form (AAA with every sample a candidate).
#[derive(Clone, Serialize, Deserialize)]
pub struct Rational {
    x: Vec<f64>,
    #[serde(with = "pairs")]
    w: Vec<c64>,
    #[serde(with = "rows")]
    y: Vec<Vec<c64>>,
}

mod pairs {
    use super::*;
    pub fn serialize<S: serde::Serializer>(v: &[c64], s: S) -> Result<S::Ok, S::Error> {
        v.iter().map(|c| [c.re, c.im]).collect::<Vec<_>>().serialize(s)
    }
    pub fn deserialize<'d, D: serde::Deserializer<'d>>(d: D) -> Result<Vec<c64>, D::Error> {
        Ok(Vec::<[f64; 2]>::deserialize(d)?.iter().map(|c| c64::new(c[0], c[1])).collect())
    }
}

mod rows {
    use super::*;
    pub fn serialize<S: serde::Serializer>(v: &[Vec<c64>], s: S) -> Result<S::Ok, S::Error> {
        v.iter().map(|r| r.iter().map(|c| [c.re, c.im]).collect::<Vec<_>>()).collect::<Vec<_>>().serialize(s)
    }
    pub fn deserialize<'d, D: serde::Deserializer<'d>>(d: D) -> Result<Vec<Vec<c64>>, D::Error> {
        Ok(Vec::<Vec<[f64; 2]>>::deserialize(d)?.iter().map(|r| r.iter().map(|c| c64::new(c[0], c[1])).collect()).collect())
    }
}

impl Rational {
    /// Whether both say the same up to rounding.
    pub fn agrees(&self, other: &Self) -> bool {
        self.x.len() == other.x.len()
            && self.x.iter().zip(&other.x).all(|(a, b)| (a - b).abs() <= 1e-9 * a.abs())
            && self.y.iter().flatten().zip(other.y.iter().flatten()).all(|(a, b)| (a - b).norm() < 1e-7)
    }

    pub fn fit(xs: &[f64], ys: &[Vec<c64>]) -> Self {
        let n = xs.len();
        let m = n.div_ceil(2);
        // Half the samples (evenly spread) are interpolated, the rest fix the weights.
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|a, b| xs[*a].total_cmp(&xs[*b]));
        let (sup, rest): (Vec<_>, Vec<_>) = order.iter().enumerate().partition(|(k, _)| k % 2 == 0);
        let sup: Vec<usize> = sup.into_iter().map(|p| *p.1).collect();
        let rest: Vec<usize> = rest.into_iter().map(|p| *p.1).collect();
        debug_assert_eq!(sup.len(), m);
        let x: Vec<f64> = sup.iter().map(|i| xs[*i]).collect();
        let y: Vec<Vec<c64>> = sup.iter().map(|i| ys[*i].clone()).collect();
        let q = ys[0].len();
        let scale = xs.iter().fold(0f64, |a, b| a.max(b.abs()));
        let w = if rest.is_empty() {
            vec![ONE; m]
        } else {
            // Loewner matrix times its adjoint, smallest eigenvector.
            // With one value per sample it is a row short of the square that the last vector needs.
            let l = Mat::from_fn((rest.len() * q).max(m), m, |r, c| {
                if r >= rest.len() * q {
                    return c64::ZERO;
                }
                let (i, k) = (rest[r / q], r % q);
                (ys[i][k] - y[c][k]) / ((xs[i] - x[c]) / scale)
            });
            // The full one would keep a square matrix as tall as this one: 16 GB for 100 ports.
            let svd = l.thin_svd().unwrap();
            let v = svd.V();
            (0..m).map(|c| v[(c, m - 1)]).collect()
        };
        Self { x, w, y }
    }

    /// Whether it holds `n` values at each point, as one read from a file may not.
    pub fn holds(&self, n: usize) -> bool {
        !self.x.is_empty() && self.w.len() == self.x.len() && self.y.len() == self.x.len() && self.y.iter().all(|y| y.len() == n)
    }

    /// Only the first `n` values.
    fn first(mut self, n: usize) -> Self {
        self.y.iter_mut().for_each(|y| y.truncate(n));
        self
    }

    /// Share of each support point in the value at `f`.
    pub fn weights(&self, f: f64) -> Vec<c64> {
        if let Some(k) = self.x.iter().position(|x| (x - f).abs() < 1e-9 * f.abs()) {
            return (0..self.x.len()).map(|i| if i == k { ONE } else { c64::ZERO }).collect();
        }
        let c: Vec<c64> = self.x.iter().zip(&self.w).map(|(x, w)| w / (f - x)).collect();
        let den: c64 = c.iter().sum();
        c.iter().map(|c| c / den).collect()
    }

    pub fn eval(&self, f: f64) -> Vec<c64> {
        if let Some(k) = self.x.iter().position(|x| (x - f).abs() < 1e-9 * f.abs()) {
            return self.y[k].clone();
        }
        let c: Vec<c64> = self.x.iter().zip(&self.w).map(|(x, w)| w / (f - x)).collect();
        let den: c64 = c.iter().sum();
        (0..self.y[0].len()).map(|k| c.iter().zip(&self.y).map(|(c, y)| c * y[k]).sum::<c64>() / den).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn micro(w: f64, len: f64, h: f64) -> Design {
        Design::parse(&json!({"stackup":[{"copper":"top","t":0.001},{"er":4.3,"tand":0.02,"h":h},{"copper":"gnd","plane":true}],
            "copper":[{"layer":"top","path":[[0,0],[len,0]],"width":w}],
            "ports":[{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[len,0],"layer":"top","ref":"gnd"}]})).unwrap()
    }

    /// Two patches joined by a thin line resonate at 2.04 GHz, with a peak of -21 dB between ports some
    /// way off. In S alone nothing hints at it, and whether a sample fell near it was luck.
    #[test]
    fn sweeps_find_weakly_coupled_resonances() {
        for gap in [0.5, 1.0, 2.0] {
            let d = json!({"stackup":[{"copper":"top"},{"er":3.38,"tand":0.0022,"h":0.813},{"copper":"gnd","plane":true}],
                "copper":[{"layer":"top","rect":[0,-0.19,20,0.19]},{"layer":"top","rect":[-4,-2,0,2]},{"layer":"top","rect":[20,-2,24,2]},
                    {"layer":"top","path":[[-14,0],[-4.0-gap,0]],"width":1.87},{"layer":"top","path":[[24.0+gap,0],[34,0]],"width":1.87}],
                "ports":[{"id":1,"at":[-14,0],"layer":"top","ref":"gnd"},{"id":2,"at":[34,0],"layer":"top","ref":"gnd"}]});
            for top in [3.0, 3.5, 4.0, 4.5, 5.4, 7.0] {
                let band = (1e9, top * 1e9);
                let m = Model::new(Design::parse(&d).unwrap(), band, Fidelity::Sketch).unwrap();
                let w = m.sweep(band, &|| false).unwrap();
                let (f, peak) = (0..=4000).map(|k| 1.8e9 + 0.4e9 * k as f64 / 4000.0).map(|f| (f, w.fit.eval(f)[1].norm())).fold((0.0, 0.0), |a, b| if b.1 > a.1 { b } else { a });
                let real = m.scattering(f)[(1, 0)].norm();
                println!("gap {gap}, to {top} GHz: {} points, peak {:.1} dB at {:.4} GHz, solved there {:.1} dB", w.samples.len(), 20.0 * peak.log10(), f / 1e9, 20.0 * real.log10());
                assert!((peak - real).abs() < 0.1 * real + 1e-4 && (1.95e9..2.1e9).contains(&f));
            }
        }
    }

    /// Without loss, what enters the ports must leave as radiation or guided waves. The two sides come
    /// from separate calculations: circuit quantities at the ports and fields far away.
    #[test]
    fn power_balance_without_loss() {
        let top = |er: f64, h: f64| json!([{"copper":"top"},{"er":er,"h":h},{"copper":"gnd","plane":true}]);
        let patch = json!([{"layer":"top","rect":[-6.7,-8.0,6.7,8.0]},{"layer":"top","path":[[0,-12],[0,-8]],"width":2.0}]);
        let port = json!([{"id":1,"at":[0,-12],"layer":"top","ref":"gnd"}]);
        let cases = [
            ("patch, thin", json!({"stackup":top(3.66, 1.5),"copper":patch,"ports":port}), 5.5e9),
            ("patch, thick and dense", json!({"stackup":top(9.8, 2.5),"copper":patch,"ports":port}), 4.0e9),
            ("patch under a cover", json!({"stackup":[{"er":6.0,"h":1.0,"mask":true},{"copper":"top"},{"er":2.2,"h":1.5},{"copper":"gnd","plane":true}],"copper":patch,"ports":port}), 5.0e9),
            ("monopole with a hat", json!({"stackup":top(4.0, 6.0),"copper":[{"layer":"top","path":[[0,0],[6,0]],"width":1.0}],
                "vias":[{"at":[5.5,0],"drill":0.6,"net":"GND"}],"ports":[{"id":1,"at":[0,0],"layer":"top","ref":"gnd"}]}), 4.0e9),
            ("dipole on a bare board", json!({"stackup":[{"copper":"top"},{"er":4.0,"h":1.6},{"copper":"bot"}],
                "copper":[{"layer":"top","path":[[-14,0],[-0.5,0]],"width":1.0},{"layer":"top","path":[[0.5,0],[14,0]],"width":1.0}],
                "ports":[{"id":1,"at":[-0.5,0],"layer":"top","to":[0.5,0]}]}), 4.0e9),
            ("dipole across a board", json!({"stackup":[{"copper":"top"},{"er":4.0,"h":3.0},{"copper":"bot"}],
                "copper":[{"layer":"top","path":[[-14,0],[-0.5,0]],"width":1.0},{"layer":"top","path":[[0.5,0],[3,0]],"width":1.0},{"layer":"bot","path":[[3,0],[14,0]],"width":1.0}],
                "vias":[{"at":[2.6,0],"drill":0.4,"pad":0.8}],"ports":[{"id":1,"at":[-0.5,0],"layer":"top","to":[0.5,0]}]}), 4.0e9),
            ("strip between planes", json!({"stackup":[{"copper":"g1","plane":true},{"er":3.0,"h":1.0},{"copper":"in"},{"er":3.0,"h":2.0},{"copper":"g2","plane":true}],
                "copper":[{"layer":"in","path":[[0,0],[14,0]],"width":1.0}],"ports":[{"id":1,"at":[0,0],"layer":"in","ref":"g1"}]}), 4.0e9),
            ("through a plane", json!({"stackup":[{"copper":"top"},{"er":3.0,"h":1.0},{"copper":"g","plane":true},{"er":5.0,"h":1.0},{"copper":"bot"}],
                "copper":[{"layer":"top","path":[[-6,0],[0,0]],"width":1.0},{"layer":"bot","path":[[0,0],[12,0]],"width":3.0}],"vias":[{"at":[0,0],"drill":0.4,"pad":0.8}],
                "ports":[{"id":1,"at":[-6,0],"layer":"top","ref":"g"}]}), 5.0e9),
        ];
        for (name, v, f) in cases {
            let mut d = Design::parse(&v).unwrap_or_else(|e| panic!("{name}: {e}"));
            for l in &mut d.stack.0 {
                if let crate::stack::Layer::Copper { sigma, .. } = l {
                    *sigma = 1e20;
                }
            }
            let via = !d.vias.is_empty();
            let m = Model::new(d, (f, f), Fidelity::Design).unwrap_or_else(|e| panic!("{name}: {e}"));
            let w = m.sweep((f, f), &|| false).unwrap();
            let [taken, rad, guided] = w.far.power.eval(&w.fit, f, 0);
            println!("{name}: in {taken:.4}, radiated {rad:.4}, guided {guided:.4}, ratio {:.4}", (rad + guided) / taken);
            // Vias are copper whatever the stackup says, and lose up to a percent here.
            assert!(((rad + guided) / taken - 1.0).abs() < if via { 0.015 } else { 0.007 }, "{name}");
        }
    }

    /// Powers and fields read between the solved frequencies against solving there.
    #[test]
    fn far_fields_follow_the_sweep() {
        let d = Design::parse(&json!({"stackup":[{"copper":"top"},{"er":3.66,"tand":0.004,"h":1.5},{"copper":"gnd","plane":true}],
            "copper":[{"layer":"top","rect":[-6.7,-8.0,6.7,8.0]},{"layer":"top","path":[[2.5,-14],[2.5,-8]],"width":2.0}],
            "ports":[{"id":1,"at":[2.5,-14],"layer":"top","ref":"gnd"}]})).unwrap();
        let m = Model::new(d, (4e9, 7e9), Fidelity::Design).unwrap();
        let w = m.sweep((4e9, 7e9), &|| false).unwrap();
        let mut worst = 0f64;
        for k in 0..23 {
            let f = 4.07e9 + 0.13e9 * k as f64;
            let one = m.sweep((f, f), &|| false).unwrap();
            let (a, b) = (w.far.power.eval(&w.fit, f, 0), one.far.power.eval(&one.fit, f, 0));
            worst = a.iter().zip(&b).map(|(a, b)| (a - b).abs()).fold(worst, f64::max);
            let c = w.fit.weights(f);
            let (mut off, mut peak) = (0f64, 0f64);
            for (i, e) in one.far.pattern[0][0].iter().enumerate() {
                for q in 0..2 {
                    let x: c64 = c.iter().zip(&w.far.pattern[0]).map(|(c, p)| c * p[i][q]).sum();
                    off = off.max((x - e[q]).norm());
                    peak = peak.max(e[q].norm());
                }
            }
            println!("{:.2} GHz: taken {:.4}/{:.4} radiated {:.4}/{:.4} guided {:.4}/{:.4}, field off {:.4} of {peak:.3}", f / 1e9, a[0], b[0], a[1], b[1], a[2], b[2], off);
            worst = worst.max(off);
        }
        assert!(worst < 0.01, "{worst}");
    }

    /// With loss, against the cross-section solver, an independent method.
    #[test]
    fn calibrated_line_matches_cross_section_solver() {
        for (w, h) in [(1.5, 0.8), (0.4, 0.2), (3.0, 1.6)] {
            let d = micro(w, 23.0, h);
            let m = Model::new(d.clone(), (1e9, 3e9), Fidelity::Design).unwrap();
            for f in [1e9, 3e9] {
                let l = line::analyze(&d.stack, &Geometry { layer: "top".into(), w, ..Default::default() }, f).unwrap();
                let line::Modes::Single(t) = l.modes else { panic!() };
                let g = m.cals[0].solve(f).gamma;
                let e = (g.im / (2.0 * PI * f / C0 * 1e-3)).powi(2);
                let (loss, want) = (g.re * 8.686, t.loss_c + t.loss_d);
                println!("w {w} {f:.0e}: eeff {e:.4} vs {:.4}, loss {loss:.5} vs {want:.5} dB/mm", t.eeff);
                assert!((e / t.eeff - 1.0).abs() < 0.015 && (loss / want - 1.0).abs() < 0.1);
            }
        }
    }

    /// Without loss or dielectric any line has eeff = 1 exactly; with dielectric, the cross-section
    /// solver is the independent reference.
    #[test]
    fn lossless_line_is_exact_in_air_and_close_on_a_board() {
        for (er, tol) in [(1.0, 0.006), (4.3, 0.01)] {
            for (w, h) in [(1.5, 0.8), (0.4, 0.2)] {
                let mut d = micro(w, 23.0, h);
                for l in &mut d.stack.0 {
                    match l {
                        crate::stack::Layer::Copper { sigma, rough_um, .. } => (*sigma, *rough_um) = (1e14, 0.0),
                        crate::stack::Layer::Diel { mat, .. } => (mat.er, mat.tand) = (er, 0.0),
                    }
                }
                let m = Model::new(d.clone(), (3e8, 3e9), Fidelity::Design).unwrap();
                for f in [3e8, 1e9, 3e9] {
                    let l = line::analyze(&d.stack, &Geometry { layer: "top".into(), w, ..Default::default() }, f).unwrap();
                    let line::Modes::Single(t) = l.modes else { panic!() };
                    let k = 2.0 * PI * f / C0 * 1e-3;
                    let e = (m.cals[0].solve(f).gamma.im / k).powi(2);
                    let a = chain(&m.admittance(f));
                    let z = (a[1] / a[2]).sqrt().re;
                    println!("er {er} w {w} f {f:.0e}: eeff {e:.4} vs {:.4}, Zc {z:.2} vs {:.2}", t.eeff, t.z);
                    assert!((e / t.eeff - 1.0).abs() < tol && (z / t.z - 1.0).abs() < 0.03);
                }
            }
        }
    }

    /// On a thick layer the ports' own reactance is large and they radiate. The first must not leak
    /// into the impedance scale that lumped parts are divided by; the second stays within the
    /// error that results state.
    #[test]
    fn thick_layers_calibrate_cleanly() {
        for f in [1e9, 3e9, 5e9] {
            for len in [45.0, 60.0, 75.0] {
                let v = json!({"stackup":[{"copper":"top","sigma":1e15},{"er":2.2,"tand":0,"h":1.55},{"copper":"gnd","plane":true,"sigma":1e15}],
                    "copper":[{"layer":"top","net":"A","path":[[0,0],[len,0]],"width":4.8}],
                    "ports":[{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[len,0],"layer":"top","ref":"gnd"}]});
                let m = Model::new(Design::parse(&v).unwrap(), (f, f), Fidelity::Design).unwrap();
                let (b, s) = (m.cals[0].solve(f), m.scattering(f));
                let kept = (s[(0, 0)].norm_sqr() + s[(1, 0)].norm_sqr()).sqrt();
                println!("{:.0} GHz, {len} mm: scale {:.4}, wave kept {kept:.4}, stated error {:.4}", f / 1e9, b.scale, m.port_error(f));
                assert!((b.scale - 1.0).abs() < 0.01 && (kept - 1.0).abs() < 0.002 + m.port_error(f));
            }
        }
    }

    /// Whatever the mesh size, ports stay connected and nothing creates power.
    #[test]
    fn every_mesh_size_is_sane() {
        for b in ["stub_notch", "hairpin", "branchline", "patch", "line50", "cpwg_fence", "usb_pair"] {
            let d = Design::parse(&crate::design::read(&format!("tests/boards/{b}/design.json")).unwrap()).unwrap();
            for top in [1e8, 2.7e8, 4e8, 7.3e8, 1.1e9, 1.9e9, 3.1e9] {
                for fid in [Fidelity::Sketch, Fidelity::Design] {
                    let m = Model::new(d.clone(), (top, top), fid).unwrap_or_else(|e| panic!("{b} {top:e} {fid:?}: {e}"));
                    let s = m.scattering(top);
                    let n = s.nrows();
                    let g = s.singular_values().unwrap()[0];
                    assert!(g < 1.003, "{b} {top:e} {fid:?}: gain {g}");
                    // A line at low frequency passes nearly everything.
                    if top < 3e8 && b != "hairpin" && b != "branchline" && n > 1 {
                        let best = (1..n).map(|i| s[(i, 0)].norm()).fold(0.0, f64::max);
                        assert!(best > 0.95, "{b} {top:e} {fid:?}: {best}");
                    }
                }
            }
        }
    }

    #[test]
    #[ignore]
    fn corpus() {
        for b in ["stub_notch", "hairpin", "branchline", "patch", "line50", "usb_pair", "cpwg_fence", "gnss_frontend", "subghz_radio", "array2x2", "iot_module", "ifa", "digital4"] {
            let t = std::time::Instant::now();
            let d = Design::parse(&crate::design::read(&format!("tests/boards/{b}/design.json")).unwrap()).unwrap();
            let Some(band) = d.sweep else { println!("{b}: no sweep"); continue };
            let m = match Model::new(d, band, Fidelity::Design) {
                Ok(m) => m,
                Err(e) => { println!("{b}: {e}"); continue }
            };
            let t1 = t.elapsed();
            let f = (band.0 * band.1).sqrt();
            let s = m.scattering(f);
            let n = s.nrows();
            let rec = (0..n).flat_map(|i| (0..n).map(move |j| (i, j))).map(|(i, j)| (s[(i, j)] - s[(j, i)]).norm()).fold(0.0, f64::max);
            let gain = (0..n).map(|j| (0..n).map(|i| s[(i, j)].norm_sqr()).sum::<f64>()).fold(0.0, f64::max);
            println!("{b}: {} unknowns, setup {t1:.2?}, one point {:.2?}, |S1x| {:?}, reciprocity {rec:.0e}, power {gain:.4}", m.unknowns, t.elapsed() - t1, (0..n).map(|i| (s[(i, 0)].norm() * 1000.0).round() / 1000.0).collect::<Vec<_>>());
        }
    }

    /// Directional coupling of parallel lines against even and odd modes of the cross-section
    /// solver: |S31| peaks at (Ze - Zo) / (Ze + Zo). Thin copper on both sides.
    #[test]
    fn coupled_lines_match_theory() {
        for s in [0.3, 0.8] {
            let (w, len, y) = (1.0, 17.0, (1.0 + s) / 2.0);
            let ends = [[0.0, y], [len, y], [0.0, -y], [len, -y]];
            let ports: Vec<_> = ends.iter().enumerate().map(|(i, p)| json!({"id": i + 1, "at": p, "layer": "top", "ref": "gnd"})).collect();
            let d = Design::parse(&json!({"stackup":[{"copper":"top","t":0.0005},{"er":3.66,"tand":0.001,"h":0.508},{"copper":"gnd","plane":true}],
                "copper":[{"layer":"top","path":[[0,y],[len,y]],"width":w},{"layer":"top","path":[[0,-y],[len,-y]],"width":w}], "ports": ports})).unwrap();
            let l = line::analyze(&d.stack, &Geometry { layer: "top".into(), w, s: Some(s), ..Default::default() }, 2.6e9).unwrap();
            let line::Modes::Pair { odd, even } = l.modes else { panic!() };
            let want = (even.z - odd.z) / (even.z + odd.z);
            for fid in [Fidelity::Design, Fidelity::Signoff] {
                let m = Model::new(d.clone(), (2e9, 3.4e9), fid).unwrap();
                let got = [2.4e9, 2.6e9, 2.8e9].iter().map(|f| m.scattering(*f)[(2, 0)].norm()).fold(0.0, f64::max);
                println!("s {s} {fid:?}: coupling {got:.4} vs {want:.4}");
                assert!((got / want - 1.0).abs() < 0.08);
            }
        }
    }

    /// Half-wave resonance of an open line, against the cross-section solver's eeff and
    /// Hammerstad's published open-end extension.
    #[test]
    fn open_line_resonates_where_published_formulas_say() {
        for (er, h, w) in [(4.3, 0.8, 1.5), (3.66, 0.508, 0.5)] {
            let (len, q) = (30.0, 2.0 * h);
            let e = 20.0 + 2.0 * q + len;
            let v = |t: f64| json!({"stackup":[{"copper":"top","t":t},{"er":er,"tand":0.0002,"h":h},{"copper":"gnd","plane":true}],
                "copper":[{"layer":"top","path":[[0,0],[10,0]],"width":w},{"layer":"top","path":[[10.0+q,0],[10.0+q+len,0]],"width":w},{"layer":"top","path":[[e-10.0,0],[e,0]],"width":w}],
                "ports":[{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[e,0],"layer":"top","ref":"gnd"}]});
            for t in [0.0005, 0.035] {
                let d = Design::parse(&v(t)).unwrap();
                let l = line::analyze(&d.stack, &Geometry { layer: "top".into(), w, ..Default::default() }, 2.8e9).unwrap();
                let line::Modes::Single(m) = l.modes else { panic!() };
                let u = w / h;
                // The formula is for thin copper; thickness adds a little at either end.
                let dl = 0.412 * h * (m.eeff + 0.3) * (u + 0.264) / ((m.eeff - 0.258) * (u + 0.8));
                let want = C0 * 1e3 / (2.0 * (len + 2.0 * dl) * m.eeff.sqrt());
                let band = (0.95 * want, 1.05 * want);
                let s = Model::new(d, band, Fidelity::Design).unwrap().sweep(band, &|| false).unwrap();
                let got = (0..=2000).map(|i| band.0 + (band.1 - band.0) * i as f64 / 2000.0).max_by(|a, b| s.fit.eval(*a)[2].norm().total_cmp(&s.fit.eval(*b)[2].norm())).unwrap();
                println!("er {er} t {t}: {:.4} GHz vs {:.4} ({:+.2}%)", got / 1e9, want / 1e9, 100.0 * (got / want - 1.0));
                assert!((got / want - 1.0).abs() < if t < 0.01 { 0.005 } else { 0.012 });
            }
        }
    }

    fn abcd(d: Design, f: f64, fid: Fidelity) -> Two {
        chain(&Model::new(d, (f, f), fid).unwrap().admittance(f))
    }

    /// The model of a hole shrank its cells next to the long wave of a low band until it was refused.
    #[test]
    fn vias_at_low_frequencies_are_not_too_large() {
        let d = json!({"stackup": [{"copper":"top","t":0.07},{"er":3.0,"tand":0.003,"h":0.254},{"copper":"gnd","plane":true},{"er":3.0,"tand":0.003,"h":0.254},{"copper":"bot"}],
            "copper": [{"layer":"top","net":"RF","path":[[0,0],[3.36,0]],"width":0.64},{"layer":"bot","net":"RF","path":[[3.36,0],[5.736,2.376]],"width":0.64}],
            "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[5.736,2.376],"layer":"bot","ref":"gnd"}],
            "vias": [{"at":[3.36,0],"drill":0.3,"pad":0.39,"net":"RF","clear":0.1}]});
        let hole = |top: f64| {
            let m = Model::new(Design::parse(&d).unwrap(), (0.5 * top, top), Fidelity::Design).unwrap();
            (m.scattering(top)[(1, 0)].norm(), m.holes[0].l[(0, 0)], m.holes[0].c[(0, 0)])
        };
        let (low, high) = (hole(0.1e9), hole(6e9));
        println!("{low:?} {high:?}");
        assert!(low.0 > 0.99 && (low.1 - high.1).abs() < 0.02e-9 && (low.2 / high.2 - 1.0).abs() < 0.1);
    }

    /// A via to ground halfway along a line, against the Goldfarb-Pucel inductance formula, for
    /// thin traces as wide as the via (the formula leaves out current funnelling in from the sides).
    #[test]
    fn grounded_via_inductance_matches_goldfarb_pucel() {
        for (h, r) in [(0.8f64, 0.15f64), (1.6, 0.15), (1.6, 0.3), (1.6, 0.5)] {
            let (l, w, f) = (8.0 * h + 2.0, 2.0 * r, 3e8);
            let v = json!({"stackup":[{"copper":"top","t":0.0005},{"er":4.3,"tand":0.0001,"h":h},{"copper":"gnd","plane":true}],
                "copper":[{"layer":"top","net":"GND","path":[[0,0],[2.0*l,0]],"width":w}], "vias":[{"at":[l,0],"drill":2.0*r,"pad":2.0*r+0.05,"net":"GND"}],
                "ports":[{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[2.0*l,0],"layer":"top","ref":"gnd"}]});
            let a = abcd(Design::parse(&v).unwrap(), f, Fidelity::Design);
            // 1/C of the chain is the shunt impedance seen through two short lines.
            let th = 2.0 * PI * f / C0 * 1e-3 * 1.8 * l;
            let got = (a[2].inv() * th.cos().powi(2)).im / (2.0 * PI * f) * 1e9;
            let q = r.hypot(h);
            let want = 0.2 * (h * ((h + q) / r).ln() + 1.5 * (r - q));
            println!("h {h} r {r}: {got:.4} nH vs {want:.4}");
            assert!((got / want - 1.0).abs() < 0.06);
        }
    }

    /// Signals changing layers through ground planes: planes given as solid must act like the same
    /// planes drawn with their clearance holes, whatever mesh the solid version gets.
    #[test]
    fn vias_through_solid_planes_match_drawn_holes() {
        struct Case { name: &'static str, clear: f64, h: [f64; 2], w: [f64; 2], core: f64, pair: bool }
        let one = |name, clear, h, w, core| Case { name, clear, h, w, core, pair: false };
        let cases = [
            one("small hole", 0.1, [0.5, 0.5], [0.9, 0.9], 0.0), one("large hole", 0.4, [0.5, 0.5], [0.9, 0.9], 0.0), one("uneven layers", 0.2, [0.5, 1.2], [0.9, 0.9], 0.0),
            one("thin layers", 0.2, [0.1, 0.1], [0.18, 0.18], 0.0), one("two planes", 0.2, [0.2, 0.2], [0.37, 0.37], 0.8), one("two planes, thin core", 0.2, [0.2, 0.2], [0.37, 0.37], 0.3),
            Case { name: "pair, merged holes", clear: 0.25, h: [0.2, 0.2], w: [0.3, 0.3], core: 0.8, pair: true },
        ];
        let make = |c: &Case, solid: bool| {
            let mut v = json!({"stackup":[{"copper":"top"},{"er":4.3,"tand":0.01,"h":c.h[0]},{"copper":"g1"}],"copper":[],"vias":[],"ports":[]});
            let mut planes = vec!["g1"];
            let mut add = |k: &str, x: serde_json::Value| v[k].as_array_mut().unwrap().push(x);
            if c.core > 0.0 {
                add("stackup", json!({"er":4.3,"tand":0.01,"h":c.core}));
                add("stackup", json!({"copper":"g2"}));
                planes.push("g2");
            }
            add("stackup", json!({"er":4.3,"tand":0.01,"h":c.h[1]}));
            add("stackup", json!({"copper":"bot"}));
            let (drill, pad) = if c.clear == 0.2 && c.h[0] < 0.3 { (0.3, 0.6) } else { (0.4, 0.8) };
            let ys: &[f64] = if c.pair { &[-0.45, 0.45] } else { &[0.0] };
            for (i, y) in ys.iter().enumerate() {
                add("copper", json!({"layer":"top","net":format!("S{i}"),"path":[[-6,y],[0,y]],"width":c.w[0]}));
                add("copper", json!({"layer":"bot","net":format!("S{i}"),"path":[[0,y],[6,y]],"width":c.w[1]}));
                add("vias", json!({"at":[0,y],"drill":drill,"pad":pad,"clear":c.clear,"net":format!("S{i}")}));
                add("ports", json!({"id":2*i+1,"at":[-6,y],"layer":"top","ref":"g1"}));
                add("ports", json!({"id":2*i+2,"at":[6,y],"layer":"bot","ref":planes.last().unwrap()}));
            }
            for t in (0..4).map(|k| (k as f64 + 0.5) * PI / 2.0).filter(|_| c.core > 0.0) {
                add("vias", json!({"at":[1.6*t.cos(), 1.6*t.sin()],"from":"g1","to":"g2","drill":0.3,"pad":0.6,"net":"G"}));
            }
            for p in &planes {
                if !solid { add("copper", json!({"layer":p,"net":"G","pour":true,"rect":[-9,-5,9,5]})); }
            }
            for l in v["stackup"].as_array_mut().unwrap().iter_mut().filter(|l| solid && planes.iter().any(|p| l["copper"] == *p)) {
                (l["plane"], l["net"]) = (json!(true), json!("G"));
            }
            Design::parse(&v).unwrap()
        };
        let fs = [2e9, 4e9, 6e9];
        let mut worst: f64 = 0.0;
        for c in &cases {
            let b = Model::new(make(c, false), (2e9, 10e9), Fidelity::Signoff).unwrap();
            let b = fs.map(|f| b.scattering(f));
            for (fid, top) in [(Fidelity::Design, 6e9), (Fidelity::Signoff, 6e9), (Fidelity::Signoff, 16e9)] {
                let t = std::time::Instant::now();
                let a = Model::new(make(c, true), (2e9, top), fid).unwrap();
                let t = t.elapsed();
                let off: Vec<f64> = fs.iter().zip(&b).map(|(f, b)| (a.scattering(*f) - b).norm_max()).collect();
                println!("through planes, {}, {fid:?} to {:.0}: S differs by {off:.3?} at 2, 4, 6 GHz (built in {t:.1?})", c.name, top / 1e9);
                worst = off.into_iter().fold(worst, f64::max);
            }
        }
        // 0.022 with planes meshed finely under traces, 0.025 with the rows of long cells there.
        assert!(worst < 0.03, "{worst}");
    }

    /// Results must not depend on where the band ends, which moves the mesh. Copper drawn under a
    /// trace once had cells wider than its return current and was off by up to 0.05.
    #[test]
    fn drawn_ground_is_steady_across_meshes() {
        let v = json!({"stackup":[{"copper":"top"},{"er":4.3,"tand":0.01,"h":0.5},{"copper":"gnd"},{"er":4.3,"tand":0.01,"h":0.5},{"copper":"bot"}],
            "copper":[{"layer":"top","net":"S","path":[[-10,0],[0,0]],"width":0.9},{"layer":"bot","net":"S","path":[[0,0],[10,0]],"width":0.9},{"layer":"gnd","net":"G","pour":true,"rect":[-14,-7,14,7]}],
            "vias":[{"at":[0,0],"drill":0.4,"pad":0.8,"clear":0.1,"net":"S"}],
            "ports":[{"id":1,"at":[-10,0],"layer":"top","ref":"gnd"},{"id":2,"at":[10,0],"layer":"bot","ref":"gnd"}]});
        let run = |top: f64, fid| Model::new(Design::parse(&v).unwrap(), (2e9, top), fid).unwrap().scattering(5e9);
        let want = run(10e9, Fidelity::Signoff);
        for top in [5e9, 6e9, 7e9, 8e9] {
            let got = run(top, Fidelity::Design);
            let off = (0..4).map(|k| (got[(k / 2, k % 2)] - want[(k / 2, k % 2)]).norm()).fold(0.0, f64::max);
            println!("drawn ground, band to {top:e}: S off by {off:.3}");
            assert!(off < 0.015);
        }
    }

    /// A via inside a ring of eight ground vias is a coaxial line. Two heights isolate the line from
    /// the ports; its impedance and delay have closed forms.
    #[test]
    fn ring_of_vias_makes_a_coaxial_line() {
        let (er, a, rr, n, f) = (4.0f64, 0.25f64, 2.0f64, 8, 1.5e9);
        let make = |h: f64| {
            let mut vias = vec![json!({"at":[0,0],"drill":2.0*a,"pad":0.8,"net":"S"})];
            vias.extend((0..n).map(|k| (k as f64 + 0.5) * 2.0 * PI / n as f64).map(|t| json!({"at":[rr*t.cos(), rr*t.sin()],"drill":2.0*a,"pad":0.6,"net":"G"})));
            let copper: Vec<_> = ["top", "bot"].iter().flat_map(|l| [json!({"layer":l,"net":"G","circle":[0,0,3.2]}), json!({"layer":l,"cut":true,"circle":[0,0,1.4]}),
                json!({"layer":l,"net":"S","circle":[0,0,0.45]}), json!({"layer":l,"net":"S","rect":[0,-0.2,0.8,0.2]}), json!({"layer":l,"net":"G","rect":[1.2,-0.2,1.9,0.2]})]).collect();
            Design::parse(&json!({"stackup":[{"copper":"top","sigma":1e12},{"er":er,"h":h},{"copper":"bot","sigma":1e12}],"copper":copper,"vias":vias,
                "ports":[{"id":1,"at":[0.8,0],"to":[1.2,0],"layer":"top"},{"id":2,"at":[0.8,0],"to":[1.2,0],"layer":"bot"}]})).unwrap()
        };
        for fid in [Fidelity::Design, Fidelity::Signoff] {
            let q = mul(&abcd(make(16.0), f, fid), &inverse(&abcd(make(8.0), f, fid)));
            let half = (q[0] + q[3]) * 0.5;
            let e = half + (half * half - ONE).sqrt();
            let phase = e.ln().im.abs() / 8.0 / (2.0 * PI * f / C0 * 1e-3 * er.sqrt());
            let z = (q[1] / (e - q[0])).re.abs();
            let want = 59.96 / er.sqrt() * ((rr / a).ln() - (n as f64 * a / rr).ln() / n as f64);
            println!("{fid:?}: Z {z:.2} vs {want:.2}, delay ratio {phase:.4}");
            assert!((z / want - 1.0).abs() < 0.03 && (phase - 1.0).abs() < 0.01);
        }
    }

    fn at(v: &serde_json::Value, f: f64) -> Mat<c64> {
        let d = Design::parse(v).unwrap();
        assert!(d.problems().0.is_empty(), "{:?}", d.problems().0);
        Model::new(d, (f, f), Fidelity::Design).unwrap().scattering(f)
    }

    /// Impedance and speed of the meshed line, before calibration, against the cross-section solver.
    #[test]
    fn raw_line_matches_cross_section_solver() {
        for (w, h, er) in [(1.51, 0.508, 2.2), (0.95, 0.5, 4.3), (0.2, 0.1, 4.3), (0.4, 0.2, 4.3), (9.0, 0.508, 2.2), (0.3, 0.5, 4.3)] {
            for t in [0.0005, 0.035] {
                let d = Design::parse(&json!({"stackup":[{"copper":"top","t":t},{"er":er,"h":h},{"copper":"gnd","plane":true}],"copper":[{"layer":"top","path":[[0,0],[20,0]],"width":w}],"ports":[{"id":1,"at":[0,0],"layer":"top","ref":"gnd"}]})).unwrap();
                let f = 2e9;
                let line::Modes::Single(m) = line::analyze(&d.stack, &Geometry { layer: "top".into(), w, ..Default::default() }, f).unwrap().modes else { unreachable!() };
                for (hmax, strip) in [(0.8, 0.15), (0.4, 0.08), (1.6, 0.0)] {
                    let set = Settings { hmax, wave: 24.0 * hmax, strip, barrel: 4, thrift: false };
                    let c = Calibration::new(&d, &d.ports[0], w, 2, (f, f), &set).unwrap();
                    let b = c.solve(f);
let (z, e) = (100.0 * (1.0 / b.scale - 1.0), 100.0 * ((b.gamma.im / (2.0 * PI * f / C0 * 1e-3)).powi(2) / m.eeff - 1.0));
                    println!("w {w} h {h} t {t} hmax {hmax}: Z {z:+.2}%, eeff {e:+.2}%");
                    let most = if strip > 0.0 { 1.6 } else { 5.0 };
                    assert!(z.abs() < most && e.abs() < most, "Z {z} eeff {e}");
                }
            }
        }
    }

    /// A stripline port may name either plane; the line is the same.
    #[test]
    fn stripline_port_uses_both_planes() {
        let make = |back: &str| json!({"stackup":[{"copper":"g1","plane":true},{"er":4.3,"h":0.5},{"copper":"in"},{"er":4.3,"h":0.5},{"copper":"g2","plane":true}],
            "copper":[{"layer":"in","path":[[0,0],[20,0]],"width":0.4}],
            "ports":[{"id":1,"at":[0,0],"layer":"in","ref":back},{"id":2,"at":[20,0],"layer":"in","ref":back}]});
        let s = ["g1", "g2"].map(|b| at(&make(b), 2e9));
        for s in &s {
            assert!(s[(0, 0)].norm() < 0.03, "{}", s[(0, 0)].norm());
        }
        assert!((s[0][(1, 0)] - s[1][(1, 0)]).norm() < 0.005);
    }

    /// Two resistors of 100 ohm in parallel are 50 ohm, however close they sit.
    #[test]
    fn parts_side_by_side_stay_apart() {
        for (y, w) in [(1.25, 0.95), (0.75, 0.95), (0.45, 0.95), (0.2, 0.95), (0.75, 0.4)] {
            let r = |y: f64| json!({"layer":"top","from":[-0.5,y],"to":[0.5,y],"r":100});
            let s = at(&json!({"stackup":[{"copper":"top"},{"er":4.3,"h":0.5},{"copper":"gnd","plane":true}],
                "copper":[{"layer":"top","net":"A","path":[[-4,0],[-1.5,0]],"width":w},{"layer":"top","net":"A","rect":[-1.5,-2,-0.5,2]},
                    {"layer":"top","net":"B","rect":[0.5,-2,1.5,2]},{"layer":"top","net":"B","path":[[1.5,0],[4,0]],"width":w}],
                "parts":[r(y), r(-y)],
                "ports":[{"id":1,"at":[-4,0],"layer":"top","ref":"gnd"},{"id":2,"at":[4,0],"layer":"top","ref":"gnd"}]}), 1e8);
            // A short line hardly matters at 0.1 GHz, whatever its impedance.
            let z = (100.0 * (ONE + s[(0, 0)] - s[(1, 0)]) / (ONE - s[(0, 0)] + s[(1, 0)])).re;
            assert!((z - 50.0).abs() < 0.3, "{y} {w}: {z}");
        }
    }

    /// A ground via through a plane of another net to the ground plane behind it is nearly a short.
    #[test]
    fn ground_via_passes_a_supply_plane() {
        for to in ["p2", "bot"] {
            let v = json!({"stackup":[{"copper":"top"},{"er":4.3,"h":0.3},{"copper":"p1","plane":true,"net":"VCC"},{"er":4.3,"h":0.5},{"copper":"p2","plane":true,"net":"GND"},{"er":4.3,"h":0.3},{"copper":"bot"}],
                "copper":[{"layer":"top","net":"GND","path":[[0,0],[20,0]],"width":0.56}],"vias":[{"at":[10,0],"drill":0.3,"pad":0.6,"net":"GND","to":to}],
                "ports":[{"id":1,"at":[0,0],"layer":"top","ref":"p1"},{"id":2,"at":[20,0],"layer":"top","ref":"p1"}]});
            let s = at(&v, 2e9);
            println!("{to}: S11 {:.3} S21 {:.3}", s[(0, 0)].norm(), s[(1, 0)].norm());
            assert!(s[(0, 0)].norm() <= 1.0 && s[(1, 0)].norm() < 0.9, "{to}");
        }
    }

    #[test]
    fn stops_when_told_and_refuses_the_absurd() {
        let line = |k: f64| Design::parse(&json!({"stackup":[{"copper":"top"},{"er":4.3,"h":0.5},{"copper":"gnd","plane":true}],
            "copper":[{"layer":"top","net":"S","path":[[0,0],[20.0*k,0]],"width":0.95*k},{"layer":"top","net":"GND","pour":true,"rect":[0,-10.0*k,20.0*k,10.0*k]}],
            "ports":[{"id":1,"at":[0,0],"layer":"top","ref":"gnd"}]})).unwrap();
        let t = std::time::Instant::now();
        let e = Model::new(line(450.0), (1e9, 6e9), Fidelity::Design).err().unwrap();
        assert!(e.contains("units") && t.elapsed().as_secs_f64() < 1.0, "{e}");
        let mut thick = line(1.0);
        if let crate::stack::Layer::Diel { h, .. } = &mut thick.stack.0[1] {
            *h = 8.0;
        }
        let e = Model::new(thick, (1e9, 6e9), Fidelity::Design).err().unwrap();
        assert!(e.contains("port 1 stands 8 mm") && e.contains("below 3.747 GHz"), "{e}");
        assert_eq!(Model::with(line(1.0), (1e9, 6e9), Fidelity::Design, 1.0, &|| true, &|_| Ok(())).err().unwrap(), "cancelled");
        let m = Model::new(line(1.0), (1e9, 6e9), Fidelity::Design).unwrap();
        assert!(m.sweep((1e9, 6e9), &|| true).is_none());
        // Out of time, it returns what it has and says how good that is.
        let s = m.sweep_until((1e9, 6e9), &|| false, Some(t)).unwrap();
        assert!(s.samples.len() <= 8, "{}", s.samples.len());
    }

    /// A sample may hold one value, or those of a hundred ports, whose fit once took gigabytes.
    #[test]
    fn fits_one_value_and_very_many() {
        let xs: Vec<f64> = (0..5).map(|i| 1.0 + i as f64).collect();
        for q in [1, 10_000] {
            let at = |x: f64| vec![c64::new(1.0, 0.0) / c64::new(x, 0.3); q];
            let r = Rational::fit(&xs, &xs.iter().map(|x| at(*x)).collect::<Vec<_>>());
            assert!((r.eval(2.5)[0] - at(2.5)[0]).norm() < 1e-6, "{q}");
        }
    }

    /// Little copper can take a lot of time and memory, and that must be known before it starts.
    #[test]
    fn far_apart_and_deep_boards_are_seen_as_large() {
        let size = |d: serde_json::Value, band: (f64, f64)| {
            let seen = std::cell::Cell::new((0.0, 0.0));
            let r = Model::with(Design::parse(&d).unwrap(), band, Fidelity::Sketch, 1.0, &|| false, &|s| { seen.set((s.seconds, s.memory)); Err("seen".into()) });
            (r.err().unwrap(), seen.get())
        };
        let apart = |x: f64| size(json!({"stackup":[{"copper":"top"},{"er":4.3,"h":0.8},{"copper":"gnd","plane":true}],
            "copper":[{"layer":"top","path":[[0,0],[2,0]],"width":1.5},{"layer":"top","path":[[x,0],[x+2.0,0]],"width":1.5}],
            "ports":[{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[x,0],"layer":"top","ref":"gnd"}]}), (30e9, 30e9)).1;
        assert!(apart(50.0).0 < 1.0 && apart(9000.0).0 > 100.0 && apart(9000.0).1 > 10.0, "{:?} {:?}", apart(50.0), apart(9000.0));
        let deep = |h: f64| size(json!({"stackup":[{"copper":"top"},{"er":4.3,"h":0.8},{"copper":"gnd"},{"er":1.1,"h":h},{"copper":"bot"}],
            "copper":[{"layer":"top","path":[[0,0],[20,0]],"width":1.5},{"layer":"gnd","rect":[-5,-5,25,5]},{"layer":"bot","rect":[-5,-5,12,12]}],
            "vias":[{"at":[-3,0],"drill":0.3}],"ports":[{"id":1,"at":[0,0],"layer":"top","ref":"gnd"}]}), (9e9, 10e9));
        assert!(deep(10.0).1.0 < 20.0 && deep(60.0).1.0 > 100.0, "{:?} {:?}", deep(10.0), deep(60.0));
        assert!(deep(5000.0).0.starts_with("the stackup is 5000.8"), "{:?}", deep(5000.0));
    }

    /// 5 and 20 um of solder mask slow this line down by 1.1 and 3.1% in the 2D solver. The first few um
    /// once did most of it, as thick copper was taken to lie in mask altogether.
    #[test]
    fn solder_mask_counts_by_its_thickness() {
        let peak = |mask: f64| {
            let mut stack = vec![json!({"copper":"top","t":0.035}), json!({"er":4.3,"h":0.2}), json!({"copper":"gnd","plane":true})];
            if mask > 0.0 {
                stack.insert(0, json!({"er":3.5,"h":mask,"mask":true}));
            }
            let d = json!({"stackup":stack,"copper":[{"layer":"top","path":[[0,0],[28,0]],"width":0.35},{"layer":"top","path":[[-5,0],[-0.3,0]],"width":0.35},{"layer":"top","path":[[28.3,0],[33,0]],"width":0.35}],
                "ports":[{"id":1,"at":[-5,0],"layer":"top","ref":"gnd"},{"id":2,"at":[33,0],"layer":"top","ref":"gnd"}]});
            let band = (2.7e9, 3.1e9);
            let w = Model::new(Design::parse(&d).unwrap(), band, Fidelity::Design).unwrap().sweep(band, &|| false).unwrap();
            (0..=4000).map(|k| 2.7e9 + 1e5 * k as f64).map(|f| (f, w.fit.eval(f)[1].norm())).fold((0.0, 0.0), |a, b| if b.1 > a.1 { b } else { a }).0
        };
        let bare = peak(0.0);
        let [thin, full] = [0.005, 0.02].map(|m| 100.0 * (bare / peak(m) - 1.0));
        println!("{bare} {thin} {full}");
        assert!((thin - 1.09).abs() < 0.25 && (full - 3.07).abs() < 0.3, "{thin} {full}");
    }

    /// Thick pads next to a step in the trace once grew together under the part between them, so that
    /// any value acted as a short.
    #[test]
    fn a_part_over_a_narrow_gap_keeps_its_value() {
        let through = |r: f64| {
            let d = Design::parse(&json!({"stackup":[{"copper":"top","t":0.07},{"er":3.0,"h":1.6},{"copper":"gnd","plane":true}],
                "copper":[{"layer":"top","net":"RF","path":[[0,0],[8,0]],"width":4.06},{"layer":"top","net":"RF","rect":[3.55,-3.045,4.15,3.045]},{"layer":"top","net":"GND","rect":[2.69,2.13,3.29,3.33]}],
                "vias":[{"at":[2.99,2.83],"drill":0.3,"pad":0.5,"net":"GND"}],
                "parts":[{"name":"R","layer":"top","from":[2.99,2.03],"to":[2.99,2.13],"r":r}],
                "ports":[{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[8,0],"layer":"top","ref":"gnd"}]})).unwrap();
            Model::new(d, (0.4e9, 0.6e9), Fidelity::Design).unwrap().scattering(0.5e9)[(1, 0)].norm()
        };
        // 100 ohm across a line of 50 lets 2 * 100 / (2 * 100 + 50) through.
        let (r, open) = (through(100.0), through(1e6));
        assert!((r - 0.8).abs() < 0.03 && open > 0.98, "{r} {open}");
    }

    /// The middle resonators of a coupled filter touch nothing; they must still be simulated.
    #[test]
    fn coupled_filter_has_a_passband() {
        let d = Design::parse(&crate::design::read("tests/boards/hairpin/design.json").unwrap()).unwrap();
        let m = Model::with(d, (1.6e9, 3.4e9), Fidelity::Design, 1.0, &|| false, &|s| if s.dropped == 0 { Ok(()) } else { Err("dropped".into()) }).unwrap();
        let best = (0..40).map(|i| m.scattering(2.4e9 + 0.01e9 * i as f64)[(1, 0)].norm()).fold(0.0, f64::max);
        assert!(best > 0.6, "{best}");
    }

    /// Real boards with drawn planes on thin layers must stay small enough to solve.
    #[test]
    fn large_boards_fit() {
        for (b, most) in [("array2x2", 7_500), ("iot_module", 11_000), ("subghz_radio", 15_500), ("gnss_frontend", MAX_UNKNOWNS), ("digital4", MAX_UNKNOWNS)] {
            let d = Design::parse(&crate::design::read(&format!("tests/boards/{b}/design.json")).unwrap()).unwrap();
            let (n, band) = (std::cell::Cell::new(0), d.sweep.unwrap());
            let e = Model::with(d, band, Fidelity::Design, 1.0, &|| false, &|s| { n.set(s.unknowns); Err("enough".into()) }).err().unwrap();
            println!("{b}: {} unknowns", n.get());
            assert!(e == "enough" && n.get() <= most, "{b}: {} {e}", n.get());
        }
    }

    /// The return current under a trace is about as wide as the layer gap, far narrower than the cells
    /// elsewhere on a drawn plane, which must yet act like the same plane given as solid.
    #[test]
    fn drawn_plane_on_a_thin_layer_acts_like_a_solid_one() {
        let make = |solid: bool| {
            let mut v = json!({"stackup":[{"copper":"top"},{"er":4.3,"tand":0.01,"h":0.1},{"copper":"gnd"}],
                "copper":[{"layer":"top","net":"S","path":[[0,0],[9,0],[13,4],[13,12]],"width":0.18}],
                "ports":[{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[13,12],"layer":"top","ref":"gnd"}]});
            if solid {
                (v["stackup"][2]["plane"], v["stackup"][2]["net"]) = (json!(true), json!("G"));
            } else {
                v["copper"].as_array_mut().unwrap().push(json!({"layer":"gnd","net":"G","rect":[-3,-3,16,15]}));
            }
            Design::parse(&v).unwrap()
        };
        for thrift in [false, true] {
            let set = Settings { hmax: 2.0, wave: 36.0, strip: 0.15, barrel: 4, thrift };
            let model = |solid| Model::build(make(solid), (1e9, 5e9), Fidelity::Design, 1.0, Some(set), &|| false, &|s| { println!("{} unknowns", s.unknowns); if s.unknowns < 9000 { Ok(()) } else { Err("too many".into()) } }).unwrap();
            let (a, b) = (model(false), model(true));
            for f in [1e9, 3e9, 5e9] {
                let (a, b) = (a.scattering(f), b.scattering(f));
                let off = (0..4).map(|k| (a[(k / 2, k % 2)] - b[(k / 2, k % 2)]).norm()).fold(0.0, f64::max);
                println!("thrift {thrift}, {:.0} GHz: {off:.4}", f / 1e9);
                assert!(off < 0.01);
            }
        }
    }

    #[test]
    fn sweep_matches_direct_solves() {
        for b in ["stub_notch", "hairpin", "branchline", "patch"] {
            let d = Design::parse(&crate::design::read(&format!("tests/boards/{b}/design.json")).unwrap()).unwrap();
            let band = d.sweep.unwrap();
            let m = Model::new(d, band, Fidelity::Design).unwrap();
            let t = std::time::Instant::now();
            let s = m.sweep(band, &|| false).unwrap();
            let dt = t.elapsed();
            let n = s.fit.eval(band.0).len();
            let worst = (0..23).map(|i| band.0 + (band.1 - band.0) * (i as f64 + 0.37) / 23.0).map(|f| {
                let (a, b) = (s.fit.eval(f), m.scattering(f));
                let p = (n as f64).sqrt() as usize;
                (0..n).map(|k| (a[k] - b[(k / p, k % p)]).norm()).fold(0.0, f64::max)
            }).fold(0.0, f64::max);
            println!("{b}: {} points in {dt:.2?}, claimed {:.1e}, worst {worst:.1e}", s.samples.len(), s.err);
            assert!(worst < 0.01, "{b} {worst}");
        }
    }

    #[test]
    fn rational_fit_recovers_resonances() {
        let g = |f: f64| vec![ONE / c64::new(0.01, f - 2.0) + ONE / c64::new(0.05, f - 3.1), c64::new(f * 0.1, 1.0)];
        let xs: Vec<f64> = (0..9).map(|i| 1.0 + 0.37 * i as f64).collect();
        let ys: Vec<_> = xs.iter().map(|x| g(*x)).collect();
        let r = Rational::fit(&xs, &ys);
        for f in [1.05, 2.0, 2.02, 3.1, 3.9] {
            assert!((r.eval(f)[0] - g(f)[0]).norm() < 1e-6 * g(f)[0].norm(), "{f}");
        }
    }
}
