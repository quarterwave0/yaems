//! DC conduction: how voltage drops along copper and where current crowds.
//!
//! Each piece of copper is a thin sheet, solved with linear triangles twice on the same mesh. Once
//! with voltages at the corners, which are continuous and so waste too little power for the current
//! they claim. Once with voltages at the middles of the edges (Crouzeix-Raviart), whose currents
//! balance exactly and so lose too much. The truth lies between, which bounds every drop. Via
//! barrels and parts are resistors between contacts, and a contact is an area of one voltage.
use crate::{args, compute};
use crate::design::{self, Act, Design, Element, Op, Outline, P2, area, circle, edge_distance, inside};
use crate::expr::{self, Params};
use crate::mesh::{outline_to, root};
use crate::stack::Layer;
use crate::tools::num;
use faer::linalg::solvers::Solve;
use faer::sparse::linalg::solvers::Llt;
use faer::sparse::{SparseColMat, Triplet};
use faer::{Mat, Side};
use rayon::prelude::*;
use serde::Deserialize;
use serde_json::Value;
use spade::{AngleLimit, ConstrainedDelaunayTriangulation, Point2, RefinementParameters, Triangulation};
use std::collections::{HashMap, HashSet};
use std::fmt::Write;
use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

/// Change of copper's resistance per degree, from 20 C.
const PER_DEGREE: f64 = 0.00393;
/// Diameter of a contact that has no pad and no size, mm.
const DISC: f64 = 1.0;
/// Drawn shapes up to this size count as pads, mm.
const PAD: f64 = 5.0;
/// Current is averaged over this width to find crowded copper, as heat spreads at least that far, mm.
const WINDOW: f64 = 2.0;
/// Estimated heating that is worth a warning, C.
const HOT: f64 = 20.0;
/// Corners closer than this are one, mm. Finer than for waves, as a narrow trace is only as good as its width.
const EXACT: f64 = 5e-4;
/// Refinement stops at this many mesh points.
const NODES: usize = 100_000;
/// GB that solving takes per mesh point.
const PER_NODE: f64 = 4e-6;
/// The most pins of all terminals.
const PINS: usize = 1000;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Args {
    terminals: Vec<Value>,
    board: Option<[Value; 4]>,
    temp_c: Option<f64>,
    plating_um: Option<f64>,
    max_drop_mv: Option<f64>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct RawTerminal {
    name: Option<String>,
    at: Value,
    layer: String,
    v: Option<Value>,
    a: Option<Value>,
    #[serde(rename = "return")]
    back: Option<Value>,
    size: Option<Value>,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Drive {
    Volts(f64),
    /// Drawn out of the copper.
    Amps(f64),
}

struct Terminal {
    name: String,
    /// Several pins act as one contact, joined inside the part.
    at: Vec<P2>,
    layer: usize,
    size: Option<P2>,
    drive: Drive,
    /// The ground side of the terminal before this one.
    back: bool,
}

/// One connected area of copper on one layer.
struct Piece {
    layer: usize,
    outer: Vec<P2>,
    holes: Vec<Vec<P2>>,
    /// Sheet conductance, S.
    sheet: f64,
}

/// Copper held at one voltage by what is soldered to it.
struct Contact {
    piece: usize,
    poly: Vec<P2>,
    what: String,
    /// The terminal it belongs to; none for a part.
    of: Option<usize>,
}

#[derive(Clone, Copy)]
enum What {
    Via(usize),
    Part,
}

/// A resistor between two contacts or barrels.
struct Link {
    ends: [usize; 2],
    ohm: f64,
    what: What,
}

#[derive(Debug)]
pub struct End {
    /// Place in the list of terminals.
    pub index: usize,
    pub name: String,
    pub contact: String,
    /// The contact was given, not guessed.
    pub sized: bool,
    pub held: bool,
    pub v: f64,
    /// Against the held terminal of its net, the first if there are more.
    pub drop: f64,
    pub err: f64,
    /// Drawn out of the copper.
    pub a: f64,
    /// The ground side of the terminal numbered one less.
    pub back: bool,
}

#[derive(Debug)]
pub struct Spot {
    pub at: P2,
    pub layer: usize,
    /// Amps per mm of width, averaged over the window.
    pub dense: f64,
    /// Current and width of the copper, when it is a neck rather than crowding in wide copper.
    pub neck: Option<(f64, f64)>,
    /// How far along the current it stays at least half as dense.
    pub long: f64,
    pub rise: f64,
}

#[derive(Debug, Default)]
pub struct Report {
    pub ends: Vec<End>,
    /// Between the only two terminals on a net: their indices, ohm, and the error of it.
    pub ohms: Vec<(usize, usize, f64, f64)>,
    /// Lost in copper and vias, and in parts, W.
    pub lost: f64,
    pub parts: f64,
    pub vias: Vec<(P2, f64, f64)>,
    pub spots: Vec<Spot>,
    pub nodes: usize,
    pub notes: Vec<String>,
    /// Edge of the solid planes, if there are any and it was not given.
    pub board: Option<(P2, P2)>,
    pub max_drop_mv: Option<f64>,
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}
fn dot(a: P2, b: P2) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
fn cross(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
fn dist(a: P2, b: P2) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}
fn bounds(p: &[P2]) -> (P2, P2) {
    p.iter().fold(([f64::MAX; 2], [f64::MIN; 2]), |(l, h), q| ([l[0].min(q[0]), l[1].min(q[1])], [h[0].max(q[0]), h[1].max(q[1])]))
}
fn rect(lo: P2, hi: P2) -> Vec<P2> {
    vec![lo, [hi[0], lo[1]], hi, [lo[0], hi[1]]]
}

/// Heating of a long conductor by the fit in IPC-2221: I = k dT^0.44 A^0.725, A in square mils.
fn ipc_rise(amps: f64, mm2: f64, outer: bool) -> f64 {
    let k = if outer { 0.048 } else { 0.024 };
    (amps / (k * (mm2 / 0.0254f64.powi(2)).powf(0.725))).powf(1.0 / 0.44)
}

/// A neck can be no hotter than this over the wide copper at its ends, which cool it: the voltage
/// along it squared, over 8 x Lorenz number x temperature (Kohlrausch, as used for contacts by Holm).
fn neck_rise(volts: f64, kelvin: f64) -> f64 {
    volts * volts / (8.0 * 2.44e-8 * kelvin)
}

fn value(v: &Value, p: &Params, what: &str) -> Result<f64, String> {
    match v {
        Value::Number(n) => Ok(n.as_f64().unwrap()),
        Value::String(s) => expr::eval(s, p).map_err(|e| format!("{what}: {e}")),
        v => Err(format!("{what}: expected a number or expression, got {v}")),
    }
}

fn length(v: &Value, p: &Params, what: &str, scale: f64) -> Result<f64, String> {
    let l = value(v, p, what)? * scale;
    if l.abs() <= design::FAR { Ok(l) } else { Err(format!("{what}: {l:.3e} mm is out of range; check it and units")) }
}

impl Piece {
    fn has(&self, p: P2) -> bool {
        inside(&self.outer, p) && !self.holes.iter().any(|h| inside(h, p))
    }
    /// How far a point is from this copper.
    fn off(&self, p: P2) -> f64 {
        if self.has(p) { 0.0 } else { self.holes.iter().chain([&self.outer]).map(|l| edge_distance(l, p)).fold(f64::MAX, f64::min) }
    }
}

/// All copper as separate pieces. Solid planes end at the board and keep clear of other nets.
fn pieces(d: &Design, board: (P2, P2), scale: f64) -> Result<Vec<Piece>, String> {
    let layers: Vec<usize> = (0..d.stack.0.len()).filter(|l| matches!(d.stack.0[*l], Layer::Copper { .. })).collect();
    let found: Result<Vec<Vec<Piece>>, String> = layers
        .into_par_iter()
        .map(|layer| {
            let ops: Vec<Op> = match d.stack.plane_net(layer) {
                Some(net) => {
                    let foreign = d.vias.iter().filter(|v| v.span.0 <= layer && layer <= v.span.1 && v.net.as_deref() != Some(net));
                    [(rect(board.0, board.1), Act::Add)].into_iter().chain(d.shapes.iter().filter(|s| s.cut && s.layer == layer).map(|s| (s.outline.polygon(), Act::Cut))).chain(foreign.map(|v| (circle(v.at, v.pad / 2.0 + v.clear.unwrap_or(0.2)), Act::Cut))).collect()
                }
                None => d.layer_ops(layer),
            };
            let Layer::Copper { t, sigma, .. } = d.stack.0[layer] else { unreachable!() };
            let (outer, holes): (Vec<_>, Vec<_>) = outline_to(&ops, &[], EXACT)?.into_iter().partition(|l| area(l) > 0.0);
            let mut out: Vec<Piece> = outer.into_iter().map(|outer| Piece { layer, outer, holes: vec![], sheet: sigma * t * 1e-3 * scale }).collect();
            for h in holes {
                // A point just inside the hole, as its corners may touch the copper around it.
                let e = sub(h[1], h[0]);
                let l = e[0].hypot(e[1]);
                let p = [0.5 * (h[0][0] + h[1][0]) + 1e-5 * e[1] / l, 0.5 * (h[0][1] + h[1][1]) - 1e-5 * e[0] / l];
                if let Some(x) = out.iter_mut().filter(|x| inside(&x.outer, p)).min_by(|a, b| area(&a.outer).total_cmp(&area(&b.outer))) {
                    x.holes.push(h);
                }
            }
            Ok(out)
        })
        .collect();
    Ok(found?.into_iter().flatten().collect())
}

/// The area a pin at `at` is soldered to: the size given, else the pad drawn there, else a disc.
/// A pad is not taken whole if `shared`, and a disc is at most `most` wide.
fn landing(d: &Design, layer: usize, at: P2, size: Option<P2>, shared: &dyn Fn(&dyn Fn(P2) -> bool) -> bool, most: f64) -> (Vec<P2>, String) {
    if let Some([w, h]) = size {
        return if h == 0.0 { (circle(at, w / 2.0), format!("disc {}", d.unit.len(w))) } else { (rect([at[0] - w / 2.0, at[1] - h / 2.0], [at[0] + w / 2.0, at[1] + h / 2.0]), format!("{} x {}", d.unit.bare(w), d.unit.len(h))) };
    }
    let on = |p: &[P2], q: P2| inside(p, q) || edge_distance(p, q) < 1e-3;
    let drawn = |path: bool| {
        d.shapes.iter().filter(move |s| s.layer == layer && !s.cut && s.pour.is_none() && matches!(s.outline, Outline::Path { .. }) == path).map(|s| (s, s.outline.polygon())).filter(|(_, p)| on(p, at))
    };
    let size = |p: &[P2]| { let (lo, hi) = bounds(p); [hi[0] - lo[0], hi[1] - lo[1]] };
    let pad = drawn(false).map(|(_, p)| p).filter(|p| size(p).iter().all(|s| *s <= PAD) && !shared(&|q| on(p, q))).min_by(|a, b| area(a).abs().total_cmp(&area(b).abs()));
    if let Some(p) = pad {
        let s = size(&p);
        return (p, format!("pad {} x {}", d.unit.bare(s[0]), d.unit.len(s[1])));
    }
    if let Some(v) = d.vias.iter().find(|v| v.span.0 <= layer && layer <= v.span.1 && dist(v.at, at) <= v.pad / 2.0) {
        return (circle(v.at, v.pad / 2.0), format!("via pad {}", d.unit.len(v.pad)));
    }
    let width = drawn(true).filter_map(|(s, _)| if let Outline::Path { width, .. } = s.outline { Some(width) } else { None }).fold(DISC, f64::min).min(most);
    (circle(at, width / 2.0), format!("disc {}", d.unit.len(width)))
}

/// Triangles on all live pieces together.
#[derive(Default)]
struct Mesh {
    pos: Vec<P2>,
    tri: Vec<[usize; 3]>,
    /// The piece of each triangle.
    of: Vec<usize>,
    /// Edges on the rim of a contact or barrel.
    tie: HashMap<(usize, usize), usize>,
}

fn order(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

/// Mesh one piece without its contacts and holes. `rims` are those, with their numbers.
fn triangulate(p: &Piece, at: usize, rims: &[(usize, Vec<P2>)]) -> Result<Mesh, String> {
    let bad = |e| format!("cannot mesh this copper: {e:?}");
    let ops: Vec<Op> = [(p.outer.clone(), Act::Add)].into_iter().chain(p.holes.iter().map(|h| (h.clone(), Act::Cut))).chain(rims.iter().map(|r| (r.1.clone(), Act::Cut))).collect();
    let mut cdt = ConstrainedDelaunayTriangulation::<Point2<f64>>::new();
    for l in outline_to(&ops, &[], EXACT)? {
        let h = l.iter().map(|q| cdt.insert(Point2::new(q[0], q[1]))).collect::<Result<Vec<_>, _>>().map_err(bad)?;
        for i in 0..h.len() {
            let (a, b) = (h[i], h[(i + 1) % h.len()]);
            if a != b && cdt.can_add_constraint(a, b) {
                cdt.add_constraint(a, b);
            }
        }
    }
    let mut m = Mesh::default();
    if cdt.num_vertices() < 3 {
        return Ok(m);
    }
    let set = RefinementParameters::new().exclude_outer_faces(true).with_angle_limit(AngleLimit::from_deg(25.0)).with_min_required_area(1e-6).with_max_additional_vertices(NODES);
    let out: HashSet<usize> = cdt.refine(set).excluded_faces.into_iter().map(|f| f.index()).collect();
    m.pos = cdt.vertices().map(|v| [v.position().x, v.position().y]).collect();
    m.tri = cdt.inner_faces().filter(|f| !out.contains(&f.fix().index())).map(|f| f.vertices().map(|v| v.fix().index())).collect();
    m.of = vec![at; m.tri.len()];
    // Edges with copper on one side only are on the outline, or on a rim if both ends are.
    let mut seen: HashMap<(usize, usize), u8> = HashMap::new();
    m.tri.iter().flat_map(|t| [order(t[0], t[1]), order(t[1], t[2]), order(t[2], t[0])]).for_each(|e| *seen.entry(e).or_default() += 1);
    let rims: Vec<_> = rims.iter().map(|r| (r.0, &r.1, bounds(&r.1))).collect();
    const NEAR: f64 = 2.0 * EXACT;
    for e in seen.into_iter().filter(|e| e.1 == 1).map(|e| e.0) {
        let ends = [m.pos[e.0], m.pos[e.1]];
        let over = |(lo, hi): (P2, P2)| ends.iter().all(|q| (0..2).all(|k| q[k] > lo[k] - NEAR && q[k] < hi[k] + NEAR));
        let mid = [0.5 * (ends[0][0] + ends[1][0]), 0.5 * (ends[0][1] + ends[1][1])];
        if let Some(r) = rims.iter().find(|r| over(r.2) && [ends[0], mid, ends[1]].iter().all(|q| edge_distance(r.1, *q) < NEAR)) {
            m.tie.insert(e, r.0);
        }
    }
    Ok(m)
}

/// Numbered edges: those opposite each corner of each triangle, and the triangles beside them.
struct Edges {
    ends: Vec<(usize, usize)>,
    of: Vec<[usize; 3]>,
    beside: Vec<[usize; 2]>,
}

const NONE: usize = usize::MAX;

impl Mesh {
    fn edges(&self) -> Edges {
        let mut all: Vec<((usize, usize), usize, usize)> = self.tri.iter().enumerate().flat_map(|(i, t)| (0..3).map(move |k| (order(t[(k + 1) % 3], t[(k + 2) % 3]), i, k))).collect();
        all.par_sort_unstable();
        let mut e = Edges { ends: vec![], of: vec![[0; 3]; self.tri.len()], beside: vec![] };
        for (ends, i, k) in all {
            if e.ends.last() != Some(&ends) {
                e.ends.push(ends);
                e.beside.push([NONE; 2]);
            }
            e.of[i][k] = e.ends.len() - 1;
            let b = e.beside.last_mut().unwrap();
            b[usize::from(b[0] != NONE)] = i;
        }
        e
    }

    /// Edges as vectors, and the area.
    fn shape(&self, t: usize) -> ([P2; 3], f64) {
        let [a, b, c] = self.tri[t].map(|i| self.pos[i]);
        ([sub(c, b), sub(a, c), sub(b, a)], 0.5 * cross(sub(b, a), sub(c, a)))
    }

    /// Slope of the voltage with these values at the corners.
    fn slope(&self, t: usize, v: [f64; 3]) -> P2 {
        let (e, a) = self.shape(t);
        let f = |k: usize| (0..3).map(|i| v[i] * e[i][k]).sum::<f64>() / (2.0 * a);
        [-f(1), f(0)]
    }

    /// Cut the marked triangles in four, always across the longest edge first, and their
    /// neighbours as needed for edges to match. Angles stay above half of what they were.
    fn refine(&mut self, e: &Edges, marks: &[usize]) {
        let len = |i: usize| dist(self.pos[e.ends[i].0], self.pos[e.ends[i].1]);
        let long: Vec<usize> = e.of.iter().map(|t| (0..3).max_by(|a, b| (len(t[*a]), t[*a]).partial_cmp(&(len(t[*b]), t[*b])).unwrap()).unwrap()).collect();
        let mut mid = vec![NONE; e.ends.len()];
        let mut todo: Vec<usize> = marks.iter().flat_map(|t| e.of[*t]).collect();
        while let Some(i) = todo.pop() {
            if mid[i] == NONE {
                mid[i] = self.pos.len();
                let (a, b) = e.ends[i];
                self.pos.push([0.5 * (self.pos[a][0] + self.pos[b][0]), 0.5 * (self.pos[a][1] + self.pos[b][1])]);
                if let Some(g) = self.tie.remove(&(a, b)) {
                    self.tie.insert(order(a, mid[i]), g);
                    self.tie.insert(order(b, mid[i]), g);
                }
                todo.extend(e.beside[i].iter().filter(|t| **t != NONE).map(|t| e.of[*t][long[*t]]));
            }
        }
        for t in 0..e.of.len() {
            let k = long[t];
            let m = mid[e.of[t][k]];
            if m == NONE {
                continue;
            }
            let [a, b, c] = [0, 1, 2].map(|i| self.tri[t][(k + i) % 3]);
            // Halves (a, b, m) and (a, m, c); each may be cut again at its old edge.
            let mut new = vec![];
            for (half, old, first) in [([m, a, b], mid[e.of[t][(k + 2) % 3]], a), ([m, c, a], mid[e.of[t][(k + 1) % 3]], c)] {
                if old == NONE {
                    new.push(half);
                } else {
                    new.extend([[m, first, old], [m, old, half[2]]]);
                }
            }
            self.tri[t] = new[0];
            self.tri.extend(&new[1..]);
            self.of.extend(vec![self.of[t]; new.len() - 1]);
        }
    }
}

/// Copper as equations, solved for 1 A into each terminal.
struct Solved {
    n: usize,
    feed: Vec<usize>,
    /// Ohm from each fed terminal to each.
    unit: Mat<f64>,
    factor: Llt<usize, f64>,
}

impl Solved {
    /// Voltages everywhere for these currents into the terminals.
    fn volts(&self, amps: &[f64]) -> Vec<f64> {
        let mut x = Mat::zeros(self.n, 1);
        for (i, a) in self.feed.iter().zip(amps) {
            x[(*i, 0)] += a;
        }
        self.factor.solve_in_place(&mut x);
        x.col(0).iter().copied().collect()
    }
}

/// Solve for 1 A fed into each of `feed`. `conn` numbers the unknowns at the corners (or edges) of
/// each triangle; NONE is held at zero.
fn solve(n: usize, conn: &[[usize; 3]], local: &[[f64; 6]], scale: f64, links: &[([usize; 2], f64)], feed: &[usize]) -> Result<Solved, String> {
    let bad = |e: String| format!("the copper could not be solved: {e}");
    let mut list = Vec::with_capacity(6 * conn.len() + 3 * links.len() + n);
    let mut up: Vec<usize> = (0..=n).collect();
    let mut add = |a: usize, b: usize, v: f64| {
        let (x, y) = (root(&mut up, a.min(n)), root(&mut up, b.min(n)));
        up[x.min(y)] = x.max(y);
        if a != NONE && b != NONE {
            list.push(Triplet::new(a.max(b), a.min(b), v));
        }
    };
    for (c, k) in conn.iter().zip(local) {
        for i in 0..3 {
            let j = (i + 1) % 3;
            add(c[i], c[i], scale * k[i]);
            // Two corners on one contact share an unknown.
            add(c[i], c[j], scale * if c[i] == c[j] { 2.0 * k[3 + i] } else { k[3 + i] });
        }
    }
    for ([a, b], g) in links.iter().filter(|l| l.0[0] != l.0[1]) {
        add(*a, *a, *g);
        add(*b, *b, *g);
        add(*a, *b, -g);
    }
    // Scraps of copper cut off by a contact carry nothing.
    let loose: Vec<usize> = (0..n).filter(|i| root(&mut up, *i) != n).collect();
    if feed.iter().any(|f| loose.contains(f)) {
        return Err(bad("a contact touches no copper; move it or change its size".into()));
    }
    list.extend(loose.into_iter().map(|i| Triplet::new(i, i, 1.0)));
    let m = SparseColMat::<usize, f64>::try_new_from_triplets(n, n, &list).map_err(|e| bad(format!("{e:?}")))?;
    drop(list);
    let factor = m.sp_cholesky(Side::Lower).map_err(|e| bad(format!("{e:?}")))?;
    // A few at a time, as whole columns of many terminals on a large mesh would fill the memory.
    let mut unit = Mat::zeros(feed.len(), feed.len());
    for j in (0..feed.len()).step_by(8) {
        let mut x = Mat::from_fn(n, 8.min(feed.len() - j), |i, k| f64::from(feed[j + k] == i));
        factor.solve_in_place(&mut x);
        for k in 0..x.ncols() {
            feed.iter().enumerate().for_each(|(i, f)| unit[(i, j + k)] = x[(*f, k)]);
        }
    }
    Ok(Solved { n, feed: feed.to_vec(), unit, factor })
}

/// Terminals on one net: the reference, others held at a voltage, and those with a given current.
struct Net {
    zero: usize,
    held: Vec<usize>,
    fed: Vec<usize>,
}

/// What one of the two solutions says about the terminals.
struct Answer {
    /// Relative to the reference of the net, and current fed into the copper.
    v: Vec<f64>,
    i: Vec<f64>,
    /// Resistance each fed terminal sees with all held ones at zero.
    own: Vec<f64>,
}

/// Combine unit currents so that held terminals get their voltage. `r` is ohm between terminals.
fn combine(nets: &[Net], ends: &[Terminal], r: &dyn Fn(usize, usize) -> f64) -> Result<Answer, String> {
    let n = ends.len();
    let mut out = Answer { v: vec![0.0; n], i: vec![0.0; n], own: vec![0.0; n] };
    let volts = |k: usize| if let Drive::Volts(v) = ends[k].drive { v } else { 0.0 };
    for net in nets {
        for &k in &net.fed {
            out.i[k] = if let Drive::Amps(a) = ends[k].drive { -a } else { 0.0 };
        }
        let h = &net.held;
        // First column the voltages to make up, then what each fed terminal does to the held ones.
        let need = Mat::from_fn(h.len(), 1 + net.fed.len(), |a, b| {
            if b > 0 { r(h[a], net.fed[b - 1]) } else { volts(h[a]) - volts(net.zero) - net.fed.iter().map(|f| r(h[a], *f) * out.i[*f]).sum::<f64>() }
        });
        let got = if h.is_empty() { need } else { Mat::from_fn(h.len(), h.len(), |a, b| r(h[a], h[b])).partial_piv_lu().solve(&need) };
        for (a, k) in h.iter().enumerate() {
            out.v[*k] = volts(*k) - volts(net.zero);
            out.i[*k] = got[(a, 0)];
            if !got[(a, 0)].is_finite() {
                return Err(format!("{} and {} are both held and joined without resistance; hold only one of them", ends[net.zero].name, ends[*k].name));
            }
        }
        for (b, &k) in net.fed.iter().enumerate() {
            out.v[k] = net.fed.iter().chain(h).map(|j| r(k, *j) * out.i[*j]).sum();
            out.own[k] = r(k, k) - h.iter().enumerate().map(|(a, j)| r(k, *j) * got[(a, b + 1)]).sum::<f64>();
        }
        out.i[net.zero] = -net.fed.iter().chain(h).map(|k| out.i[*k]).sum::<f64>();
    }
    Ok(out)
}

/// How far off copper a point may be, in mm, and still count as on it.
const ON: f64 = 0.01;

/// The net of the copper at a point: what is drawn there goes before a pour or plane around it.
fn net_at(d: &Design, layer: usize, p: P2) -> Option<String> {
    // Points often lie on the very end of a trace.
    let holds = |s: &design::Shape| { let o = s.outline.polygon(); inside(&o, p) || design::edge_distance(&o, p) < ON };
    let on = |pour: bool| d.shapes.iter().filter(move |s| s.layer == layer && !s.cut && !s.tie && s.pour.is_some() == pour).filter(|s| holds(s)).find_map(|s| s.net.clone());
    let via = || d.vias.iter().find(|v| v.span.0 <= layer && layer <= v.span.1 && dist(v.at, p) < v.pad / 2.0 + ON).and_then(|v| v.net.clone());
    on(false).or_else(via).or_else(|| on(true)).or_else(|| d.stack.plane_net(layer).map(str::to_owned))
}

fn read_terminals(d: &Design, a: &Args, p: &Params, scale: f64) -> Result<Vec<Terminal>, String> {
    let mut out: Vec<Terminal> = vec![];
    for (i, t) in a.terminals.iter().enumerate() {
        let one = || -> Result<Vec<Terminal>, String> {
            let t: RawTerminal = args::read(t)?;
            let len = |v: &Value, what: &str| length(v, p, what, scale);
            let drive = match (&t.v, &t.a) {
                (Some(v), None) => Drive::Volts(value(v, p, "v")?),
                (None, Some(a)) => Drive::Amps(value(a, p, "a")?),
                _ => return Err("give either v (volts it is held at; its current is worked out) or a (amps it draws; negative feeds in), not both. For the resistance between two points: \"v\": 0 at one, \"a\": 1 at the other".into()),
            };
            let layer = d.stack.find(&t.layer)?;
            let point = |v: &Value| match v.as_array().map(Vec::as_slice) {
                Some([x, y]) => Ok(d.drawn_in(layer, [len(x, "at")?, len(y, "at")?])),
                _ => Err("at is [x, y], or a list of those for several pins".to_owned()),
            };
            let points = |v: &Value| match v.as_array() {
                Some(l) if !l.is_empty() && l.iter().all(Value::is_array) => l.iter().map(point).collect::<Result<Vec<P2>, _>>(),
                _ => Ok(vec![point(v)?]),
            };
            let at = points(&t.at)?;
            let size = match &t.size {
                None => None,
                Some(Value::Array(s)) if s.len() == 2 => Some([len(&s[0], "size")?, len(&s[1], "size")?]),
                Some(Value::Array(_)) => return Err("size is a diameter or [width, height]".into()),
                Some(s) => Some([len(s, "size")?, 0.0]),
            };
            if size.is_some_and(|s| !(s[0] > 0.0 && s[1] >= 0.0)) {
                return Err("size must be positive".into());
            }
            let name = t.name.unwrap_or_else(|| format!("T{}", i + 1));
            // Pins on different nets would be shorted by the part.
            let net = |p: &P2| net_at(d, layer, *p);
            let same = |l: &[P2]| l.iter().find_map(|p| net(p).filter(|n| net(&l[0]).is_some_and(|m| m != *n)));
            if let Some(n) = same(&at) {
                return Err(format!("the points in at are on different nets, {} and {n}; at lists pins of one net. Put the ground pins of the part in return", net(&at[0]).unwrap()));
            }
            let mut out = vec![];
            if let Some(b) = &t.back {
                let b = points(b)?;
                if let Some(n) = net(&b[0]).filter(|n| net(&at[0]).as_ref() == Some(n)) {
                    return Err(format!("at and return are both on net {n}; return is where the current goes back, usually ground"));
                }
                if let Some(n) = same(&b) {
                    return Err(format!("the points in return are on different nets, {} and {n}", net(&b[0]).unwrap()));
                }
                let drive = match drive { Drive::Volts(_) => Drive::Volts(0.0), Drive::Amps(a) => Drive::Amps(-a) };
                out.push(Terminal { name: format!("{name} return"), at: b, layer, size, drive, back: true });
            }
            out.insert(0, Terminal { name, at, layer, size, drive, back: false });
            Ok(out)
        };
        for t in one().map_err(|e| format!("terminals[{i}]: {e}"))? {
            if out.iter().any(|o| o.name == t.name) {
                return Err(format!("terminals[{i}]: the name {} is used twice", t.name));
            }
            out.push(t);
        }
        if out.iter().map(|t| t.at.len()).sum::<usize>() > PINS {
            return Err(format!("terminals have over {PINS} pins together; give fewer, or a size that covers several"));
        }
    }
    if a.terminals.len() > 50 || out.len() < 2 {
        return Err("terminals must hold 2 to 50 entries, at least one with v; give the pins of one part as a list in at".into());
    }
    Ok(out)
}

/// Mistakes in the `dc` of a design that need no solving to see, if there are none in its copper.
pub fn check(v: &Value) -> Result<(), String> {
    if Design::parse(v)?.problems().0.is_empty() { work(v, true, &|| false).map(|_| ()) } else { Ok(()) }
}

/// Solve what the `dc` section of a design asks for.
pub fn analyze(v: &Value, stop: &(dyn Fn() -> bool + Sync)) -> Result<Report, String> {
    work(v, false, stop)
}

/// `look` ends it before anything is solved.
fn work(v: &Value, look: bool, stop: &(dyn Fn() -> bool + Sync)) -> Result<Report, String> {
    let cancelled = || if stop() { Err("cancelled".to_string()) } else { Ok(()) };
    let scale = design::scale_of(v)?;
    let d = Design::parse(v)?;
    let (errors, _) = d.problems();
    if !errors.is_empty() {
        return Err(errors.join("\n"));
    }
    let p = design::resolve_params(v.get("params"))?;
    let a: Args = args::read(v.get("dc").ok_or("give terminals")?)?;
    let ends = read_terminals(&d, &a, &p, scale)?;
    let warm = 1.0 + PER_DEGREE * (a.temp_c.unwrap_or(20.0) - 20.0);
    if !(-100.0..=300.0).contains(&a.temp_c.unwrap_or(20.0)) {
        return Err("temp_c must be -100 to 300".into());
    }
    let plating = a.plating_um.unwrap_or(25.0) * 1e-3;
    if !(1e-3..=1.0).contains(&plating) {
        return Err("plating_um must be 1 to 1000".into());
    }
    if a.max_drop_mv.is_some_and(|m| !(m > 0.0)) {
        return Err("max_drop_mv is a limit in mV and must be positive".into());
    }
    let mut out = Report { max_drop_mv: a.max_drop_mv, ..Default::default() };
    for l in 0..d.stack.0.len() {
        if let Some(own) = d.stack.plane_net(l) && let Some(s) = d.shapes.iter().find(|s| s.layer == l && !s.cut && s.net.as_deref() != Some(own)) {
            out.notes.push(format!("copper[{}] is drawn on {}, a solid plane, and does not interrupt it here; cut the plane around it if it should", s.number, d.stack.name(l)));
        }
    }

    // The edge of the board matters to solid planes only.
    let drawn: Vec<P2> = d.shapes.iter().filter(|s| !s.cut).flat_map(|s| s.outline.polygon()).chain(d.vias.iter().flat_map(|v| rect([v.at[0] - v.pad / 2.0, v.at[1] - v.pad / 2.0], [v.at[0] + v.pad / 2.0, v.at[1] + v.pad / 2.0]))).chain(ends.iter().flat_map(|t| t.at.clone())).collect();
    let (mut lo, mut hi) = bounds(&drawn);
    (0..2).for_each(|k| { lo[k] -= 1.0; hi[k] += 1.0 });
    if let Some(b) = &a.board {
        let b = b.iter().map(|x| length(x, &p, "board", scale)).collect::<Result<Vec<f64>, String>>()?;
        (lo, hi) = ([b[0].min(b[2]), b[1].min(b[3])], [b[0].max(b[2]), b[1].max(b[3])]);
        if hi[0] - lo[0] < 0.1 || hi[1] - lo[1] < 0.1 {
            return Err("board is [x0, y0, x1, y1] and must have area".into());
        }
    }
    let pieces = pieces(&d, (lo, hi), 1.0 / warm)?;
    let find = |layer: usize, at: P2| pieces.iter().enumerate().filter(|p| p.1.layer == layer).map(|(i, p)| (p.off(at), i)).min_by(|a, b| a.0.total_cmp(&b.0));
    let on = |layer: usize, at: P2, what: &str| match find(layer, at) {
        Some((off, i)) if off < ON => Ok(i),
        Some((off, _)) => Err(format!("{what} at {} is not on copper of {}; the nearest is {} away", d.unit.at(at), d.stack.name(layer), d.unit.len(off))),
        None => Err(format!("{what}: there is no copper on {}", d.stack.name(layer))),
    };

    // Contacts of terminals first, then of parts.
    let mut contacts: Vec<Contact> = vec![];
    let mut links: Vec<Link> = vec![];
    let mut shorts: Vec<[usize; 2]> = vec![];
    // The first pin of each terminal goes by the number of the terminal.
    for (i, at, t) in ends.iter().enumerate().map(|(i, t)| (i, t.at[0], t)).chain(ends.iter().enumerate().flat_map(|(i, t)| t.at[1..].iter().map(move |p| (i, *p, t)))) {
        let others: Vec<P2> = ends.iter().enumerate().filter(|(j, o)| *j != i && o.layer == t.layer).flat_map(|o| o.1.at.clone()).collect();
        let (poly, what) = landing(&d, t.layer, at, t.size, &|on| others.iter().any(|q| on(*q)), DISC);
        if contacts.len() >= ends.len() {
            shorts.push([i, contacts.len()]);
        }
        contacts.push(Contact { piece: on(t.layer, at, &t.name)?, poly, what, of: Some(i) });
    }
    let mut coils = vec![];
    for q in &d.parts {
        let ohm = match q.element {
            Element::R(r) => r,
            Element::L { .. } => 0.0,
            Element::C { .. } => continue,
        };
        let i = contacts.len();
        if matches!(q.element, Element::L { .. }) {
            coils.push((q.name.as_str(), i));
        }
        // Its two ends must stay apart, and it must not join terminals that share a piece of copper.
        let long = dist(q.from, q.to);
        for (at, far) in [(q.from, q.to), (q.to, q.from)] {
            let shared = |on: &dyn Fn(P2) -> bool| on(far) || ends.iter().filter(|t| t.layer == q.layer && t.at.iter().any(|p| on(*p))).count() > 1;
            contacts.push(Contact { piece: on(q.layer, at, &q.name)?, poly: landing(&d, q.layer, at, None, &shared, if long < DISC { 0.8 * long } else { DISC }).0, what: q.name.clone(), of: None });
        }
        if ohm > 0.0 { links.push(Link { ends: [i, i + 1], ohm, what: What::Part }) } else { shorts.push([i, i + 1]) }
    }
    // Barrels: one voltage on each layer they meet, and resistance between.
    let rho = 1e3 * warm / crate::materials::COPPER_SIGMA;
    let height = |l: usize| match &d.stack.0[l] { Layer::Copper { t, .. } => *t, Layer::Diel { h, .. } => *h };
    let section = |drill: f64| std::f64::consts::PI * (drill - plating.min(drill / 2.0)) * plating.min(drill / 2.0);
    let mut barrels: Vec<(usize, usize)> = vec![];
    for (k, v) in d.vias.iter().enumerate() {
        let mut last: Option<usize> = None;
        for l in v.span.0..=v.span.1 {
            let Some(i) = pieces.iter().position(|p| p.layer == l && p.has(v.at)) else { continue };
            barrels.push((k, i));
            let g = contacts.len() + barrels.len() - 1;
            if let Some(b) = last {
                let from = pieces[barrels[b - contacts.len()].1].layer;
                let long = (from + 1..l).map(height).sum::<f64>() + 0.5 * (height(from) + height(l));
                links.push(Link { ends: [b, g], ohm: rho * long / section(v.drill), what: What::Via(k) });
            }
            last = Some(g);
        }
    }
    let home = |g: usize| if g < contacts.len() { contacts[g].piece } else { barrels[g - contacts.len()].1 };

    // What is joined to what.
    let mut up: Vec<usize> = (0..pieces.len()).collect();
    for [a, b] in links.iter().map(|l| l.ends).chain(shorts.iter().copied()) {
        let (a, b) = (root(&mut up, home(a)), root(&mut up, home(b)));
        up[a] = b;
    }
    let mut nets: Vec<(usize, Vec<usize>)> = vec![];
    for (i, c) in contacts.iter().enumerate().take(ends.len()) {
        let r = root(&mut up, c.piece);
        match nets.iter_mut().find(|n| n.0 == r) {
            Some(n) => n.1.push(i),
            None => nets.push((r, vec![i])),
        }
    }
    let names = |l: &[usize]| l.iter().map(|i| ends[*i].name.as_str()).collect::<Vec<_>>().join(", ");
    let held = |i: &usize| matches!(ends[*i].drive, Drive::Volts(_));
    if let Some((_, l)) = nets.iter().find(|n| !n.1.iter().any(held)) {
        // Often two shapes were meant to touch.
        let mine = root(&mut up, contacts[l[0]].piece);
        let group: Vec<usize> = (0..pieces.len()).map(|i| root(&mut up, i)).collect();
        let to: Vec<usize> = nets.iter().map(|n| group[contacts[n.1[0]].piece]).filter(|g| *g != mine).collect();
        let gap = (0..pieces.len()).filter(|i| group[*i] == mine).flat_map(|i| (0..pieces.len()).filter(|j| to.contains(&group[*j])).map(move |j| (i, j))).filter(|(i, j)| pieces[*i].layer == pieces[*j].layer)
            .flat_map(|(i, j)| [(i, j), (j, i)]).flat_map(|(i, j)| pieces[i].outer.iter().map(move |p| (i, j, *p))).map(|(i, j, p)| (pieces[j].off(p), p, pieces[i].layer)).min_by(|a, b| a.0.total_cmp(&b.0)).filter(|g| g.0 < 0.1);
        let gap = gap.map_or(String::new(), |(g, p, l)| format!(" (gap of {} at {} on {})", d.unit.len(g), d.unit.at(p), d.stack.name(l)));
        let rest: Vec<String> = nets.iter().filter(|n| n.1 != *l).map(|n| names(&n.1)).collect();
        return Err(format!("nothing holds a voltage on the copper of {}{}{gap}. Give a terminal there v instead of a (0 for ground), or join the copper with vias or parts", names(l), if rest.is_empty() { String::new() } else { format!("; it is not joined to {}", rest.join(", nor to ")) }));
    }
    for (_, l) in nets.iter().filter(|n| n.1.len() == 1) {
        out.notes.push(format!("{} is joined to no other terminal, so it carries no current", names(l)));
    }

    // Copper that hangs on by one via or part, with no terminal, carries nothing.
    let wanted: Vec<usize> = nets.iter().filter(|n| n.1.len() > 1).map(|n| n.0).collect();
    let mut live: Vec<bool> = (0..pieces.len()).map(|i| wanted.contains(&root(&mut up, i))).collect();
    loop {
        let mut count = vec![0; pieces.len()];
        for [a, b] in links.iter().map(|l| l.ends).chain(shorts.iter().copied()).map(|e| e.map(home)).filter(|e| live[e[0]] && live[e[1]]) {
            count[a] += 1;
            count[b] += 1;
        }
        contacts.iter().filter(|c| c.of.is_some()).for_each(|c| count[c.piece] += 2);
        let Some(i) = (0..pieces.len()).find(|i| live[*i] && count[*i] < 2) else { break };
        live[i] = false;
    }
    if a.board.is_none() && (0..pieces.len()).any(|i| live[i] && d.stack.is_plane(pieces[i].layer)) {
        out.board = Some((lo, hi));
    }
    let nets: Vec<Net> = nets.into_iter().filter(|n| n.1.len() > 1).map(|(_, l)| {
        let (mut h, fed): (Vec<usize>, Vec<usize>) = l.into_iter().partition(held);
        Net { zero: h.remove(0), held: h, fed }
    }).collect();
    if nets.is_empty() {
        return Err(format!("no two terminals are joined by copper: {}. Join them with overlapping copper, vias or parts", names(&(0..ends.len()).collect::<Vec<_>>())));
    }

    // Contacts and barrels that overlap act as one.
    let rim = |k: usize| circle(d.vias[k].at, d.vias[k].drill / 2.0);
    let rims: Vec<Vec<P2>> = contacts.iter().map(|c| c.poly.clone()).chain(barrels.iter().map(|b| rim(b.0))).collect();
    let touch = |a: usize, b: usize| home(a) == home(b) && (rims[a].iter().any(|p| inside(&rims[b], *p)) || rims[b].iter().any(|p| inside(&rims[a], *p)));
    let mut one: Vec<usize> = (0..rims.len()).collect();
    let mut joined = one.clone();
    for a in (0..contacts.len()).filter(|a| live[home(*a)]) {
        for b in (a + 1..rims.len()).filter(|b| touch(a, *b)) {
            if let (Some(i), Some(j)) = (contacts[a].of, contacts.get(b).and_then(|c| c.of)) && i != j {
                return Err(format!("the contacts of {} ({}) and {} ({}) overlap; give them a smaller size", ends[i].name, contacts[a].what, ends[j].name, contacts[b].what));
            }
            shorts.push([a, b]);
            let (a, b) = (root(&mut joined, a), root(&mut joined, b));
            joined[a] = b;
        }
    }
    // Contacts of parts lie where they must, so they may still bridge what is close.
    for q in 0..contacts.len() {
        if let Some(i) = contacts[q].of && let Some(j) = (0..q).filter_map(|p| contacts[p].of.filter(|j| *j != i && root(&mut joined, p) == root(&mut joined, q))).next() {
            let by = (0..contacts.len()).find(|p| contacts[*p].of.is_none() && root(&mut joined, *p) == root(&mut joined, q)).map_or("a via", |p| contacts[p].what.as_str());
            return Err(format!("the contacts of {} and {} both overlap {by}, which would short them; give them a smaller size", ends[j].name, ends[i].name));
        }
    }
    for l in links.iter().filter(|l| matches!(l.what, What::Part)) {
        if root(&mut joined, l.ends[0]) == root(&mut joined, l.ends[1]) {
            out.notes.push(format!("the ends of {} lie on one contact, which bridges it, so it does nothing", contacts[l.ends[0]].what));
        }
    }
    if look {
        return Ok(out);
    }
    for [a, b] in shorts {
        let (a, b) = (root(&mut one, a), root(&mut one, b));
        one[a] = b;
    }
    let one: Vec<usize> = (0..one.len()).map(|g| root(&mut one, g)).collect();
    links.retain(|l| l.ends.iter().all(|e| live[home(*e)]));

    // Each piece may take many points, and there may be many pieces.
    let points = AtomicUsize::new(0);
    let fits = |n: usize| {
        let (needs, has) = (PER_NODE * n as f64, compute::memory().max(compute::ALWAYS));
        if needs <= has { Ok(()) } else { Err(format!("too large: this copper takes over {n} mesh points, which need {needs:.1} GB of memory, and {has:.1} GB may be used. Leave out copper that carries little of the current, or merge small holes")) }
    };
    let parts: Result<Vec<Mesh>, String> = (0..pieces.len()).into_par_iter().filter(|i| live[*i]).map(|i| {
        cancelled()?;
        fits(points.load(Relaxed))?;
        let m = triangulate(&pieces[i], i, &(0..rims.len()).filter(|g| home(*g) == i).map(|g| (g, rims[g].clone())).collect::<Vec<_>>())?;
        points.fetch_add(m.pos.len(), Relaxed);
        Ok(m)
    }).collect();
    let mut m = Mesh::default();
    for q in parts? {
        let n = m.pos.len();
        m.pos.extend(q.pos);
        m.tri.extend(q.tri.iter().map(|t| t.map(|i| i + n)));
        m.of.extend(q.of);
        m.tie.extend(q.tie.into_iter().map(|((a, b), g)| ((a + n, b + n), g)));
    }

    fits(m.pos.len())?;
    // With what refinement will add.
    let most = m.pos.len().max((10 * m.pos.len()).min(NODES + NODES / 4));
    let _room = compute::reserve(PER_NODE * most as f64, &|| stop()).ok();
    // Numbers for the voltages of contacts, in both solutions alike.
    let zeros: Vec<usize> = nets.iter().map(|n| one[n.zero]).collect();
    let mut number = vec![NONE; rims.len()];
    let mut count = 0;
    for g in (0..rims.len()).filter(|g| live[home(*g)] && !zeros.contains(&one[*g])) {
        if number[one[g]] == NONE {
            number[one[g]] = count;
            count += 1;
        }
        number[g] = number[one[g]];
    }
    let feed: Vec<usize> = nets.iter().flat_map(|n| n.held.iter().chain(&n.fed)).copied().collect();
    // Terminals joined to the reference without resistance need no solution.
    let feed: Vec<usize> = feed.into_iter().filter(|k| number[*k] != NONE).collect();
    let feeds: Vec<usize> = feed.iter().map(|k| number[*k]).collect();
    let wires: Vec<([usize; 2], f64)> = links.iter().map(|l| (l.ends.map(|e| number[e]), 1.0 / l.ohm)).collect();
    let net_of: Vec<usize> = (0..pieces.len()).map(|i| nets.iter().position(|n| root(&mut up, contacts[n.zero].piece) == root(&mut up, i)).unwrap_or(0)).collect();
    loop {
        cancelled()?;
        let e = m.edges();
        let mut corner = vec![NONE - 1; m.pos.len()];
        for ((a, b), g) in &m.tie {
            corner[*a] = number[*g];
            corner[*b] = number[*g];
        }
        let mut n = count;
        for t in m.tri.iter().flatten() {
            if corner[*t] == NONE - 1 {
                corner[*t] = n;
                n += 1;
            }
        }
        let mut middle: Vec<usize> = (0..e.ends.len()).map(|i| count + i).collect();
        for (i, ends) in e.ends.iter().enumerate() {
            if let Some(g) = m.tie.get(ends) {
                middle[i] = number[*g];
            }
        }
        // Close the gaps left by tied edges.
        let mut nm = count;
        for x in middle.iter_mut().filter(|x| **x != NONE && **x >= count) {
            *x = nm;
            nm += 1;
        }
        let local: Vec<[f64; 6]> = (0..m.tri.len()).into_par_iter().map(|t| {
            let (s, area) = m.shape(t);
            let k = pieces[m.of[t]].sheet / (4.0 * area);
            [dot(s[0], s[0]) * k, dot(s[1], s[1]) * k, dot(s[2], s[2]) * k, dot(s[0], s[1]) * k, dot(s[1], s[2]) * k, dot(s[2], s[0]) * k]
        }).collect();
        let conn: [Vec<[usize; 3]>; 2] = [m.tri.iter().map(|t| t.map(|i| corner[i])).collect(), e.of.iter().map(|t| t.map(|i| middle[i])).collect()];
        let (low, high) = rayon::join(|| solve(n, &conn[0], &local, 1.0, &wires, &feeds), || solve(nm, &conn[1], &local, 4.0, &wires, &feeds));
        let x = [low?, high?];
        let col = |k: usize| feed.iter().position(|f| *f == k);
        let both: Vec<Answer> = x.iter().map(|x| combine(&nets, &ends, &|a, b| if let (Some(i), Some(j)) = (col(a), col(b)) { x.unit[(i, j)] } else { 0.0 })).collect::<Result<_, _>>()?;
        // The voltage everywhere, from the currents.
        let field: Vec<Vec<f64>> = x.iter().zip(&both).map(|(x, s)| x.volts(&feed.iter().map(|k| s.i[*k]).collect::<Vec<_>>())).collect();
        let at = |s: usize, i: usize| if i == NONE { 0.0 } else { field[s][i] };
        let slopes: Vec<[P2; 2]> = (0..m.tri.len()).into_par_iter().map(|t| {
            let c = m.slope(t, conn[1][t].map(|i| at(1, i)));
            [m.slope(t, conn[0][t].map(|i| at(0, i))), [-2.0 * c[0], -2.0 * c[1]]]
        }).collect();

        // Errors: the two solutions differ by `gap` in energy, for the real currents and for 1 A
        // into each terminal; half the product of the roots bounds the error of their mean.
        let [low, high] = [&both[0], &both[1]];
        let power: Vec<f64> = nets.iter().map(|n| n.held.iter().chain(&n.fed).map(|k| 0.5 * (low.v[*k] * low.i[*k] + high.v[*k] * high.i[*k])).sum()).collect();
        let gap: Vec<f64> = nets.iter().map(|n| (n.fed.iter().map(|k| low.i[*k] * (high.v[*k] - low.v[*k])).sum::<f64>() + n.held.iter().map(|k| low.v[*k] * (low.i[*k] - high.i[*k])).sum::<f64>()).max(0.0)).collect();
        let err = |n: usize, k: usize| 0.5 * (gap[n] * (high.own[k] - low.own[k]).max(0.0)).sqrt();
        let v = |k: usize| 0.5 * (low.v[k] + high.v[k]);
        let good = nets.iter().enumerate().all(|(i, n)| {
            let most = n.fed.iter().map(|k| v(*k).abs()).fold(0.0, f64::max);
            gap[i] <= 0.02 * power[i] && n.fed.iter().all(|k| err(i, *k) <= (0.01 * v(*k).abs()).max(0.002 * most))
        });
        if !good && m.pos.len() < NODES {
            // Refine where the two differ most, until half of the difference is dealt with.
            let mut worst: Vec<(f64, usize)> = (0..m.tri.len()).map(|t| {
                let [a, b] = slopes[t];
                let (_, area) = m.shape(t);
                (pieces[m.of[t]].sheet * area * (a[0] - b[0]).hypot(a[1] - b[1]).powi(2) / power[net_of[m.of[t]]].max(1e-30), t)
            }).collect();
            worst.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
            let mut left = 0.5 * worst.iter().map(|w| w.0).sum::<f64>();
            let marks: Vec<usize> = worst.iter().take_while(|w| { let go = left > 0.0; left -= w.0; go }).map(|w| w.1).collect();
            // Each cut takes up to three points, and more to match around it.
            let marks = &marks[..marks.len().min((NODES + NODES / 4 - m.pos.len()) / 3)];
            if !marks.is_empty() {
                m.refine(&e, marks);
                continue;
            }
        }

        out.nodes = m.pos.len();
        for (i, n) in nets.iter().enumerate() {
            let Drive::Volts(zero) = ends[n.zero].drive else { unreachable!() };
            for &k in [n.zero].iter().chain(&n.held).chain(&n.fed) {
                let t = &ends[k];
                let is_held = held(&k);
                out.ends.push(End { index: k, name: t.name.clone(), contact: contacts[k].what.clone(), sized: t.size.is_some(), held: is_held, v: zero + v(k), drop: v(k), err: if is_held { 0.0 } else { err(i, k) }, a: -0.5 * (low.i[k] + high.i[k]), back: t.back });
            }
            if let [k] = n.held.iter().chain(&n.fed).copied().collect::<Vec<_>>()[..] {
                let r = |x: &Solved| col(k).map_or(0.0, |j| x.unit[(j, j)]);
                out.ohms.push((n.zero, k, 0.5 * (r(&x[0]) + r(&x[1])), 0.5 * (r(&x[1]) - r(&x[0]))));
            }
        }
        // Heat in the sheets, which with that in vias and parts must make up the power fed in.
        out.lost = (0..m.tri.len()).map(|t| 0.5 * pieces[m.of[t]].sheet * m.shape(t).1 * slopes[t].iter().map(|s| dot(*s, *s)).sum::<f64>()).sum();
        let mut most: HashMap<usize, f64> = HashMap::new();
        for l in &links {
            let amps = [0, 1].map(|s| (at(s, number[l.ends[0]]) - at(s, number[l.ends[1]])) / l.ohm);
            let (i, heat) = (0.5 * (amps[0] + amps[1]).abs(), 0.5 * l.ohm * (amps[0].powi(2) + amps[1].powi(2)));
            match l.what {
                What::Via(k) => {
                    let m = most.entry(k).or_default();
                    *m = m.max(i);
                    out.lost += heat;
                }
                What::Part => out.parts += heat,
            }
        }
        out.vias = most.into_iter().map(|(k, i)| (d.vias[k].at, i, ipc_rise(i, section(d.vias[k].drill), false))).collect();
        out.vias.sort_by(|a, b| b.1.total_cmp(&a.1).then(a.0.partial_cmp(&b.0).unwrap()));
        let near: Vec<Near> = (0..rims.len()).filter(|g| live[home(*g)]).map(|g| {
            let (lo, hi) = bounds(&rims[g]);
            let small = (hi[0] - lo[0]).min(hi[1] - lo[1]);
            (home(g), &rims[g][..], (lo, hi), if g < contacts.len() { 0.25 * small } else { 0.5 * small }, small)
        }).collect();
        out.spots = crowded(&d, &m, &e, &pieces, &slopes, &near, 293.0 + a.temp_c.unwrap_or(20.0) - 20.0);
        break;
    }
    let coils: Vec<&str> = coils.into_iter().filter(|c| live[contacts[c.1].piece] && live[contacts[c.1 + 1].piece]).map(|c| c.0).collect();
    if !coils.is_empty() {
        out.notes.push(format!("{} taken as a short; to count its dc resistance make it a part with r", coils.join(", ")));
    }
    Ok(out)
}

/// Run the `dc` section of a design and put the result in words.
pub fn run(v: &Value, stop: &(dyn Fn() -> bool + Sync)) -> Result<String, String> {
    let r = analyze(v, stop)?;
    let d = Design::parse(v)?;
    let mut out = String::new();
    let mv = |v: f64| num3(v.abs() * 1e3);
    let u = |mm: f64| d.unit.bare(mm);
    let wide = |mm: f64| format!("{} {}", num3(d.unit.exact(mm)), d.unit.name());
    let name = |i: usize| r.ends.iter().find(|e| e.index == i).map_or("", |e| &e.name);
    // Of many loads the worst will do.
    let back = |e: &End| r.ends.iter().find(|b| b.back && b.index == e.index + 1);
    // What a load loses, on the way back too if that was given.
    let lost = |e: &End| back(e).map_or(-e.drop, |b| b.drop - e.drop);
    let sag = |e: &End| lost(e).abs();
    let word = |e: &End| if lost(e) < 0.0 { "rise" } else { "drop" };
    // A return is part of the line of its load, unless that is on copper that goes nowhere.
    let part = |e: &End| e.back && r.ends.iter().any(|x| x.index + 1 == e.index);
    let mut loads: Vec<&End> = r.ends.iter().filter(|e| !e.held && !part(e)).collect();
    loads.sort_by(|a, b| sag(b).total_cmp(&sag(a)));
    let brief = loads.len() > 12;
    for e in r.ends.iter().filter(|e| !brief || e.held || loads[..6].iter().any(|l| l.index == e.index)) {
        if part(e) {
            // The return of a source matters if current takes another way.
            if e.held && r.ends.iter().any(|x| x.index + 1 == e.index && (x.a + e.a).abs() > 0.001 * e.a.abs()) {
                writeln!(out, "{} at {} V: {} {} A", e.name, num(e.v), if e.a > 0.0 { "takes in" } else { "gives" }, num3(e.a.abs())).unwrap();
            }
        } else if let Some(b) = back(e).filter(|_| !e.held) {
            // Either may go the other way, if other loads feed in.
            let sign = lost(e).signum();
            let (there, back) = (-e.drop * sign, b.drop * sign);
            writeln!(out, "{} {} A: sees {:.4} V, {} {}{} mV {} {} mV in return = {} mV", e.name, num(e.a), e.v - b.v, word(e), if there < 0.0 { "-" } else { "" }, mv(there), if back < 0.0 { "-" } else { "+" }, mv(back), mv(sag(e))).unwrap();
        } else if e.held {
            writeln!(out, "{} held at {} V: {} {} A", e.name, num(e.v), if e.a > 0.0 { "takes in" } else { "gives" }, num3(e.a.abs())).unwrap();
        } else {
            writeln!(out, "{} {} A: {:.4} V, {} {} mV", e.name, num(e.a), e.v, word(e), mv(e.drop)).unwrap();
        }
    }
    if brief {
        writeln!(out, "{} more loads: {} down to {} mV", loads.len() - 6, mv(sag(loads[6])), mv(sag(loads[loads.len() - 1]))).unwrap();
    }
    if let Some(most) = r.max_drop_mv {
        // By how far each is over at least, and at most.
        let off = |e: &End| back(e).map_or(e.err, |b| e.err + b.err);
        let over = |e: &End| sag(e) - most * 1e-3;
        let bad: Vec<String> = loads.iter().filter(|e| over(e) > off(e)).map(|e| format!("{} by {} mV{}", e.name, mv(over(e)), if lost(e) < 0.0 { " (a rise)" } else { "" })).collect();
        let close: Vec<String> = loads.iter().filter(|e| over(e).abs() <= off(e)).map(|e| format!("{} at {} mV +-{}", e.name, num(sag(e) * 1e3), mv(off(e)))).collect();
        let close = if close.is_empty() { String::new() } else { format!("too close to call: {}", close.join(", ")) };
        writeln!(out, "at most {most} mV: {}", if loads.is_empty() {
            "nothing to check, as no terminal draws current; give the loads with a".into()
        } else if !bad.is_empty() {
            format!("FAIL, over at {}{}{close}", bad.join(", "), if close.is_empty() { "" } else { "; " })
        } else if close.is_empty() {
            "PASS".into()
        } else {
            close
        }).unwrap();
    }
    for (a, b, ohm, err) in &r.ohms {
        writeln!(out, "resistance {} to {}: {} mohm +-{:.1}%", name(*a), name(*b), num(ohm * 1e3), (100.0 * err / ohm.max(1e-12)).max(0.1)).unwrap();
    }
    write!(out, "lost: {} mW in copper", num3(r.lost * 1e3)).unwrap();
    if r.parts > 0.0 {
        write!(out, ", {} mW in parts", num3(r.parts * 1e3)).unwrap();
    }
    // Drops next to nothing may have large errors without mattering.
    let most = loads.iter().map(|e| e.drop.abs()).fold(0.0, f64::max);
    let worst = r.ends.iter().filter(|e| !e.held).filter(|e| e.drop.abs() > 0.1 * most).map(|e| e.err / e.drop.abs()).fold(0.0, f64::max);
    if most > 0.0 && r.ohms.len() < loads.len() {
        write!(out, "; mesh error of drops up to {:.1}%", (100.0 * worst).max(0.1)).unwrap();
    }
    let busy: Vec<_> = r.vias.iter().filter(|v| v.1 > 1e-6).collect();
    if !busy.is_empty() {
        let list: Vec<String> = busy.iter().take(2).map(|v| format!("{} A at {} {}", num3(v.1), d.unit.at(v.0), degrees(v.2))).collect();
        write!(out, "\nvias: {} carry current, most {}", busy.len(), list.join(", ")).unwrap();
    }
    if !r.spots.is_empty() {
        let list: Vec<String> = r.spots.iter().map(|s| {
            let what = s.neck.map_or(format!("crowds to {} A/mm in wide copper", num3(s.dense)), |(amps, w)| format!("{} A through {}, {} long", num3(amps), wide(w), wide(s.long)));
            format!("{} {} {what} {}", d.stack.name(s.layer), d.unit.at(s.at.map(|x| (x * 10.0).round() / 10.0)), degrees(s.rise))
        }).collect();
        write!(out, "\nhottest copper: {}", list.join("; ")).unwrap();
    }
    if busy.iter().map(|v| v.2).chain(r.spots.iter().map(|s| s.rise)).any(|c| c >= 1.0) {
        out += "\n+C: estimate by IPC-2221; vias between wide copper run cooler";
    }
    let over = busy.iter().filter(|v| v.2 > HOT).count();
    if over > 0 {
        write!(out, "\nwarning: {over} of the vias over +{HOT} C; add more next to the busiest, or enlarge them").unwrap();
    }
    if r.spots.first().is_some_and(|s| s.rise > HOT) {
        write!(out, "\nwarning: copper over +{HOT} C; widen it there, or add a layer in parallel").unwrap();
    }
    let assumed: Vec<String> = r.ends.iter().filter(|e| e.contact.starts_with("disc") && !e.sized).map(|e| format!("{} a {}", e.name, e.contact)).collect();
    if !assumed.is_empty() {
        write!(out, "\nno pad is drawn at these, so contact taken as: {}; set size if not", assumed.join(", ")).unwrap();
    }
    if let Some((lo, hi)) = r.board {
        write!(out, "\nplanes taken to end at [{}, {}, {}, {}]; set board if not", u(lo[0]), u(lo[1]), u(hi[0]), u(hi[1])).unwrap();
    }
    for n in &r.notes {
        write!(out, "\nnote: {n}").unwrap();
    }
    Ok(out)
}

/// Three significant figures are plenty here.
fn num3(v: f64) -> String {
    let unit = 10f64.powf(v.abs().max(1e-12).log10().floor() - 2.0);
    num((v / unit).round() * unit)
}

fn degrees(rise: f64) -> String {
    if rise > 100.0 { "(over +100 C)".into() } else if rise < 1.0 { "(under +1 C)".into() } else { format!("(+{rise:.0} C)") }
}

/// Piece, outline and bounds of a contact, how far around it current crowds because of it, and its
/// smaller side.
type Near<'a> = (usize, &'a [P2], (P2, P2), f64, f64);

/// The places where current heats narrow copper most, worst first.
fn crowded(d: &Design, m: &Mesh, e: &Edges, pieces: &[Piece], slopes: &[[P2; 2]], near: &[Near], kelvin: f64) -> Vec<Spot> {
    let flow = |t: usize| slopes[t][1].map(|s| -s * pieces[m.of[t]].sheet);
    let size = |t: usize| { let k = flow(t); k[0].hypot(k[1]) };
    let heat = |k: f64, t: usize| k * k / pieces[m.of[t]].sheet;
    let centre = |t: usize| { let [a, b, c] = m.tri[t].map(|i| m.pos[i]); [(a[0] + b[0] + c[0]) / 3.0, (a[1] + b[1] + c[1]) / 3.0] };
    let mut list: Vec<usize> = (0..m.tri.len()).filter(|t| size(*t) > 1e-9).collect();
    list.sort_unstable_by(|a, b| heat(size(*b), *b).total_cmp(&heat(size(*a), *a)));
    // Length and current across it in direction `n`, up to `far`, the edge of the copper, or where
    // the current is less dense than `least`.
    let walk = |start: usize, n: P2, far: f64, least: f64| {
        let (mut t, mut from, mut p, mut long, mut amps) = (start, NONE, centre(start), 0.0, 0.0);
        for _ in 0..100_000 {
            // Leave through the nearest edge ahead.
            let ahead = (0..3).filter(|k| e.of[t][*k] != from).filter_map(|k| {
                let (a, b) = (m.pos[m.tri[t][(k + 1) % 3]], m.pos[m.tri[t][(k + 2) % 3]]);
                let den = cross(n, sub(b, a));
                (den > 0.0).then(|| (cross(sub(a, p), sub(b, a)) / den, k))
            }).min_by(|a, b| a.0.total_cmp(&b.0));
            let Some((s, k)) = ahead else { break };
            let s = s.max(0.0).min(far - long);
            amps += cross(flow(t), n) * s;
            long += s;
            p = [p[0] + n[0] * s, p[1] + n[1] * s];
            from = e.of[t][k];
            let next = e.beside[from].iter().copied().find(|x| *x != t && *x != NONE);
            match next {
                Some(x) if long < far && size(x) >= least => t = x,
                _ => break,
            }
        }
        (long, amps)
    };
    let across = |t: usize, far: f64| {
        let k = flow(t);
        let n = [-k[1] / size(t), k[0] / size(t)];
        let (a, b) = (walk(t, n, far, 0.0), walk(t, [-n[0], -n[1]], far, 0.0));
        (a.0 + b.0, (a.1 - b.1).abs())
    };
    let copper = |l: &Layer| matches!(l, Layer::Copper { .. });
    let outer = [d.stack.0.iter().position(copper), d.stack.0.iter().rposition(copper)];
    // The densest triangle of every square millimetre.
    let mut tried: HashSet<(usize, i64, i64)> = HashSet::new();
    let mut close = tried.clone();
    let mut found: Vec<Spot> = vec![];
    for t in list {
        let (p, i) = (centre(t), m.of[t]);
        let cell = (i, p[0].floor() as i64, p[1].floor() as i64);
        if tried.contains(&cell) {
            continue;
        }
        // Current crowds around a contact, which says nothing about the copper. But copper narrower
        // than the contact is a neck, however close.
        let beside = |n: &&Near| n.0 == i && (0..2).all(|k| p[k] > n.2.0[k] - n.3 && p[k] < n.2.1[k] + n.3) && (inside(n.1, p) || edge_distance(n.1, p) < n.3);
        if let Some(n) = near.iter().find(beside) {
            let cell = (i, (4.0 * p[0]).floor() as i64, (4.0 * p[1]).floor() as i64);
            if inside(n.1, p) || !close.insert(cell) || across(t, f64::MAX).0 > 0.8 * n.4 {
                continue;
            }
        }
        tried.insert(cell);
        let (w, amps) = across(t, WINDOW / 2.0);
        let dense = amps / w;
        let (w, amps) = across(t, f64::MAX);
        let neck = (dense < 2.0 * amps / w).then_some((amps, w));
        let k = flow(t).map(|x| x / size(t));
        let long = walk(t, k, 1e3, 0.5 * dense).0 + walk(t, [-k[0], -k[1]], 1e3, 0.5 * dense).0;
        let (amps, wide) = neck.unwrap_or((dense * WINDOW, WINDOW));
        let layer = pieces[i].layer;
        let Layer::Copper { t, .. } = d.stack.0[layer] else { unreachable!() };
        let rise = ipc_rise(amps, wide * t, outer.contains(&Some(layer))).min(neck_rise(dense / pieces[i].sheet * long, kelvin));
        found.push(Spot { at: p, layer, dense, neck, long, rise });
        if tried.len() >= 3000 {
            break;
        }
    }
    found.sort_by(|a, b| b.rise.total_cmp(&a.rise));
    let mut out: Vec<Spot> = vec![];
    for s in found {
        let same = |o: &Spot| s.layer == o.layer && (dist(s.at, o.at) < WINDOW.max(0.5 * (s.long + o.long)) || matches!((s.neck, o.neck), (Some(a), Some(b)) if (a.0 / b.0 - 1.0).abs() < 0.03 && (a.1 / b.1 - 1.0).abs() < 0.03));
        if out.len() == 2 || out.first().is_some_and(|o| s.rise < 0.2 * o.rise) {
            break;
        }
        if !out.iter().any(same) {
            out.push(s);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;
    use std::f64::consts::PI;

    /// Ohm per square of 35 um copper at 20 C.
    const SQUARE: f64 = 1.0 / (5.8e7 * 35e-6);

    fn board(copper: Value, vias: Value, dc: Value) -> Value {
        json!({"stackup": [{"copper":"top"},{"er":4.3,"h":1.0},{"copper":"bot"}], "copper": copper, "vias": vias, "dc": dc})
    }

    /// Resistance between the two terminals, which must be right within its own error bar and `tol`.
    fn ohms(v: Value, exact: f64, tol: f64) -> f64 {
        let t = std::time::Instant::now();
        let r = analyze(&v, &|| false).unwrap();
        let (_, _, ohm, err) = r.ohms[0];
        println!("{:.6} mohm, exact {:.6}, off {:+.3}%, bound {:.3}%, {} nodes, {:?}", ohm * 1e3, exact * 1e3, 100.0 * (ohm / exact - 1.0), 100.0 * err / ohm, r.nodes, t.elapsed());
        assert!((ohm / exact - 1.0).abs() < tol && (ohm - exact).abs() < err + 1e-3 * exact, "{ohm} {exact} {err}");
        ohm
    }

    fn two(a: Value, b: Value, size: Value) -> Value {
        json!({"terminals": [{"name":"A","at":a,"layer":"top","v":0,"size":size}, {"name":"B","at":b,"layer":"top","a":-1,"size":size}]})
    }

    #[test]
    fn strip_and_corner() {
        let line = |pts: Value| json!([{"layer":"top","path":pts,"width":2}]);
        // Contacts cover the first and last millimetre.
        ohms(board(line(json!([[0,0],[50,0]])), json!([]), two(json!([0,0]), json!([50,0]), json!([2,2]))), 24.0 * SQUARE, 1e-6);
        let mut warm = two(json!([0,0]), json!([50,0]), json!([2,2]));
        warm["temp_c"] = json!(70);
        ohms(board(line(json!([[0,0],[50,0]])), json!([]), warm), 24.0 * SQUARE * (1.0 + 0.00393 * 50.0), 1e-6);
        // Two squares to the corner, the corner itself, and two more.
        ohms(board(line(json!([[0,0],[6,0],[6,6]])), json!([]), two(json!([0,0]), json!([6,6]), json!([2,2]))), (4.0 + 0.5587) * SQUARE, 4e-3);
    }

    #[test]
    fn round_contacts() {
        // A ring drawn as a pad, with a slit, around a disc: ln(b/a) / 2 pi.
        let arc = |r: f64, back: bool| (0..=128).map(move |i| { let a = 2.0 * PI * f64::from(if back { 128 - i } else { i }) / 128.0; json!([r * a.cos(), r * a.sin()]) });
        let ring: Vec<Value> = arc(2.4, false).chain(arc(2.0, true)).collect();
        let copper = json!([{"layer":"top","circle":[0,0,2.2]}, {"layer":"top","poly":ring}]);
        let dc = json!({"terminals": [{"at":[2.2,0.01],"layer":"top","v":0}, {"at":[0,0],"layer":"top","a":1,"size":0.4}]});
        ohms(board(copper, json!([]), dc), 10f64.ln() / (2.0 * PI) * SQUARE, 3e-3);
        // Two discs on a wide sheet: acosh(distance / diameter) / pi.
        let sheet = json!([{"layer":"top","rect":[-250,-250,250,250]}]);
        ohms(board(sheet, json!([]), two(json!([-5,0]), json!([5,0]), json!(1))), 10f64.acosh() / PI * SQUARE, 4e-3);
    }

    #[test]
    fn vias_and_layers() {
        let barrel = 1.035 / (5.8e4 * PI * 0.275 * 0.025);
        let pads = json!([{"layer":["top","bot"],"rect":[0,0,2,1]}]);
        let ends = |size: Value| json!({"terminals": [{"at":[1,0.5],"layer":"top","v":0,"size":size}, {"at":[1,0.5],"layer":"bot","a":1,"size":size}]});
        // Contacts over the pads leave the barrels alone.
        ohms(board(pads.clone(), json!([{"at":[1,0.5],"drill":0.3}]), ends(json!([2,1]))), barrel, 1e-6);
        ohms(board(pads, json!([{"at":[0.5,0.5],"drill":0.3},{"at":[1.5,0.5],"drill":0.3}]), ends(json!([2,1]))), barrel / 2.0, 1e-6);

        // Two layers side by side, joined under the contacts at both ends.
        let long = json!([{"layer":["top","bot"],"path":[[0,0],[50,0]],"width":2}]);
        let mut v = board(long, json!([{"at":[0.5,0],"drill":0.3},{"at":[49.5,0],"drill":0.3}]), two(json!([0,0]), json!([50,0]), json!([2,2])));
        v["stackup"][2]["t"] = json!(0.07);
        let r = analyze(&v, &|| false).unwrap();
        // The lower one has twice the copper, but two barrels and the way to them in series.
        let i = r.vias[0].1;
        let low = 24.0 * SQUARE / 2.0 + 2.0 * (1.0525 / (5.8e4 * PI * 0.275 * 0.025));
        println!("lower layer carries {i:.4} A, without spreading {:.4}", 24.0 * SQUARE / (24.0 * SQUARE + low));
        assert!((i - 24.0 * SQUARE / (24.0 * SQUARE + low)).abs() < 0.03 && (r.vias[1].1 - i).abs() < 1e-6 * i);
    }

    /// Twelve volts in, loads on two layers, a resistor on the way and a second supply.
    #[test]
    fn currents_and_power_balance() {
        let copper = json!([{"layer":"top","rect":[0,0,10,8]},{"layer":"top","rect":[12,0,30,8]},{"layer":"bot","rect":[20,0,50,20]}]);
        let mut v = board(copper, json!([{"along":[[22,1],[22,7]],"pitch":1.2,"drill":0.3}]), json!({"terminals": [
            {"name":"IN","at":[2,4],"layer":"top","v":12}, {"name":"AUX","at":[45,18],"layer":"bot","v":11.99},
            {"name":"U1","at":[28,4],"layer":"top","a":2}, {"name":"U2","at":[45,4],"layer":"bot","a":3}]}));
        v["parts"] = json!([{"name":"R1","layer":"top","from":[10,4],"to":[12,4],"r":0.002}]);
        let r = analyze(&v, &|| false).unwrap();
        println!("{r:?}");
        assert!(r.ends.iter().map(|e| e.a).sum::<f64>().abs() < 1e-9);
        // Copper heat is summed over the mesh, so this is no identity.
        let given: f64 = -r.ends.iter().map(|e| e.a * e.v).sum::<f64>();
        let i = -r.ends[0].a;
        assert!((r.parts - 0.002 * i * i).abs() < 1e-3 * r.parts && (r.lost + r.parts - given).abs() < 1e-6 * given, "{given} {}", r.lost + r.parts);
        assert!((r.vias.iter().map(|v| v.1).sum::<f64>() - (i - 2.0)).abs() < 1e-2 * i);
    }

    /// A plane with its clearance holes is the same as a pour drawn to the edge of the board.
    #[test]
    fn plane_is_a_pour() {
        let vias = json!([{"along":[[10,1],[10,9]],"pitch":0.8,"drill":0.3,"pad":0.6,"clear":0.2,"net":"S"}, {"at":[2,5],"drill":0.4,"net":"V"}, {"at":[18,5],"drill":0.4,"net":"V"}]);
        let dc = json!({"board": [0,0,20,10], "terminals": [{"name":"A","at":[2,5],"layer":"top","v":1}, {"name":"B","at":[18,5],"layer":"top","a":2}]});
        let mut v = board(json!([{"layer":"bot","net":"V","pour":true,"clear":0.2,"rect":[0,0,20,10]}]), vias, dc);
        let r = analyze(&v, &|| false).unwrap();
        v["copper"] = json!([]);
        v["stackup"][2] = json!({"copper":"bot","plane":true,"net":"V"});
        let p = analyze(&v, &|| false).unwrap();
        assert!((r.ohms[0].2 / p.ohms[0].2 - 1.0).abs() < 1e-3 && r.ends[0].contact == "via pad 0.8 mm", "{r:?} {p:?}");
        // Without the row of holes there is less in the way.
        v["vias"].as_array_mut().unwrap().remove(0);
        assert!(analyze(&v, &|| false).unwrap().ohms[0].2 < 0.95 * p.ohms[0].2);
    }

    #[test]
    fn necks_and_pins() {
        // 3 A through 0.5 mm between wide ends, then the same current through two pins.
        let copper = json!([{"layer":"top","rect":[0,0,10,10]}, {"layer":"top","path":[[9,5],[31,5]],"width":0.5}, {"layer":"top","rect":[30,0,40,10]}]);
        let v = board(copper, json!([]), json!({"terminals": [{"name":"A","at":[1,5],"layer":"top","v":0}, {"name":"B","at":[[35,2],[35,8]],"layer":"top","a":3}]}));
        let s = &analyze(&v, &|| false).unwrap().spots[0];
        let (amps, wide) = s.neck.unwrap();
        assert!((amps - 3.0).abs() < 1e-3 && (wide - 0.5).abs() < 0.01 && (s.dense - 6.0).abs() < 0.2 && (19.0..22.0).contains(&s.long), "{s:?}");
        // The IPC-2221 formula by hand: 3 A in 0.5 x 0.035 mm outside.
        assert!((s.rise / (3.0 / (0.048 * 27.125f64.powf(0.725))).powf(1.0 / 0.44) - 1.0).abs() < 0.05, "{s:?}");
        let t = run(&v, &|| false).unwrap();
        assert!(t.contains("3 A through 0.5 mm") && t.contains("widen it there") && t.contains("B 3 A: -0."), "{t}");
    }

    #[test]
    fn says_what_is_missing() {
        let copper = json!([{"layer":"top","path":[[0,0],[10,0]],"width":1}, {"layer":"top","path":[[10.03,0],[20,0]],"width":1}]);
        let fails = |dc: Value, want: &str| {
            let e = analyze(&board(copper.clone(), json!([]), dc), &|| false).unwrap_err();
            assert!(e.contains(want), "{want}: {e}");
        };
        let t = |x: f64, k: &str, v: f64| json!({"at":[x,0],"layer":"top",k:v});
        fails(json!({"terminals": [t(0.0, "v", 5.0), t(20.0, "a", 1.0)]}), "copper of T2; it is not joined to T1 (gap of 0.03 mm");
        fails(json!({"terminals": [t(0.0, "a", 5.0), t(10.0, "a", 1.0)]}), "copper of T1, T2. Give");
        fails(json!({"terminals": [t(0.0, "v", 5.0), t(0.5, "a", 1.0)]}), "overlap");
        fails(json!({"terminals": [t(0.0, "v", 5.0), t(25.0, "a", 1.0)]}), "T2 at (25, 0) is not on copper of top; the nearest is 5 mm away");
        fails(json!({"terminals": [t(0.0, "v", 5.0), {"at":[10,0],"layer":"top"}]}), "terminals[1]: give either v");
        fails(json!({"terminals": [t(0.0, "v", 5.0), t(20.0, "v", 1.0)]}), "no two terminals are joined");
        fails(json!({"terminals": [t(0.0, "v", 5.0), t(10.0, "a", 1.0)], "temp": 5}), "unknown field `temp`");
    }

    /// A return is short for a second terminal, and pins of different nets are not one terminal.
    #[test]
    fn returns() {
        let v = design::read("tests/boards/buck_rail/design.json").unwrap();
        let short = analyze(&v, &|| false).unwrap();
        let mut w = v.clone();
        w["dc"]["terminals"] = v["dc"]["terminals"].as_array().unwrap().iter().flat_map(|t| {
            let (mut a, mut b) = (t.clone(), t.clone());
            a.as_object_mut().unwrap().remove("return");
            b["at"] = b.as_object_mut().unwrap().remove("return").unwrap();
            b["name"] = json!(format!("{} return", t["name"].as_str().unwrap()));
            if let Some(x) = t.get("a") { b["a"] = json!(-x.as_f64().unwrap()) } else { b["v"] = json!(0) }
            [a, b]
        }).collect();
        let long = analyze(&w, &|| false).unwrap();
        assert!(short.ends.len() == 8 && short.ends.iter().zip(&long.ends).all(|(a, b)| a.name == b.name && a.v == b.v && a.a == b.a));
        let mut fails = |at: Value, back: Value, want: &str| {
            (w["dc"]["terminals"][1]["at"], w["dc"]["terminals"][1]["return"]) = (at, back);
            let e = analyze(&w, &|| false).unwrap_err();
            assert!(e.contains(want), "{want}: {e}");
        };
        fails(json!([[52,29],[52,23]]), Value::Null, "terminals[1]: the points in at are on different nets, 5V and GND");
        fails(json!([52,29]), json!([52,29]), "both on net 5V");
        // At the very ends of traces too, and before anything is solved.
        let rail = |at: Value, back: Value, more: Value| {
            let mut d = json!({"stackup": [{"copper":"top"},{"er":4.3,"h":0.2},{"copper":"bot"}],
                "copper": [{"layer":"top","net":"5V","path":[[0,0],[20,0]],"width":1}, {"layer":"top","net":"GND","path":[[0,3],[20,3]],"width":1}],
                "dc": {"terminals": [{"name":"IN","layer":"top","at":[0,0],"return":[0,3],"v":5}, {"name":"LOAD","layer":"top","at":at,"return":back,"a":1}]}});
            d["dc"].as_object_mut().unwrap().extend(more.as_object().unwrap().clone());
            (check(&d).err().unwrap_or_default(), analyze(&d, &|| false).err().unwrap_or_default())
        };
        for (at, back, more, want) in [
            (json!([20, 0]), json!([20, 3]), json!({}), ""),
            (json!([20, 0]), json!([10, 0.5]), json!({}), "both on net 5V"),
            (json!([[20, 0], [20, 3]]), Value::Null, json!({}), "different nets, 5V and GND"),
            (json!([20, 1]), json!([20, 3]), json!({}), "LOAD at (20, 1) is not on copper of top"),
            (json!([20, 0]), json!([20, 3]), json!({"temp_c": 400}), "temp_c must be"),
            (json!([0.1, 0]), json!([20, 3]), json!({}), "overlap"),
        ] {
            let (a, b) = rail(at, back, more);
            assert!(a == b && (want.is_empty() && a.is_empty() || !want.is_empty() && a.contains(want)), "{want}: {a} | {b}");
        }
    }

    /// The contacts of parts are a guess, which must short nothing, and terminals go with edges that
    /// `widen` moves in.
    #[test]
    fn guessed_contacts_short_nothing() {
        let ohms = |mut d: Value, bare: bool| {
            if bare { d["parts"] = json!([]) }
            analyze(&d, &|| false).unwrap().ohms[0].2 * 1e3
        };
        let pad = json!({"stackup": [{"copper": "top", "t": 0.035}, {"er": 4.3, "h": 1.0}, {"copper": "bot", "t": 0.035}], "copper": [{"layer": "top", "rect": [0, 0, 5, 1], "net": "A"}, {"layer": "top", "rect": [5.5, 0, 6.5, 1], "net": "B"}], "vias": [], "parts": [{"name": "R1", "layer": "top", "from": [5, 0.5], "to": [5.5, 0.5], "r": 10}], "dc": {"terminals": [{"name": "S", "at": [0.2, 0.5], "layer": "top", "v": 1}, {"name": "L", "at": [4.8, 0.5], "layer": "top", "a": 1}]}});
        let slot = json!({"stackup": [{"copper": "top", "t": 0.035}, {"er": 4.3, "h": 1.0}, {"copper": "bot", "t": 0.035}], "copper": [{"layer": "top", "net": "A", "path": [[0, 0], [0, 20], [1.3, 20], [1.3, 0]], "width": 1}], "vias": [], "parts": [{"name": "R1", "layer": "top", "from": [0.5, 2], "to": [0.8, 2], "r": 100}], "dc": {"terminals": [{"name": "S", "at": [0, 0], "layer": "top", "v": 0}, {"name": "L", "at": [1.3, 0], "layer": "top", "a": 1}]}});
        for (d, want) in [(pad, 1.83), (slot, 19.4)] {
            let (with, without) = (ohms(d.clone(), false), ohms(d, true));
            assert!((with / want - 1.0).abs() < 0.01 && (with / without - 1.0).abs() < 0.01, "{with} {without}");
        }
        let thin = json!({"stackup": [{"copper": "top", "t": 0.035}, {"er": 4.3, "h": 1.0}, {"copper": "bot", "t": 0.035}], "copper": [{"layer": "top", "net": "A", "path": [[0, 0], [100, 0]], "width": 1}], "vias": [], "parts": [], "widen": -0.03, "dc": {"terminals": [{"name": "S", "at": [0, 0], "layer": "top", "v": 1}, {"name": "L", "at": [100, 0], "layer": "top", "a": 1}]}});
        assert!((ohms(thin, false) / 50.3 - 1.0).abs() < 0.01);
    }

    /// What a verdict on the drop may say, and copper that a glance would miss.
    #[test]
    fn no_verdict_beyond_what_was_worked_out() {
        let two = |n: f64, w: f64| json!([{"layer":"top","rect":[0,0,5,5]}, {"layer":"top","rect":[5.0+n,0,10.0+n,5]}, {"layer":"top","path":[[4.9,2.5],[5.1+n,2.5]],"width":w}]);
        let ask = |copper: Value, dc: Value| run(&board(copper, json!([]), dc), &|| false).unwrap();
        let ends = |a: f64, most: f64| json!({"max_drop_mv": most, "terminals": [{"name":"S","at":[2,2],"layer":"top","v":1},{"name":"L","at":[9.4,2],"layer":"top","a":a}]});
        // A neck shorter than half of the pads at its ends.
        let t = ask(two(2.4, 0.15), ends(8.0, 100.0));
        assert!(t.contains("8 A through 0.15 mm") && t.contains("widen it there") && t.contains("at most 100 mV: PASS"), "{t}");
        // Between them the exact drop is 15.09 mV.
        let sheet = json!([{"layer":"top","rect":[-250,-250,250,250]}]);
        let far = |most: f64| { let mut d = super::tests::two(json!([-5,0]), json!([5,0]), json!(1)); d["terminals"][1]["a"] = json!(100); d["max_drop_mv"] = json!(most); ask(sheet.clone(), d) };
        let drop: f64 = 1e5 * 10f64.acosh() / PI * SQUARE;
        assert!(far(drop * 0.9999).contains("mV: too close to call: B at") && far(1.05 * drop).contains("PASS") && far(0.95 * drop).contains("FAIL, over at B"), "{}", far(drop));
        // No load, and one that feeds in.
        let mut none = ends(1.0, 1.0);
        none["terminals"][1] = json!({"name":"L","at":[9.4,2],"layer":"top","v":0.99});
        assert!(ask(two(2.4, 1.0), none).contains("at most 1 mV: nothing to check"));
        let t = ask(two(2.4, 0.15), ends(-8.0, 1.0));
        assert!(t.contains(" V, rise ") && t.contains("(a rise)"), "{t}");
        assert!(analyze(&board(two(2.4, 1.0), json!([]), ends(1.0, -5.0)), &|| false).unwrap_err().contains("must be positive"));
    }

    /// A slot in a plane counts like one in a pour.
    #[test]
    fn cuts_in_planes_count() {
        let mut ohm = [0.0; 2];
        for (k, plane) in [true, false].into_iter().enumerate() {
            let mut copper = vec![json!({"layer":"bot","net":"P","rect":[-1,-1,41,11]}), json!({"layer":"bot","cut":true,"rect":[19,-1,21,10.5]})];
            if plane { copper.remove(0); }
            let mut v = board(json!(copper), json!([]), json!({"board": [-1,-1,41,11], "terminals": [{"at":[2,5],"layer":"bot","v":0,"size":1},{"at":[38,5],"layer":"bot","a":1,"size":1}]}));
            v["stackup"][2] = json!({"copper":"bot","plane":plane,"net":"P"});
            ohm[k] = analyze(&v, &|| false).unwrap().ohms[0].2;
        }
        assert!((ohm[0] / ohm[1] - 1.0).abs() < 0.01 && ohm[0] > 4.0 * SQUARE, "{ohm:?}");
    }

    /// The board an agent would send: short text, all of it right side up.
    #[test]
    fn buck_rail_board() {
        let t = run(&design::read("tests/boards/buck_rail/design.json").unwrap(), &|| false).unwrap();
        println!("{t}");
        for want in ["BUCK held at 5 V: gives 9 A", "MOTOR 5 A: ", "sees 4.9700 V, drop 21.7 mV + 8.34 mV in return = 30 mV", "at most 40 mV: PASS", "end at [0, 0, 60, 40]"] {
            assert!(t.contains(want), "{want}: {t}");
        }
        assert!(t.len() < 1500, "{}", t.len());
    }

    /// Many pieces, each within its own limit, once took gigabytes together.
    #[test]
    fn size_has_a_limit() {
        let copper: Vec<Value> = (0..400).map(|k| json!({"layer":"top","path":[[0,k],[9000,k]],"width":0.05})).collect();
        let ends: Vec<Value> = (0..50).map(|k| json!({"name":format!("T{k}"),"at":(0..8).map(|i| json!([9000 * (k % 2), k / 2 * 8 + i])).collect::<Vec<_>>(),"layer":"top",(if k % 2 == 0 { "v" } else { "a" }):1})).collect();
        let v = board(json!(copper), json!([]), json!({"terminals": ends}));
        match analyze(&v, &|| false) {
            Err(e) => assert!(e.starts_with("too large"), "{e}"),
            Ok(r) => assert!(r.nodes as f64 * PER_NODE < compute::memory()),
        }
        assert_eq!(analyze(&v, &|| true).err().unwrap(), "cancelled");
        let e = analyze(&board(json!([{"layer":"top","rect":[0,0,9,9]}]), json!([]), two(json!([1,1]), json!(vec![[1, 2]; 2000]), json!(0.1))), &|| false).err().unwrap();
        assert!(e.contains("1000 pins"), "{e}");
    }
}
