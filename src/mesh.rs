//! Copper to cells. Sheets become rectangles and triangles, via barrels and vertical ports become
//! upright rectangles. Current flows between cells across shared edges, whatever their orientation.
//!
//! Traces get a narrow strip along each edge, where current crowds, and long cells down their
//! length. Facing edges are divided alike so those cells are exact rectangles.
use crate::compute;
use crate::design::{Act, Design, Element, Op, P2, Part, Return, copper, inside};
use crate::materials::Dielectric;
use crate::stack::Layer;
use spade::{ConstrainedDelaunayTriangulation, Point2, Triangulation, handles::FixedVertexHandle};
use rayon::prelude::*;
use std::collections::{HashMap, hash_map::Entry};

/// On a large board, what is this many wavelengths from any signal is kept simple.
const FAR: f64 = 0.1;

type Cdt = ConstrainedDelaunayTriangulation<Point2<f64>>;
pub type P3 = [f64; 3];

/// Geometry is snapped to 0.1 um.
const SNAP: f64 = 1e-4;
/// Triangles lower than this are rounding, not copper.
const FLAT: f64 = 1e-3;
/// Points of a line may have merged with one of the outline up to `FLAT` away.
const NEAR: f64 = FLAT + 5.0 * SNAP;
/// Cells per wavelength in the first mesh of signoff. Later ones have more.
pub const SIGNOFF: f64 = 28.0;

/// The space between two infinite planes, or between a plane and open air.
#[derive(Clone, Debug)]
pub struct Region {
    /// Bottom to top.
    pub media: Vec<(f64, Dielectric)>,
    /// Stackup index of the bounding planes.
    pub bottom: Option<usize>,
    pub top: Option<usize>,
    /// Copper sheets: stackup index and height.
    pub sheets: Vec<(usize, f64)>,
}

impl Region {
    pub fn height(&self) -> f64 {
        self.media.iter().map(|m| m.0).sum()
    }
    /// Height of a layer, counting the bounding planes.
    pub fn z_of(&self, layer: usize) -> Option<f64> {
        if self.bottom == Some(layer) {
            Some(0.0)
        } else if self.top == Some(layer) {
            Some(self.height())
        } else {
            self.sheets.iter().find(|s| s.0 == layer).map(|s| s.1)
        }
    }
}

/// Cut the board at its infinite planes. Copper is treated as thin.
pub fn regions(d: &Design) -> Vec<Region> {
    let blank = |bottom| Region { media: vec![], bottom, top: None, sheets: vec![] };
    let (mut out, mut cur) = (vec![], blank(None));
    for (i, l) in d.stack.0.iter().enumerate().rev() {
        match l {
            Layer::Diel { mat, h, .. } => cur.media.push((*h, *mat)),
            Layer::Copper { plane: true, .. } => {
                cur.top = Some(i);
                out.push(std::mem::replace(&mut cur, blank(Some(i))));
            }
            Layer::Copper { .. } => {
                let z = cur.height();
                cur.sheets.push((i, z));
            }
        }
    }
    out.push(cur);
    // Without copper sheets a region still matters if vias cross it between two planes.
    out.retain(|r| !r.sheets.is_empty() || r.bottom.is_some() && r.top.is_some());
    out
}

#[derive(Clone, Copy, Debug)]
pub struct Settings {
    /// Longest cell, mm.
    pub hmax: f64,
    /// Shortest wavelength on the board, mm.
    pub wave: f64,
    /// Edge strip width as a fraction of the trace width; 0 for none.
    pub strip: f64,
    /// Sides of a via barrel.
    pub barrel: usize,
    /// For large boards: spend less on whatever is not wired to a port.
    pub thrift: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Shape {
    Tri,
    Rect,
    /// Upright rectangle: v[0], v[1] along the bottom, v[2], v[3] above v[1], v[0].
    Wall,
}

/// In place of a copper layer for walls: via barrels, and port walls, which are not real metal.
pub const VIA: usize = usize::MAX;
pub const PORT: usize = usize::MAX - 1;

#[derive(Clone, Debug)]
pub struct Cell {
    pub shape: Shape,
    pub v: [P3; 4],
    pub area: f64,
    pub center: P3,
    /// Stackup index of the copper layer, for sheets.
    pub layer: usize,
    /// For cells at an edge: how much further out, in mm, its copper acts for currents than for
    /// charges, over the permittivity around it.
    pub rise: f64,
}

/// Unit current leaving `cell` through one of its edges.
#[derive(Clone, Copy, Debug)]
pub struct Half {
    pub cell: usize,
    /// Triangles: the opposite corner. Rectangles: a point on the opposite edge.
    pub from: P3,
    /// Rectangles: flow direction. Zero for triangles, where flow is radial.
    pub axis: P3,
}

/// Unit current from `a` into `b`; without `b` it runs into an infinite plane.
#[derive(Clone, Copy, Debug)]
pub struct Basis {
    pub a: Half,
    pub b: Option<Half>,
}

#[derive(Clone, Debug, Default)]
pub struct Mesh {
    pub cells: Vec<Cell>,
    pub bases: Vec<Basis>,
    /// Bases carrying each port's current (into the board), in design order; empty if elsewhere.
    pub ports: Vec<Vec<usize>>,
    /// Bases crossing each part.
    pub parts: Vec<Vec<usize>>,
    /// Pieces of copper left out as irrelevant.
    pub dropped: usize,
    /// Signal vias passing through a hole in a bounding plane: via, plane, and the bases carrying
    /// current from the via into the plane's gap.
    pub links: Vec<(usize, usize, Vec<usize>)>,
    /// Vias wired to ports or parts, here or (as given) in a neighbouring region.
    pub signal: Vec<usize>,
    /// Width of the copper edge at each upright port; 0 for others.
    pub widths: Vec<f64>,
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
fn along(a: P2, d: P2, t: f64) -> P2 {
    [a[0] + d[0] * t, a[1] + d[1] * t]
}
fn snap(p: P2) -> P2 {
    [(p[0] / SNAP).round() * SNAP, (p[1] / SNAP).round() * SNAP]
}
fn key(p: P2) -> (i64, i64) {
    ((p[0] / SNAP).round() as i64, (p[1] / SNAP).round() as i64)
}
fn pt(p: P2) -> Point2<f64> {
    Point2::new(p[0], p[1])
}

/// One straight side of the copper outline; copper on its left.
struct Side {
    a: P2,
    b: P2,
    dir: P2,
    len: f64,
    /// Copper width measured inwards from this side, and gap to other copper outwards.
    width: f64,
    gap: f64,
    /// The same width, looking past via holes: current passes around those.
    span: f64,
    narrow: bool,
    /// And whether its other side runs alongside, as in a straight trace. Then cells across will do.
    even: bool,
    /// Edge strip width; 0 for none.
    strip: f64,
    /// Wall junctions must keep exactly their own nodes.
    fixed: bool,
    /// Carries or borders port current, so it gets fine cells.
    hot: bool,
    /// Hot only because a hot side is near.
    faces: bool,
    /// Edge of a trace that carries port current itself; copper facing it returns that current.
    live: bool,
    /// Whether its piece of copper is worth simulating.
    kept: bool,
    island: usize,
    /// Which closed loop it is part of.
    ring: usize,
    /// Length as drawn, before edges are moved.
    drawn: f64,
    /// See `Cell::rise`.
    rise: f64,
    /// On a hole too small to matter for the width of the copper around it, a via's clearance say.
    pin: bool,
    nodes: Vec<f64>,
    prev: usize,
    next: usize,
}

impl Mesh {
    /// Number of separate pieces of copper, as current sees them.
    #[cfg(test)]
    pub fn pieces(&self) -> usize {
        let mut up: Vec<usize> = (0..self.cells.len()).collect();
        for b in &self.bases {
            if let Some(o) = &b.b {
                let (x, y) = (root(&mut up, b.a.cell), root(&mut up, o.cell));
                up[x] = y;
            }
        }
        (0..up.len()).filter(|i| up[*i] == *i).count()
    }
}

impl Side {
    fn normal(&self) -> P2 {
        [-self.dir[1], self.dir[0]]
    }
    fn at(&self, s: f64) -> P2 {
        along(self.a, self.dir, s)
    }
}


type Grid = (i64, i64);

/// Cut segments wherever they meet, on the snapping grid, until none cross.
fn arrange(segs: Vec<(Grid, Grid)>) -> Vec<(Grid, Grid)> {
    // Each with whether it is new. Two that were there before and stayed whole need no second look.
    let mut segs: Vec<((Grid, Grid), bool)> = segs.into_iter().map(|s| (s, true)).collect();
    for _ in 0..12 {
        segs.iter_mut().for_each(|(s, _)| *s = (s.0.min(s.1), s.0.max(s.1)));
        segs.retain(|(s, _)| s.0 != s.1);
        segs.sort_unstable();
        segs.dedup_by_key(|s| s.0);
        let rows = Rows::new(segs.iter().map(|((a, b), _)| (a.1.min(b.1) as f64, a.1.max(b.1) as f64)));
        let mut close: Vec<usize> = vec![];
        let f = |g: Grid| [g.0 as f64, g.1 as f64];
        let mut cuts: Vec<Vec<Grid>> = vec![vec![]; segs.len()];
        for i in 0..segs.len() {
            let ((a, b), new) = segs[i];
            let (lo, hi) = (a.1.min(b.1), a.1.max(b.1));
            close.clear();
            for row in rows.between(lo as f64 - 1.0, hi as f64 + 1.0) {
                let after = row.partition_point(|j| *j <= i);
                close.extend(row[after..].iter().take_while(|j| segs[**j].0.0.0 <= b.0 + 1).filter(|j| new || segs[**j].1));
            }
            close.sort_unstable();
            close.dedup();
            for &j in &close {
                let (c, d) = segs[j].0;
                if c.1.min(d.1) > hi + 1 || c.1.max(d.1) < lo - 1 {
                    continue;
                }
                // Ends lying on the other segment.
                let on = |p: Grid, (a, b): (Grid, Grid)| {
                    let (e, q) = (sub(f(b), f(a)), sub(f(p), f(a)));
                    let l2 = dot(e, e);
                    p != a && p != b && dot(q, e) > 0.0 && dot(q, e) < l2 && cross(e, q).powi(2) <= 0.75 * l2
                };
                let mut touch = false;
                for p in [c, d] {
                    if on(p, (a, b)) {
                        cuts[i].push(p);
                        touch = true;
                    }
                }
                for p in [a, b] {
                    if on(p, (c, d)) {
                        cuts[j].push(p);
                        touch = true;
                    }
                }
                if touch || a == c || a == d || b == c || b == d {
                    continue;
                }
                let (e, g, w) = (sub(f(b), f(a)), sub(f(d), f(c)), sub(f(c), f(a)));
                let den = cross(e, g);
                if den != 0.0 {
                    let (t, u) = (cross(w, g) / den, cross(w, e) / den);
                    if t > 0.0 && t < 1.0 && u > 0.0 && u < 1.0 {
                        let p = along(f(a), e, t);
                        let p = (p[0].round() as i64, p[1].round() as i64);
                        cuts[i].push(p);
                        cuts[j].push(p);
                    }
                }
            }
        }
        if cuts.iter().all(Vec::is_empty) {
            break;
        }
        let mut out = vec![];
        for ((s, _), mut c) in segs.into_iter().zip(cuts) {
            let new = !c.is_empty();
            let e = sub(f(s.1), f(s.0));
            c.sort_by(|p, q| dot(sub(f(*p), f(s.0)), e).total_cmp(&dot(sub(f(*q), f(s.0)), e)));
            let mut last = s.0;
            for p in c.into_iter().chain([s.1]) {
                out.push(((last, p), new));
                last = p;
            }
        }
        segs = out;
    }
    segs.into_iter().map(|s| s.0).collect()
}

/// Things by the heights they span, to find those near a height without a look at all of them.
struct Rows {
    from: f64,
    high: f64,
    rows: Vec<Vec<usize>>,
}

impl Rows {
    fn new(spans: impl Iterator<Item = (f64, f64)> + Clone) -> Self {
        let (n, lo, hi) = spans.clone().filter(|s| s.0 <= s.1).fold((0, f64::MAX, f64::MIN), |(n, lo, hi), s| (n + 1, lo.min(s.0), hi.max(s.1)));
        let count = (n as f64).sqrt().ceil().clamp(1.0, 1000.0);
        let mut out = Rows { from: lo, high: ((hi - lo) / count).max(1e-9), rows: vec![vec![]; count as usize] };
        for (i, s) in spans.enumerate().filter(|(_, s)| s.0 <= s.1) {
            let (a, b) = (out.row(s.0), out.row(s.1));
            out.rows[a..=b].iter_mut().for_each(|r| r.push(i));
        }
        out
    }

    fn row(&self, y: f64) -> usize {
        // Below zero ends at zero.
        (((y - self.from) / self.high) as usize).min(self.rows.len() - 1)
    }

    /// The rows from one height to another, each in ascending order.
    fn between(&self, lo: f64, hi: f64) -> &[Vec<usize>] {
        &self.rows[self.row(lo)..=self.row(hi)]
    }
}

/// Union of ordered add and cut polygons as clean closed loops, copper on the left.
pub fn outline(ops: &[Op], keep: &[P2]) -> Result<Vec<Vec<P2>>, String> {
    outline_to(ops, keep, 0.004)
}

/// The same, merging only corners closer than `near`.
pub fn outline_to(ops: &[Op], keep: &[P2], near: f64) -> Result<Vec<Vec<P2>>, String> {
    let bad = |e| format!("cannot mesh this copper: {e:?}");
    let mut cdt = Cdt::new();
    let mut at: HashMap<Grid, FixedVertexHandle> = HashMap::new();
    let mut whole = true;
    for (a, b) in arrange(ops.iter().flat_map(|(p, _)| (0..p.len()).map(|i| (key(p[i]), key(p[(i + 1) % p.len()])))).collect()) {
        let mut h = [a, b].map(|k| at.get(&k).copied());
        for (h, k) in h.iter_mut().zip([a, b]) {
            if h.is_none() {
                *h = Some(cdt.insert(pt([k.0 as f64 * SNAP, k.1 as f64 * SNAP])).map_err(bad)?);
                at.insert(k, h.unwrap());
            }
        }
        let (a, b) = (h[0].unwrap(), h[1].unwrap());
        if cdt.can_add_constraint(a, b) {
            cdt.add_constraint(a, b);
        } else {
            whole = false;
        }
    }
    let boxes: Vec<[f64; 4]> = ops
        .iter()
        .map(|(p, _)| p.iter().fold([f64::MAX, f64::MAX, f64::MIN, f64::MIN], |b, q| [b[0].min(q[0]), b[1].min(q[1]), b[2].max(q[0]), b[3].max(q[1])]))
        .collect();
    let rows = Rows::new(boxes.iter().map(|b| (b[1], b[3])));
    let copper = |c: P2| {
        let over = |b: &[f64; 4]| c[0] >= b[0] && c[0] <= b[2] && c[1] >= b[1] && c[1] <= b[3];
        copper(rows.between(c[1], c[1])[0].iter().filter(|i| over(&boxes[**i]) && inside(&ops[**i].0, c)).map(|i| &ops[*i].1))
    };
    let state = solid(&cdt, |a, b| whole && !cdt.exists_constraint(a, b), copper);
    let is = |f: Option<usize>| f.is_some_and(|i| state[i]);
    let mut next: HashMap<usize, Vec<usize>> = HashMap::new();
    for e in cdt.directed_edges() {
        let (l, r) = (e.face().as_inner().map(|f| f.fix().index()), e.rev().face().as_inner().map(|f| f.fix().index()));
        if is(l) && !is(r) {
            next.entry(e.from().fix().index()).or_default().push(e.to().fix().index());
        }
    }
    let pos: Vec<P2> = cdt.vertices().map(|v| [v.position().x, v.position().y]).collect();
    let mut loops = vec![];
    let mut starts: Vec<usize> = next.keys().copied().collect();
    starts.sort_unstable();
    for s in starts {
        while let Some(first) = next.get_mut(&s).and_then(Vec::pop) {
            let mut l = vec![s, first];
            while *l.last().unwrap() != s {
                let (p, c) = (l[l.len() - 2], *l.last().unwrap());
                let opts = next.get_mut(&c).ok_or("cannot mesh this copper: broken outline")?;
                // Where copper corners touch, turn right to keep the loops simple.
                let d = sub(pos[c], pos[p]);
                let turn = |q: usize| { let e = sub(pos[q], pos[c]); cross(d, e).atan2(dot(d, e)) };
                let k = (0..opts.len()).max_by(|a, b| turn(opts[*a]).total_cmp(&turn(opts[*b]))).ok_or("cannot mesh this copper: broken outline")?;
                l.push(opts.swap_remove(k));
            }
            l.pop();
            let mut l: Vec<P2> = l.into_iter().map(|i| pos[i]).collect();
            simplify(&mut l, keep, near);
            if l.len() >= 3 {
                loops.push(l);
            }
        }
    }
    Ok(loops)
}

/// Which faces are copper. Triangles with no outline between them (`open`) are alike, so ask only the
/// highest of them. Flat ones lie within rounding of an edge, where the answer is a matter of luck:
/// one across the mouth of a gap could close it. What lies around everything is face 0 and no copper.
fn solid(cdt: &Cdt, open: impl Fn(FixedVertexHandle, FixedVertexHandle) -> bool, copper: impl Fn(P2) -> bool) -> Vec<bool> {
    let mut up: Vec<usize> = (0..=cdt.num_inner_faces()).collect();
    for e in cdt.undirected_edges().map(|e| e.as_directed()).filter(|e| open(e.from().fix(), e.to().fix())) {
        let (a, b) = (root(&mut up, e.face().fix().index()), root(&mut up, e.rev().face().fix().index()));
        up[a.max(b)] = a.min(b);
    }
    let mut best: HashMap<usize, (f64, P2)> = HashMap::new();
    for f in cdt.inner_faces() {
        let (c, p) = (f.center(), f.positions().map(|p| [p.x, p.y]));
        let high = cross(sub(p[1], p[0]), sub(p[2], p[0])) / dist(p[0], p[1]).max(dist(p[1], p[2])).max(dist(p[2], p[0]));
        let e = best.entry(root(&mut up, f.fix().index())).or_insert((high, [c.x, c.y]));
        if high > e.0 {
            *e = (high, [c.x, c.y]);
        }
    }
    let best: HashMap<usize, bool> = best.into_iter().map(|(k, (_, c))| (k, k != 0 && copper(c))).collect();
    (0..up.len()).map(|f| f > 0 && best[&root(&mut up, f)]).collect()
}

/// Drop points that are straight-through or closer together than a mesh could use.
fn simplify(l: &mut Vec<P2>, keep: &[P2], near: f64) {
    let held: std::collections::HashSet<_> = keep.iter().map(|p| key(*p)).collect();
    let mut from = 0;
    loop {
        let n = l.len();
        let drop = (from..n).find(|&i| {
            if n <= 3 || held.contains(&key(l[i])) {
                return false;
            }
            let (p, c, q) = (l[(i + n - 1) % n], l[i], l[(i + 1) % n]);
            let d = sub(q, p);
            let len = d[0].hypot(d[1]);
            let off = if len > 0.0 { cross(d, sub(c, p)).abs() / len } else { 0.0 };
            off < 2.0 * SNAP || (dist(p, c) < near && off < near)
        });
        match drop {
            Some(i) => {
                l.remove(i);
                // Only its neighbours have changed, and those before them were found to stay.
                from = if i + 1 == n { 0 } else { i.saturating_sub(1) };
            }
            None => break,
        }
    }
}

/// Move what is nearer than `least` apart until it is not. A neck of copper or a gap thinner than what
/// counts as one point would else close: copper would part or join. Nothing is merged, so whatever was
/// apart stays so and whatever was one stays one. Points of `keep` hold still and the others give way.
fn spread(loops: &mut [Vec<P2>], keep: &[P2], least: f64) {
    let held: std::collections::HashSet<_> = keep.iter().map(|p| key(*p)).collect();
    let mut base = vec![];
    let mut at: Vec<P2> = vec![];
    for l in loops.iter() {
        base.push(at.len());
        at.extend(l);
    }
    let free: Vec<f64> = at.iter().map(|p| if held.contains(&key(*p)) { 0.0 } else { 1.0 }).collect();
    let beside = |k: usize| {
        let i = base.partition_point(|b| *b <= k) - 1;
        let (b, n) = (base[i], loops[i].len());
        (b + (k - b + n - 1) % n, b + (k - b + 1) % n)
    };
    // Copper that meets in no more than a point is not joined there. Draw each corner back into its
    // own copper, which is on the left.
    let mut same: HashMap<Grid, usize> = HashMap::new();
    at.iter().for_each(|p| *same.entry(key(*p)).or_default() += 1);
    let back: Vec<P2> = (0..at.len()).map(|k| {
        if same[&key(at[k])] < 2 || free[k] == 0.0 {
            return at[k];
        }
        let (i, j) = beside(k);
        let unit = |d: P2| { let l = d[0].hypot(d[1]).max(1e-12); [d[0] / l, d[1] / l] };
        let (u, w) = (unit(sub(at[k], at[i])), unit(sub(at[j], at[k])));
        let up = [-u[1] - w[1], u[0] + w[0]];
        along(at[k], if up[0].hypot(up[1]) > 0.1 { unit(up) } else { w }, 0.75 * least)
    }).collect();
    at = back;
    let mut order: Vec<usize> = (0..at.len()).collect();
    order.sort_by(|a, b| at[*a][0].total_cmp(&at[*b][0]).then(a.cmp(b)));
    // Corners near a side, and on which of its two faces they lie.
    let mut close: Vec<(usize, usize, usize, f64)> = vec![];
    let room = 3.0 * least;
    for (l, base) in loops.iter().zip(&base) {
        for i in 0..l.len() {
            let (a, b) = (base + i, base + (i + 1) % l.len());
            let (p, q) = (at[a], at[b]);
            let from = order.partition_point(|k| at[*k][0] < p[0].min(q[0]) - room);
            for &k in order[from..].iter().take_while(|k| at[**k][0] <= p[0].max(q[0]) + room) {
                let v = at[k];
                if k == a || k == b || v[1] < p[1].min(q[1]) - room || v[1] > p[1].max(q[1]) + room {
                    continue;
                }
                if off(v, p, q) < room {
                    // One right on the side is on the face its own neighbours are on.
                    let mine = beside(k);
                    let on = |v: P2| cross(sub(q, p), sub(v, p)) / dist(p, q);
                    let face = if on(v).abs() > 0.01 * SNAP { on(v) } else { on(at[mine.0]) + on(at[mine.1]) };
                    close.push((k, a, b, face.signum()));
                }
            }
        }
    }
    for _ in 0..50 {
        let mut done = true;
        for &(k, a, b, face) in &close {
            let (e, w) = (sub(at[b], at[a]), sub(at[k], at[a]));
            let l2 = dot(e, e).max(1e-12);
            let t = dot(w, e) / l2;
            // Beside the side, straight away from it; past its end, away from that corner.
            let (n, gap) = if t > 0.0 && t < 1.0 {
                let l = l2.sqrt();
                ([-e[1] * face / l, e[0] * face / l], face * cross(e, w) / l)
            } else {
                let c = if t <= 0.0 { at[a] } else { at[b] };
                let d = dist(at[k], c).max(1e-9);
                ([(at[k][0] - c[0]) / d, (at[k][1] - c[1]) / d], d)
            };
            let t = t.clamp(0.0, 1.0);
            let give = free[k] + (1.0 - t).powi(2) * free[a] + t * t * free[b];
            if gap >= least - SNAP || give < 1e-3 {
                continue;
            }
            done = false;
            let far = (least - gap) / give;
            at[k] = along(at[k], n, far * free[k]);
            at[a] = along(at[a], n, -far * (1.0 - t) * free[a]);
            at[b] = along(at[b], n, -far * t * free[b]);
        }
        if done {
            break;
        }
    }
    for (l, base) in loops.iter_mut().zip(&base) {
        for (i, p) in l.iter_mut().enumerate() {
            if free[base + i] > 0.0 {
                *p = snap(at[base + i]);
            }
        }
    }
}

/// Distance from a point to a segment.
fn off(p: P2, a: P2, b: P2) -> f64 {
    let e = sub(b, a);
    dist(p, along(a, e, (dot(sub(p, a), e) / dot(e, e).max(1e-30)).clamp(0.0, 1.0)))
}

/// Whether two segments touch or cross.
fn meet(a: P2, b: P2, p: P2, r: P2) -> bool {
    let side = |a: P2, b: P2, p: P2| cross(sub(b, a), sub(p, a));
    side(a, b, p) * side(a, b, r) <= 0.0 && side(p, r, a) * side(p, r, b) <= 0.0
}

/// Take away needles and burrs up to `most` high, and cuts as fine, which end in a point or a blunt tip.
/// They do nothing to a signal, but `push` would hold back the long sides next to them.
fn burrs(loops: &mut [Vec<P2>], keep: &[P2], most: f64) {
    let turn = |a: P2, b: P2, c: P2| { let (u, v) = (sub(b, a), sub(c, b)); cross(u, v).atan2(dot(u, v)) };
    for k in 0..loops.len() {
        let mut i = 0;
        while i < loops[k].len() && loops[k].len() >= 5 {
            let (l, n) = (&loops[k], loops[k].len());
            let [a, b, c, d] = [0, 1, 2, 3].map(|j| l[(i + j) % n]);
            let (u, v) = (turn(a, b, c), turn(b, c, d));
            let tip = if u.abs() > 2.4 && dist(a, b).min(dist(b, c)) < most {
                1
            } else if u * v > 0.0 && (u + v).abs() > 2.4 && dist(a, b).max(dist(b, c)).max(dist(c, d)) < most {
                2
            } else {
                0
            };
            // Nothing to hold on to there, and nothing else inside.
            let shape = if tip == 1 { vec![a, b, c] } else { vec![a, b, c, d] };
            let held = || keep.iter().any(|p| (1..shape.len()).any(|j| off(*p, shape[j - 1], shape[j]) < 0.02));
            let full = || loops.iter().flatten().any(|p| !shape.contains(p) && inside(&shape, *p));
            if tip == 0 || n < tip + 4 || held() || full() {
                i += 1;
                continue;
            }
            let mut gone = [(i + 1) % n, (i + tip) % n];
            gone.sort_unstable();
            loops[k].remove(gone[1]);
            if tip == 2 {
                loops[k].remove(gone[0]);
            }
            i = i.saturating_sub(3);
        }
    }
}

/// Outlines with fewer corners, for meshing: jogs and round pads are drawn far finer than their
/// effect on a signal deserves. Each step shrinks one short side to a point that keeps the area.
/// `far` is the distance to the nearest trace that matters; more goes where that is large. Near one,
/// only sides up to `jog` cells long go.
fn ease(loops: &mut [Vec<P2>], keep: &[P2], hmax: f64, jog: f64, far: impl Fn(P2) -> f64 + Sync) -> Result<(), String> {
    let turn = |a: P2, b: P2, c: P2| { let (u, v) = (sub(b, a), sub(c, b)); cross(u, v).atan2(dot(u, v)) };
    let step = |loops: &[Vec<P2>], boxes: &[[P2; 2]], k: usize, i: usize| -> Option<(f64, P2)> {
        let (l, n) = (&loops[k], loops[k].len());
        let q = [0, 1, 2, 3].map(|j| l[(i + j) % n]);
        let [a, b, c, d] = q;
        let (short, away) = (dist(b, c), far(b).min(far(c)));
        let near = away < 0.3 * hmax;
        if n < if near { 7 } else { 5 } {
            return None;
        }
        if short > if near { jog } else { 0.3 } * hmax {
            return None;
        }
        // A corner cut on purpose turns by 45 degrees twice. One smaller than the copper is thick is none.
        let (u, v) = (turn(a, b, c), turn(b, c, d));
        if short > (0.03 * hmax).min(0.03) && u * v > 0.0 && u.abs().max(v.abs()) > if near { 0.6 } else { 1.3 } {
            return None;
        }
        let limit = (0.06 + 0.1 * away).min(0.1 * hmax);
        if keep.iter().any(|p| off(*p, a, b).min(off(*p, b, c)).min(off(*p, c, d)) < 0.02) {
            return None;
        }
        let e = sub(d, a);
        let area = cross(sub(b, a), sub(c, a)) + cross(sub(c, a), e);
        let slide = |p: P2, v: P2| {
            let g = cross(v, e);
            (g.abs() > 0.05 * dist(a, d) * v[0].hypot(v[1])).then(|| snap(along(p, v, (area - cross(sub(p, a), e)) / g)))
        };
        let long = 2.5 * short;
        // Long sides stay where they are; they get shorter or longer instead.
        let mid = if dist(a, b).max(dist(c, d)) < long { slide(along(b, sub(c, b), 0.5), [-e[1], e[0]]) } else { None };
        let on = |p: P2, from: P2, other: f64| if other < long || dist(p, from) >= other - SNAP { slide(p, sub(p, from)).filter(|m| dot(sub(*m, from), sub(p, from)) > 0.0) } else { None };
        let best = [mid, on(b, a, dist(c, d)), on(c, d, dist(a, b))].into_iter().flatten().map(|m| {
            let was = off(m, a, b).min(off(m, b, c)).min(off(m, c, d));
            (was.max(off(b, a, m).min(off(b, m, d))).max(off(c, a, m).min(off(c, m, d))), m)
        }).min_by(|x, y| x.0.total_cmp(&y.0)).filter(|x| x.0 < limit)?;
        // Not into or past copper on the other side of a gap or trace, nor past any corner.
        let m = best.1;
        let dir = sub(c, b);
        let within = |t: &[P2; 3], p: P2| { let s = [0, 1, 2].map(|i| cross(sub(t[(i + 1) % 3], t[i]), sub(p, t[i]))); s.iter().all(|x| *x >= 0.0) || s.iter().all(|x| *x <= 0.0) };
        let corners = [[a, b, m], [b, c, m], [c, d, m]];
        // Far away only a triangle without area can hold a point: any on its line.
        let flat: Vec<&[P2; 3]> = corners.iter().filter(|t| cross(sub(t[1], t[0]), sub(t[2], t[0])).abs() < 1e-7).collect();
        let (own, room) = (around(&[a, b, c, d, m]), 4.0 * best.0 + 1e-6);
        for (o, x) in loops.iter().enumerate() {
            if o != k && (0..2).any(|i| boxes[o][0][i] > own[1][i] + room || boxes[o][1][i] < own[0][i] - room) {
                if x.iter().any(|p| flat.iter().any(|t| within(t, *p))) {
                    return None;
                }
                continue;
            }
            for j in 0..x.len() {
                let (p, r) = (x[j], x[(j + 1) % x.len()]);
                let mine = o == k && (0..4).any(|t| (i + t) % n == j);
                if !mine && corners.iter().any(|t| within(t, p)) {
                    return None;
                }
                // Sides that meet the corner's neighbours touch the new ones there, but no others may.
                if !mine && !(o == k && ((i + 4) % n == j || (j + 1) % n == i)) && (meet(a, m, p, r) || meet(m, d, p, r)) {
                    return None;
                }
                let s = sub(r, p);
                let closer = o != k && off(m, p, r) < off(b, p, r).min(off(c, p, r));
                if (closer || dot(s, dir) < -0.5 * dist(p, r) * short) && [b, c].iter().any(|y| 0.25 * off(*y, p, r) < best.0) {
                    return None;
                }
            }
        }
        Some(best)
    };
    burrs(loops, keep, (0.05 * hmax).min(0.05));
    let mut boxes: Vec<[P2; 2]> = loops.iter().map(|l| around(l)).collect();
    for k in 0..loops.len() {
        let mut cost: Vec<Option<(f64, P2)>> = vec![];
        for from in (0..loops[k].len()).step_by(512) {
            compute::in_time()?;
            let all = &*loops;
            cost.par_extend((from..(from + 512).min(all[k].len())).into_par_iter().map(|i| step(all, &boxes, k, i)));
        }
        while let Some(i) = (0..cost.len()).filter(|i| cost[*i].is_some()).min_by(|x, y| cost[*x].unwrap().0.total_cmp(&cost[*y].unwrap().0)) {
            compute::in_time()?;
            let n = loops[k].len();
            let (b, c) = ((i + 1) % n, (i + 2) % n);
            loops[k][b] = cost[i].unwrap().1;
            loops[k].remove(c);
            cost.remove(c);
            let n = n - 1;
            let b = if c < b { b - 1 } else { b };
            for t in 0..5 {
                let j = (b + n + 1 - t) % n;
                cost[j] = step(loops, &boxes, k, j);
            }
        }
        boxes[k] = around(&loops[k]);
    }
    Ok(())
}

/// Sides that follow each other lie close together: so many share a box, which a ray misses or hits.
const BOX: usize = 24;

fn boxes(sides: &[Side]) -> Vec<[P2; 2]> {
    sides.chunks(BOX).map(|c| around(&c.iter().flat_map(|s| [s.a, s.b]).collect::<Vec<_>>())).collect()
}

/// The box around these points: its lowest and highest corner.
fn around(p: &[P2]) -> [P2; 2] {
    p.iter().fold([[f64::MAX; 2], [f64::MIN; 2]], |b, p| [[b[0][0].min(p[0]), b[0][1].min(p[1])], [b[1][0].max(p[0]), b[1][1].max(p[1])]])
}

/// Where a ray enters a box, if it does. A little generous, for rounding.
fn enters(b: &[P2; 2], p: P2, d: P2) -> Option<f64> {
    let (mut t0, mut t1) = (0f64, f64::INFINITY);
    for k in 0..2 {
        let (lo, hi) = (b[0][k] - 1e-6 - p[k], b[1][k] + 1e-6 - p[k]);
        if d[k].abs() < 1e-12 {
            if lo > 0.0 || hi < 0.0 {
                return None;
            }
        } else {
            let (u, v) = (lo / d[k], hi / d[k]);
            (t0, t1) = (t0.max(u.min(v)), t1.min(u.max(v)));
        }
    }
    (t0 <= t1).then_some(t0)
}

/// Distance from `p` in direction `d` to the first side crossed, and that side.
fn first(sides: &[Side], p: P2, d: P2, counts: impl Fn(usize, &Side) -> bool) -> Option<(f64, usize)> {
    first_of(sides, 0, p, d, counts, None)
}

/// The same with the boxes of all sides, when many rays are to come.
fn first_in(sides: &[Side], boxes: &[[P2; 2]], p: P2, d: P2, counts: impl Fn(usize, &Side) -> bool) -> Option<(f64, usize)> {
    let mut best = None;
    for (k, (b, c)) in boxes.iter().zip(sides.chunks(BOX)).enumerate() {
        if enters(b, p, d).is_some_and(|t| best.is_none_or(|b: (f64, usize)| t <= b.0)) {
            best = first_of(c, k * BOX, p, d, &counts, best);
        }
    }
    best
}

/// `base` is the number of the first of these sides, and `best` what was found before.
fn first_of(sides: &[Side], base: usize, p: P2, d: P2, counts: impl Fn(usize, &Side) -> bool, mut best: Option<(f64, usize)>) -> Option<(f64, usize)> {
    for (i, s) in sides.iter().enumerate().map(|(i, s)| (base + i, s)) {
        let den = cross(d, s.dir);
        if den.abs() < 1e-9 || !counts(i, s) {
            continue;
        }
        let w = sub(s.a, p);
        let (t, u) = (cross(w, s.dir) / den, cross(w, d) / den);
        if t > 1e-6 && u >= -1e-9 && u <= s.len + 1e-9 && best.is_none_or(|b| t < b.0) {
            best = Some((t, i));
        }
    }
    best
}

/// Divide [0, len]: cells start at `g` next to both ends and grow, each `grow` times the last, to `max`.
fn grade(len: f64, g: f64, max: f64, grow: f64) -> Vec<f64> {
    let g = g.min(max);
    if len <= 1.4 * g {
        return vec![];
    }
    let (mut half, mut x, mut d) = (vec![], 0.0, g);
    while x + d < len / 2.0 {
        x += d;
        half.push(x);
        d = (d * grow).min(max);
    }
    // Where the two ends nearly meet, drop the last step rather than leave a sliver.
    if len - 2.0 * x < 0.3 * d {
        half.pop();
        x = half.last().copied().unwrap_or(0.0);
    }
    let mid = len - 2.0 * x;
    let mut out = half.clone();
    // Fill the middle with equal cells no longer than the next step.
    let n = (mid / d - 0.15).ceil().max(1.0) as usize;
    out.extend((1..n).map(|i| x + mid * i as f64 / n as f64));
    out.extend(half.iter().rev().map(|h| len - h));
    out
}

struct Sheet {
    layer: usize,
    z: f64,
    /// Distance to the nearest other copper, above or below.
    h: f64,
    ops: Vec<Op>,
    /// Points the outline must keep, and open or closed chains the mesh must follow.
    keep: Vec<P2>,
    lines: Vec<Vec<P2>>,
    sides: Vec<Side>,
    /// Edges of all copper that carries port current, once known.
    traces: Vec<(P2, P2)>,
    /// Edges of live traces on neighbouring sheets, and how far away those sheets are: the return
    /// current under a trace is about as wide as that distance.
    faced: Vec<(P2, P2, f64)>,
    /// Long cells for that return current, side by side along each such edge.
    tiles: Vec<[P2; 4]>,
    node: HashMap<(i64, i64), usize>,
    pos: Vec<P2>,
}

struct WallRun {
    pts: Vec<P2>,
    z0: f64,
    z1: f64,
    port: Option<usize>,
    via: Option<usize>,
}

impl Sheet {
    fn make_sides(&mut self, set: &Settings, wall_edges: &std::collections::HashSet<(Grid, Grid)>) -> Result<(), String> {
        let mut loops = outline(&self.ops, &self.keep)?;
        // Not before it is known what matters.
        if !self.traces.is_empty() {
            ease(&mut loops, &self.keep, set.hmax, if set.thrift { 0.15 } else { 0.1 }, |p| self.traces.iter().map(|(a, b)| off(p, *a, *b)).fold(f64::INFINITY, f64::min))?;
        }
        spread(&mut loops, &self.keep, 3.0 * FLAT);
        let area: Vec<f64> = loops.iter().map(|l| 0.5 * (0..l.len()).map(|i| cross(l[i], l[(i + 1) % l.len()])).sum::<f64>()).collect();
        let round: Vec<f64> = loops.iter().map(|l| (0..l.len()).map(|i| dist(l[i], l[(i + 1) % l.len()])).sum()).collect();
        let mut sides: Vec<Side> = vec![];
        for (k, l) in loops.iter().enumerate() {
            // A hole belongs to the smallest outline around it.
            let island = if area[k] > 0.0 { k } else {
                (0..loops.len()).filter(|&o| area[o] > -area[k] && inside(&loops[o], l[0])).min_by(|a, b| area[*a].total_cmp(&area[*b])).unwrap_or(k)
            };
            let (base, n) = (sides.len(), l.len());
            for i in 0..n {
                let (a, b) = (l[i], l[(i + 1) % n]);
                let d = sub(b, a);
                let len = d[0].hypot(d[1]);
                let (ka, kb) = (key(a), key(b));
                let fixed = wall_edges.contains(&(ka.min(kb), ka.max(kb)));
                sides.push(Side {
                    a,
                    b,
                    dir: [d[0] / len, d[1] / len],
                    len,
                    width: f64::INFINITY,
                    gap: f64::INFINITY,
                    span: f64::INFINITY,
                    narrow: false,
                    even: true,
                    strip: 0.0,
                    fixed,
                    hot: false,
                    faces: false,
                    live: false,
                    kept: false,
                    island,
                    ring: k,
                    drawn: len,
                    rise: 0.0,
                    pin: !fixed && area[k] < 0.0 && round[k] < 1.5 * set.hmax,
                    nodes: vec![],
                    prev: base + (i + n - 1) % n,
                    next: base + (i + 1) % n,
                });
            }
        }
        // Every side looks at all others, which on a large board is most of the work.
        let boxed = boxes(&sides);
        let look = |i: usize| {
                let s = &sides[i];
                let n = s.normal();
                let at = |out: f64, counts: &dyn Fn(&Side) -> bool| {
                    let mut r = [0.13, 0.5, 0.87].map(|f| first_in(&sides, &boxed, along(s.at(f * s.len), n, out * 1e-5), [n[0] * out, n[1] * out], |k, x| k != i && counts(x)).map_or(f64::INFINITY, |r| r.0));
                    r.sort_by(f64::total_cmp);
                    r
                };
                let span = if s.pin { [f64::INFINITY; 3] } else { at(1.0, &|x| !x.fixed && !x.pin) };
                let along = first_in(&sides, &boxed, s.at(0.5 * s.len), n, |k, x| k != i && !x.fixed && !x.pin).is_none_or(|r| cross(s.dir, sides[r.1].dir).abs() < 0.05);
                [at(1.0, &|_| true)[0], at(-1.0, &|_| true)[0], span[0], span[1], f64::from(along)]
            };
        let mut probe: Vec<[f64; 5]> = vec![];
        for from in (0..sides.len()).step_by(512) {
            compute::in_time()?;
            probe.par_extend((from..(from + 512).min(sides.len())).into_par_iter().map(look));
        }
        for (s, p) in sides.iter_mut().zip(probe) {
            [s.width, s.gap, s.span] = [p[0], p[1], p[2]];
            s.narrow = p[3] <= 1.5 * set.hmax;
            s.even = p[4] > 0.0;
        }
        self.sides = sides;
        Ok(())
    }

    /// Take over what `warm` found out about the same copper without holes and parts, and leave out
    /// what it found irrelevant.
    fn inherit(&mut self, bare: &[Side], set: &Settings) {
        let mut keep = std::collections::HashSet::new();
        for x in self.sides.iter_mut().filter(|x| !x.fixed) {
            let m = x.at(x.len / 2.0);
            let Some(b) = bare.iter().min_by(|a, b| off(m, a.a, a.b).total_cmp(&off(m, b.a, b.b))) else { continue };
            (x.hot, x.faces, x.live) = (b.hot, b.faces, b.live && x.narrow);
            if b.kept {
                keep.insert(x.island);
            }
        }
        // On a large board, a small empty hole far from signals might as well be copper.
        let mut full = std::collections::HashSet::new();
        if set.thrift {
            let mut rings: HashMap<usize, Vec<P2>> = HashMap::new();
            for x in self.sides.iter().filter(|x| x.pin) {
                rings.entry(x.ring).or_default().push(x.a);
            }
            for (k, l) in rings {
                let empty = self.sides.iter().filter(|x| x.fixed || keep.contains(&x.island)).all(|x| x.ring == k || !inside(&l, x.a));
                if empty && !self.keep.iter().any(|p| inside(&l, *p)) && l.iter().all(|p| self.traces.iter().all(|t| off(*p, t.0, t.1) > FAR * set.wave)) {
                    full.insert(k);
                }
            }
        }
        let stay = |x: &Side| keep.contains(&x.island) && !full.contains(&x.ring);
        let mut to = vec![usize::MAX; self.sides.len()];
        let mut n = 0;
        for (t, _) in to.iter_mut().zip(&self.sides).filter(|x| stay(x.1)) {
            *t = n;
            n += 1;
        }
        self.sides.retain(stay);
        for x in &mut self.sides {
            (x.prev, x.next) = (to[x.prev], to[x.next]);
        }
    }

    /// Is there an outline side running from p to q?
    fn borders(&self, p: P2, q: P2) -> bool {
        self.sides.iter().any(|s| {
            let on = |x: P2| {
                let d = sub(x, s.a);
                cross(s.dir, d).abs() < 3.0 * SNAP && dot(s.dir, d) > -3.0 * SNAP && dot(s.dir, d) < s.len + 3.0 * SNAP
            };
            on(p) && on(q)
        })
    }

    /// The island whose copper covers a point.
    fn under(&self, p: P2) -> Option<usize> {
        let mut wind = 0;
        for s in &self.sides {
            let side = cross(sub(s.b, s.a), sub(p, s.a));
            if s.a[1] <= p[1] && s.b[1] > p[1] && side > 0.0 {
                wind += 1;
            } else if s.a[1] > p[1] && s.b[1] <= p[1] && side < 0.0 {
                wind -= 1;
            }
        }
        if wind > 0 { self.island(p) } else { None }
    }

    /// Distance across a gap from a side to the nearest other copper, if below `reach`.
    fn room(&self, i: usize, reach: f64) -> f64 {
        let s = &self.sides[i];
        // Not to what follows on the same outline, as in a concave corner.
        let mut skip = vec![i];
        for on in [|s: &Side| s.next, |s: &Side| s.prev] {
            let (mut k, mut len) = (on(s), 0.0);
            while k != i && len < 3.0 * reach {
                skip.push(k);
                len += self.sides[k].len;
                k = on(&self.sides[k]);
            }
        }
        let low = |s: &Side, k: usize| s.a[k].min(s.b[k]);
        let high = |s: &Side, k: usize| s.a[k].max(s.b[k]);
        let foot = |p: P2, s: &Side| s.at(dot(sub(p, s.a), s.dir).clamp(0.0, s.len));
        self.sides.iter().enumerate().filter(|(k, o)| (0..2).all(|k| low(o, k) < high(s, k) + reach && high(o, k) > low(s, k) - reach) && !skip.contains(k)).filter_map(|(_, o)| {
            let (p, q) = [(s.a, foot(s.a, o)), (s.b, foot(s.b, o)), (foot(o.a, s), o.a), (foot(o.b, s), o.b)].into_iter().min_by(|x, y| dist(x.0, x.1).total_cmp(&dist(y.0, y.1)))?;
            // Seen from outside the copper on both sides.
            (dot(sub(q, p), s.normal()) < 0.0 && dot(sub(p, q), o.normal()) < 0.0).then(|| dist(p, q))
        }).filter(|d| *d < reach).fold(f64::INFINITY, f64::min)
    }

    /// The island a via connects to: copper at its centre, or around the hole cut for its barrel.
    fn joined(&self, v: &crate::design::Via) -> Option<usize> {
        self.under(v.at).or_else(|| {
            let rim = self.sides.iter().filter(|s| s.fixed).find(|s| dist(v.at, s.at(s.len / 2.0)) < 0.75 * v.drill)?;
            Some(rim.island)
        })
    }

    /// The island touching or containing a point.
    fn island(&self, p: P2) -> Option<usize> {
        let s = self.sides.iter().min_by(|a, b| {
            let d = |s: &Side| dist(p, s.at(dot(sub(p, s.a), s.dir).clamp(0.0, s.len)));
            d(a).total_cmp(&d(b))
        })?;
        Some(s.island)
    }

    fn place_nodes(&mut self, set: &Settings, height: f64) {
        let mut sides = std::mem::take(&mut self.sides);
        for s in sides.iter_mut() {
            let (w, g) = (s.width, s.gap);
            let strip = strip_width(set, w, height, g);
            // Large boards go without on pads of traces, and beside a trace that is closer to its plane.
            let lesser = |s: &Side| s.live && s.width != s.span || s.faces && g > 1.2 * height;
            // Short sides of curves are fine enough already.
            if set.strip > 0.0 && s.hot && !s.fixed && !s.pin && s.len > 2.5 * strip && !(set.thrift && lesser(s)) {
                s.strip = strip;
            }
        }
        // Nodes every side must have: strip corners, and the corners of the side it faces.
        let turn = |a: &Side, b: &Side| cross(a.dir, b.dir).atan2(dot(a.dir, b.dir));
        let square = |t: f64| (t.abs() - std::f64::consts::FRAC_PI_2).abs() < 1e-3;
        let mut must: Vec<Vec<f64>> = sides.iter().map(|s| vec![0.0, s.len]).collect();
        for i in 0..sides.len() {
            let s = &sides[i];
            let (p, n) = (&sides[s.prev], &sides[s.next]);
            // A convex square corner carries the neighbour's strip across this side.
            if square(turn(p, s)) && turn(p, s) > 0.0 && p.strip > 0.0 {
                must[i].push(p.strip);
            }
            if square(turn(s, n)) && turn(s, n) > 0.0 && n.strip > 0.0 {
                must[i].push(s.len - n.strip);
            }
        }
        let own = must.clone();
        for i in 0..sides.len() {
            let s = &sides[i];
            if s.fixed || s.pin || s.span > 1.5 * set.hmax {
                continue;
            }
            // Current in a trace gathers at a via; the cells of a pour can do without its corners.
            for (j, o) in sides.iter().enumerate() {
                if i == j || (o.fixed || o.pin) && !s.live || dot(s.dir, o.dir) > -0.999 {
                    continue;
                }
                let d = dot(sub(o.a, s.a), s.normal());
                if d > 0.0 && d < s.span * 1.01 {
                    must[i].extend(own[j].iter().map(|t| dot(sub(o.at(*t), s.a), s.dir)));
                }
            }
        }
        for (i, m) in must.iter_mut().enumerate() {
            let s = &sides[i];
            let (len, tol) = (s.len, 0.3 * s.strip.max(0.02 * s.width.min(set.hmax)).max(10.0 * SNAP));
            m.retain(|t| *t > -SNAP && *t < len + SNAP);
            m.sort_by(f64::total_cmp);
            let mine = |t: f64| own[i].iter().any(|o| (o - t).abs() < SNAP);
            let mut kept: Vec<f64> = vec![];
            for &t in m.iter() {
                match kept.last().copied() {
                    // Its own nodes line up with its neighbours' strips and must stay.
                    Some(l) if t - l < if mine(t) && mine(l) { 5.0 * SNAP } else { tol } => {
                        if mine(t) && !mine(l) {
                            *kept.last_mut().unwrap() = t;
                        }
                    }
                    _ => kept.push(t),
                }
            }
            if kept.len() < 2 || (kept[kept.len() - 1] - len).abs() > SNAP {
                if kept.len() > 1 && len - kept[kept.len() - 1] < tol && !mine(kept[kept.len() - 1]) {
                    kept.pop();
                }
                kept.push(len);
            }
            // Corners exactly, not something projected to within rounding of them.
            kept[0] = 0.0;
            *kept.last_mut().unwrap() = len;
            if s.fixed {
                *m = vec![0.0, len];
                continue;
            }
            let g = if s.hot { 0.6 } else { 1.5 };
            // What copper and gaps ask for must shrink too where signoff goes to finer meshes, or it compares
            // two that are alike: 948 cells after 920, called converged with waves 1% slow.
            let finer = (SIGNOFF * set.hmax / set.wave).min(1.0);
            let g = (finer * (g * s.span).min(if s.hot && s.gap.is_finite() { 2.0 * s.gap.max(0.3 * s.span.min(set.hmax)) } else { f64::INFINITY })).min(set.hmax).max(2.0 * s.strip).max(if set.thrift { 0.25 } else { 0.0 } * set.hmax);
            let mut all = vec![0.0];
            for w in kept.windows(2) {
                all.extend(grade(w[1] - w[0], g, set.hmax, if set.thrift { 3.0 } else { 1.8 }).into_iter().map(|x| w[0] + x));
                all.push(w[1]);
            }
            *m = all;
        }
        for (s, m) in sides.iter_mut().zip(must) {
            s.nodes = m;
        }
        self.sides = sides;
    }

    /// Move hot edges outwards. Charge crowds at an edge, and cells of finite width cannot follow it:
    /// copper acts as if it ended 0.11 strips early. Thickness makes it act a little wider instead.
    /// `gaps`, the lines across parts, end on such edges and go along. Edges move as far as is right
    /// for current; `share` of that is right for charge, which `rise` sees to. `er` is the mean
    /// permittivity around the copper.
    fn push<'a>(&mut self, set: &Settings, t: f64, share: f64, er: f64, ports: &[P2], gaps: impl Iterator<Item = &'a mut P2>) {
        let n = self.sides.len();
        let mut rise = vec![0.0; n];
        let mut out: Vec<f64> = self.sides.iter().enumerate().zip(&mut rise).map(|((i, s), rise)| {
            let port = ports.iter().any(|p| dist(*p, s.at(dot(sub(*p, s.a), s.dir).clamp(0.0, s.len))) < 0.02);
            if !s.hot || s.fixed || port {
                return 0.0;
            }
            let cells = if set.strip > 0.0 { 0.11 * strip_width(set, s.width, self.h, s.gap) } else { 0.05 * s.width.min(3.0 * self.h) };
            // Half of Hammerstad and Jensen's widening of a thick strip, for each edge.
            let coth = 1.0 / (6.517 * s.width / self.h).sqrt().tanh();
            let thick = t / std::f64::consts::TAU * (1.0 + 4.0 * std::f64::consts::E * self.h / (t * coth * coth)).ln();
            // The walls of thick copper across a narrow gap form a capacitor. That is like a gap in
            // thin copper narrower by exp(-shrink), fitted to the 2D solver within 1% of the shrink,
            // whatever the height and widths. It fades once the plane is nearer than the other side.
            let near = if s.gap <= self.h { 1.0 } else { (self.h / s.gap).powi(2) };
            let (mut push, mut extra, mut cells) = (thick, 1.1 * (1.0 - share) * thick, cells);
            if s.gap.is_finite() {
                let shrink = std::f64::consts::FRAC_PI_2 * t / s.gap + 0.095 * (t / s.gap).powf(0.35);
                let left = s.gap * (-shrink).exp();
                // The charge on the walls sits in the lighter medium, that of a thin gap in both.
                // In a gap narrower than the strip at the edge, less of it gathers at the very edge.
                let much = (1.0 / share - 1.0) * shrink;
                let strip = if s.strip > 0.0 { s.strip } else { cells / 0.11 } + 0.5 * (s.gap - left);
                extra += near * (strip / (2.0 * (strip / left).sqrt().asinh().powi(2)) * much - extra);
                push += near * (0.5 * (s.gap - left) - push);
                // Cells beside a tight gap need this much, from thin strips solved both ways.
                cells += near * ((0.15 * strip).min(0.42 * left) - cells);
            }
            let mut limit = (0.49 * s.gap).min(0.25 * s.width);
            // Copper that is close but not alongside, such as a round pad, has no `gap`. Corners move
            // up to three times as far as their sides.
            let room = self.room(i, 4.0 * limit.min(cells + push));
            if room < 0.98 * s.gap {
                limit = limit.min(0.25 * room);
            }
            *rise = extra / er * ((cells + push).min(limit) - cells).max(0.0) / push;
            (cells + push).min(limit)
        }).collect();
        self.sides.iter_mut().zip(rise).for_each(|(s, l)| s.rise = l);
        let turn = |i: usize, j: usize| cross(self.sides[i].dir, self.sides[j].dir).atan2(dot(self.sides[i].dir, self.sides[j].dir));
        // Sides in one line move together, and so do those at a slight bend whose corner would else
        // have to move far to stay on both.
        let strained = |a: f64, b: f64, turn: f64| {
            let t = turn.abs();
            t < 0.02 || t < 1.0 && (a * a + b * b - 2.0 * a * b * t.cos()).max(0.0).sqrt() > 2.9 * a.max(b) * t.sin()
        };
        loop {
            let mut same = true;
            for i in 0..n {
                let j = self.sides[i].next;
                if (out[i] - out[j]).abs() > 1e-9 && strained(out[i], out[j], turn(i, j)) {
                    let e = out[i].min(out[j]);
                    (out[i], out[j]) = (e, e);
                    same = false;
                }
            }
            if same {
                break;
            }
        }
        // How far the start of each side moves.
        let mut step: Vec<P2> = (0..n).map(|i| {
            let j = self.sides[i].prev;
            let (u, v) = (self.sides[j].normal(), self.sides[i].normal());
            let (a, b) = (-out[j], -out[i]);
            let den = cross(u, v);
            if den.abs() < 0.02 {
                return [0.5 * (a * u[0] + b * v[0]), 0.5 * (a * u[1] + b * v[1])];
            }
            let d = [(a * v[1] - b * u[1]) / den, (b * u[0] - a * v[0]) / den];
            let l = d[0].hypot(d[1]);
            let most = 3.0 * out[i].max(out[j]);
            if l > most { [d[0] * most / l, d[1] * most / l] } else { d }
        }).collect();
        // A side too short for that, as at the bottom of a notch, would turn round: its ends all but meet.
        for i in 0..n {
            let s = &self.sides[i];
            let (a, b) = (along(s.a, step[i], 1.0), along(s.b, step[s.next], 1.0));
            if dot(sub(b, a), s.dir) < 3.0 * FLAT && s.len > 3.0 * FLAT {
                let mid = along(a, sub(b, a), 0.5);
                (step[i], step[s.next]) = (sub(along(mid, s.dir, -1.5 * FLAT), s.a), sub(along(mid, s.dir, 1.5 * FLAT), s.b));
            }
        }
        // Whatever still comes together where it was apart, such as the lips of a narrow mouth, moves
        // less until it does not. In the end it stays where it was, and there nothing met.
        for round in 0..6 + n {
            let new: Vec<(P2, P2)> = self.sides.iter().enumerate().map(|(i, s)| (along(s.a, step[i], 1.0), along(s.b, step[s.next], 1.0))).collect();
            // 2 for sides that cross, 1 for those that come too close.
            let close = |(a, b): (P2, P2), (p, r): (P2, P2)| {
                let there = (0..2).all(|k| a[k].min(b[k]) < p[k].max(r[k]) + 2.0 * FLAT && p[k].min(r[k]) < a[k].max(b[k]) + 2.0 * FLAT);
                if !there {
                    0
                } else if meet(a, b, p, r) {
                    2
                } else {
                    (off(a, p, r).min(off(b, p, r)).min(off(p, a, b)).min(off(r, a, b)) < 2.0 * FLAT) as i32
                }
            };
            let mut less = std::collections::HashSet::new();
            for i in 0..n {
                for k in i + 1..n {
                    let (s, o) = (&self.sides[i], &self.sides[k]);
                    if k != s.next && k != s.prev && close(new[i], new[k]) > 0 && close(new[i], new[k]) > close((s.a, s.b), (o.a, o.b)) {
                        less.extend([i, s.next, k, o.next]);
                    }
                }
            }
            if less.is_empty() {
                break;
            }
            less.iter().for_each(|i| step[*i] = step[*i].map(|x| if round >= 5 { 0.0 } else { 0.5 * x }));
        }
        // The line across a bridge ends on the outline, also where that has lost a step of a few micrometres,
        // here or as it moves.
        let mut gaps: Vec<&mut P2> = gaps.collect();
        let onto = |sides: &[Side], lines: &mut [Vec<P2>], gaps: &mut [&mut P2]| {
            let ends: std::collections::HashSet<Grid> = gaps.iter().map(|p| key(**p)).collect();
            for p in lines.iter_mut().flatten().filter(|p| ends.contains(&key(**p))).chain(gaps.iter_mut().map(|p| &mut **p)) {
                if let Some((r, s)) = sides.iter().map(|s| (off(*p, s.a, s.b), s)).min_by(|a, b| a.0.total_cmp(&b.0))
                    && (SNAP..0.01).contains(&r)
                {
                    *p = snap(s.at(dot(sub(*p, s.a), s.dir).clamp(0.0, s.len)));
                }
            }
        };
        onto(&self.sides, &mut self.lines, &mut gaps);
        let sides = &self.sides;
        let drag = |p: &mut P2| {
            let corner = (0..n).find(|i| dist(sides[*i].a, *p) < 3.0 * SNAP).map(|i| step[i]);
            // Part-way along a side: straight out, onto where that side goes.
            let side = || sides.iter().enumerate().find(|(_, s)| {
                let q = sub(*p, s.a);
                cross(s.dir, q).abs() < 5.0 * SNAP && dot(s.dir, q) > 0.0 && dot(s.dir, q) < s.len
            }).map(|(i, s)| {
                let (a, b) = (along(s.a, step[i], 1.0), along(s.b, step[s.next], 1.0));
                let t = (dot(sub(*p, a), s.dir) / dot(sub(b, a), s.dir).max(SNAP)).clamp(0.0, 1.0);
                sub(along(a, sub(b, a), t), *p)
            });
            if let Some(d) = corner.or_else(side) {
                *p = snap(along(*p, d, 1.0));
            }
        };
        self.lines.iter_mut().flatten().for_each(drag);
        gaps.iter_mut().for_each(|p| drag(p));
        for i in 0..n {
            let next = self.sides[i].next;
            let s = &mut self.sides[i];
            let (a, b) = (snap(along(s.a, step[i], 1.0)), snap(along(s.b, step[next], 1.0)));
            let d = sub(b, a);
            let len = d[0].hypot(d[1]);
            if len < 10.0 * SNAP || dot(d, s.dir) <= 0.0 {
                continue;
            }
            let from = dot(sub(a, s.a), s.dir);
            let k = s.nodes.len();
            // Inner nodes stay in place, unless that leaves too little room beside them.
            let stay = k < 3 || (s.nodes[1] - from > 0.5 * s.nodes[1] && from + len - s.nodes[k - 2] > 0.5 * (s.len - s.nodes[k - 2]));
            for (m, t) in s.nodes.iter_mut().enumerate() {
                *t = if m == 0 { 0.0 } else if m + 1 == k { len } else if stay { *t - from } else { *t * len / s.len };
            }
            (s.a, s.b, s.len, s.dir) = (a, b, len, [d[0] / len, d[1] / len]);
            if s.strip > 0.0 {
                s.strip += out[i];
            }
        }
        // A side too short to move must still meet its neighbours.
        for i in 0..n {
            let (p, q) = (self.sides[self.sides[i].prev].b, self.sides[self.sides[i].next].a);
            let s = &mut self.sides[i];
            if key(s.a) != key(p) || key(s.b) != key(q) {
                let d = sub(q, p);
                let len = d[0].hypot(d[1]);
                s.nodes.iter_mut().for_each(|t| *t *= len / s.len);
                *s.nodes.last_mut().unwrap() = len;
                (s.a, s.b, s.len) = (p, q, len);
                if len > 0.0 {
                    s.dir = [d[0] / len, d[1] / len];
                }
            }
        }
        onto(&self.sides, &mut self.lines, &mut gaps);
    }

    fn triangulate(&mut self, set: &Settings, cells: &mut Vec<Cell>) -> Result<Vec<[usize; 4]>, String> {
        let bad = |e| format!("cannot mesh this copper: {e:?}");
        let mut cdt = Cdt::new();
        let mut seen: HashMap<(i64, i64), FixedVertexHandle> = HashMap::new();
        let mut alias: HashMap<Grid, FixedVertexHandle> = HashMap::new();
        let mut put = |cdt: &mut Cdt, p: P2| -> Result<FixedVertexHandle, String> {
            // Points reached two ways may differ in rounding; take the one already there.
            let k = key(p);
            for (i, j) in (0..=2i64).flat_map(|r| (-r..=r).flat_map(move |i| (-r..=r).map(move |j| (i, j)))) {
                if let Some(h) = seen.get(&(k.0 + i, k.1 + j)) {
                    alias.insert(k, *h);
                    return Ok(*h);
                }
            }
            let h = cdt.insert(pt(snap(p))).map_err(bad)?;
            seen.insert(key(p), h);
            Ok(h)
        };
        // Outline first: it must never be cut by anything else.
        let mut rim: std::collections::HashSet<(FixedVertexHandle, FixedVertexHandle)> = Default::default();
        let mut whole = true;
        let mut stand: Vec<(Grid, P2)> = vec![];
        for (i, s) in self.sides.iter().enumerate() {
            // The line across a part ends on a side, but rounding puts it a hair inside or outside.
            // Unless the side has a corner there, a line from outside would cross it and be lost.
            let ends = self.lines.iter().flatten().filter(|p| off(**p, s.a, s.b) < 5.0 * SNAP).map(|p| dot(sub(*p, s.a), s.dir));
            let mut nodes = s.nodes.clone();
            // A node that close to it takes its place: two would leave the line beside the one where copper parts.
            for t in ends {
                match s.nodes.iter().find(|x| (*x - t).abs() < FLAT) {
                    Some(x) => stand.push((key(s.at(t)), s.at(*x))),
                    None => nodes.push(t),
                }
            }
            nodes.sort_by(f64::total_cmp);
            let h = nodes.iter().map(|t| put(&mut cdt, s.at(*t))).collect::<Result<Vec<_>, _>>()?;
            for w in h.windows(2).filter(|w| w[0] != w[1]) {
                if cdt.can_add_constraint(w[0], w[1]) {
                    cdt.add_constraint(w[0], w[1]);
                    rim.extend([(w[0], w[1]), (w[1], w[0])]);
                    continue;
                }
                whole = false;
                // A speck folded over at its own corner does no harm. Anything else would join what
                // is apart.
                let near = [|s: &Side| s.next, |s: &Side| s.prev].map(|on| std::iter::successors(Some(i), |k| Some(on(&self.sides[*k]))).take(4).collect::<Vec<_>>()).concat();
                if self.sides.iter().enumerate().any(|(k, t)| !near.contains(&k) && meet(s.a, s.b, t.a, t.b)) {
                    return Err(format!("outlines of copper cross in the mesh near ({:.3}, {:.3}), a fault of this program; more clearance there, or a slightly different to_ghz or fidelity, should get around it", s.a[0], s.a[1]));
                }
            }
        }
        let close = |p: P2| stand.iter().find(|(k, _)| { let q = key(p); (k.0 - q.0).abs().max((k.1 - q.1).abs()) <= 5 }).map_or(p, |x| x.1);
        for l in &self.lines {
            let h = l.iter().map(|p| put(&mut cdt, close(*p))).collect::<Result<Vec<_>, _>>()?;
            for w in h.windows(2).filter(|w| w[0] != w[1]) {
                if cdt.can_add_constraint(w[0], w[1]) {
                    cdt.add_constraint(w[0], w[1]);
                }
            }
        }
        // Tiles may differ in length from their neighbours: cut each side at every corner on it.
        let mut corners: Vec<P2> = self.tiles.iter().flatten().copied().chain(self.lines.iter().flatten().copied()).collect();
        corners.sort_by(|a, b| a[0].total_cmp(&b[0]));
        for q in &self.tiles {
            for (a, b) in (0..4).map(|i| (q[i], q[(i + 1) % 4])) {
                let (e, l) = (sub(b, a), dist(a, b));
                let (x0, x1) = (a[0].min(b[0]) - 3.0 * SNAP, a[0].max(b[0]) + 3.0 * SNAP);
                let some = &corners[corners.partition_point(|p| p[0] < x0)..corners.partition_point(|p| p[0] <= x1)];
                let mut on: Vec<(f64, P2)> = some.iter().map(|p| (dot(sub(*p, a), e) / l, *p)).filter(|(t, p)| *t > 3.0 * SNAP && *t < l - 3.0 * SNAP && cross(e, sub(*p, a)).abs() < 3.0 * SNAP * l).collect();
                on.push((0.0, a));
                on.push((l, b));
                on.sort_by(|p, q| p.0.total_cmp(&q.0));
                let h = on.iter().map(|p| put(&mut cdt, p.1)).collect::<Result<Vec<_>, _>>()?;
                for w in h.windows(2).filter(|w| w[0] != w[1]) {
                    if cdt.can_add_constraint(w[0], w[1]) {
                        cdt.add_constraint(w[0], w[1]);
                    }
                }
            }
        }
        // Distance to the nearest tile, negative inside.
        let tiled = |p: P2, reach: f64| self.tiles.iter().filter(|q| (0..2).all(|k| q.iter().any(|v| v[k] > p[k] - reach) && q.iter().any(|v| v[k] < p[k] + reach))).map(|q| {
            (0..4).map(|i| { let e = sub(q[(i + 1) % 4], q[i]); cross(sub(p, q[i]), e) / e[0].hypot(e[1]) }).fold(f64::MIN, f64::max)
        }).fold(f64::INFINITY, f64::min);
        let loops: Vec<(P2, P2)> = self.sides.iter().map(|s| (s.a, s.b)).collect();
        let copper = |p: P2| {
            let mut w = 0;
            for (a, b) in &loops {
                let side = cross(sub(*b, *a), sub(p, *a));
                if a[1] <= p[1] && b[1] > p[1] && side > 0.0 {
                    w += 1;
                } else if a[1] > p[1] && b[1] <= p[1] && side < 0.0 {
                    w -= 1;
                }
            }
            w > 0
        };
        // Strip lines, and rungs across strips and narrow traces.
        let mut soft: Vec<(P2, P2)> = vec![];
        for s in &self.sides {
            if s.strip == 0.0 {
                continue;
            }
            let (p, n, up) = (&self.sides[s.prev], &self.sides[s.next], s.normal());
            // Where the strip line starts and ends: on the neighbour's strip line, or on the neighbour.
            let end = |o: &Side| {
                let den = cross(s.dir, o.dir);
                (den.abs() > 0.05).then(|| {
                    let q = along(o.a, o.normal(), o.strip);
                    cross(sub(q, along(s.a, up, s.strip)), o.dir) / den
                })
            };
            let (t0, t1) = (end(p).unwrap_or(0.0), end(n).unwrap_or(s.len));
            let line = |t: f64| along(s.at(t), up, s.strip);
            let mut ts = vec![t0];
            ts.extend(s.nodes.iter().copied().filter(|t| *t > t0 + 0.2 * s.strip && *t < t1 - 0.2 * s.strip));
            ts.push(t1);
            if t1 - t0 < 0.5 * s.strip {
                continue;
            }
            for w in ts.windows(2) {
                soft.push((line(w[0]), line(w[1])));
            }
            for t in &ts {
                let foot = t.clamp(0.0, s.len);
                if s.nodes.iter().any(|x| (x - foot).abs() < SNAP) {
                    soft.push((s.at(foot), line(*t)));
                }
            }
            if s.span <= 1.5 * set.hmax {
                for t in &ts {
                    if let Some((d, j)) = first(&self.sides, line(*t), up, |_, x| !x.fixed && !x.pin) {
                        let o = &self.sides[j];
                        let q = along(line(*t), up, d);
                        let u = dot(sub(q, o.a), o.dir);
                        // At a bend a node can look along the other arm, and at a U as far as the third: that is
                        // no rung.
                        if dot(s.dir, o.dir) < -0.999 && d < 1.5 * set.hmax.min(s.span) && o.strip > 0.0 && d > o.strip * 1.5 && o.nodes.iter().any(|x| (x - u).abs() < 3.0 * SNAP) {
                            soft.push((line(*t), along(line(*t), up, d - o.strip)));
                        }
                    }
                }
            }
        }
        // Via rims keep exactly their own nodes, so nothing optional may come close to one.
        let rims: Vec<&Side> = self.sides.iter().filter(|s| s.fixed).collect();
        let clear = |p: P2, room: f64| rims.iter().all(|s| dist(p, s.at(dot(sub(p, s.a), s.dir).clamp(0.0, s.len))) > room);
        let free = |p: P2| {
            let off = |a: P2, b: P2| {
                let e = sub(b, a);
                let t = (dot(sub(p, a), e) / dot(e, e)).clamp(0.0, 1.0);
                dist(p, along(a, e, t)) > 2.0 * FLAT || dist(p, a) < 3.0 * SNAP || dist(p, b) < 3.0 * SNAP
            };
            self.sides.iter().all(|s| {
                let t = dot(sub(p, s.a), s.dir);
                if t < -0.01 || t > s.len + 0.01 || dot(sub(p, s.a), s.normal()).abs() > 0.01 {
                    return true;
                }
                let k = s.nodes.partition_point(|x| *x < t).clamp(1, s.nodes.len() - 1);
                off(s.at(s.nodes[k - 1]), s.at(s.nodes[k]))
            }) && self.lines.iter().flat_map(|l| l.windows(2)).all(|w| off(w[0], w[1]))
        };
        for (a, b) in &soft {
            let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
            let len = dist(*a, *b);
            if !copper(mid) || len < 3.0 * SNAP {
                continue;
            }
            let n = (len / 0.05).ceil().min(200.0) as usize;
            if !rims.is_empty() && (0..=n).any(|i| !clear(along(*a, sub(*b, *a), i as f64 / n as f64), 0.02)) {
                continue;
            }
            // A point just off an outline or a held line, but not on one of its nodes, would split it.
            if !(free(*a) && free(*b)) {
                continue;
            }
            let (ha, hb) = (put(&mut cdt, *a)?, put(&mut cdt, *b)?);
            if ha != hb && cdt.can_add_constraint(ha, hb) {
                cdt.add_constraint(ha, hb);
            }
        }
        // Wide areas: points on a graded lattice, coarser away from edges.
        let near = |p: P2| {
            let mut best = (f64::INFINITY, set.hmax, false, 0.9);
            for s in &self.sides {
                let t = dot(sub(p, s.a), s.dir).clamp(0.0, s.len);
                let d = dist(p, s.at(t));
                if d < best.0 {
                    let k = s.nodes.partition_point(|x| *x < t).clamp(1, s.nodes.len() - 1);
                    best = (d, s.nodes[k] - s.nodes[k - 1], s.strip > 0.0 && s.even && s.span <= 1.5 * set.hmax, if s.fixed || s.pin { 8.0 } else if s.hot { 0.9 } else { 1.4 });
                }
            }
            for l in &self.lines {
                for w in l.windows(2) {
                    let d = sub(w[1], w[0]);
                    let t = (dot(sub(p, w[0]), d) / dot(d, d)).clamp(0.0, 1.0);
                    let r = dist(p, along(w[0], d, t));
                    if r < best.0 {
                        best = (r, dist(w[0], w[1]), false, 0.9);
                    }
                }
            }
            best
        };
        let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
        for s in &self.sides {
            for k in 0..2 {
                lo[k] = lo[k].min(s.a[k]);
                hi[k] = hi[k].max(s.a[k]);
            }
        }
        if !self.faced.is_empty() || self.sides.iter().any(|s| s.span > 1.5 * set.hmax || s.strip == 0.0 || !s.even) {
            let h = set.hmax;
            let (nx, ny) = (((hi[0] - lo[0]) / h).ceil().max(1.0), ((hi[1] - lo[1]) / h).ceil().max(1.0));
            // Cells opposite a trace, in layer gaps right there, and how they grow away from it.
            let finer = (SIGNOFF * set.hmax / set.wave).min(1.0);
            let (at, rise) = if set.thrift { (2.5, 3.0) } else { (1.0, 1.2) };
            let mut todo: Vec<(P2, f64)> = vec![];
            for i in 0..nx as usize {
                for j in 0..ny as usize {
                    let c = [0.5 * (lo[0] + hi[0]) + (i as f64 + 0.5 - nx / 2.0) * h, 0.5 * (lo[1] + hi[1]) + (j as f64 + 0.5 - ny / 2.0) * h];
                    todo.push((c, h));
                }
            }
            while let Some((c, h)) = todo.pop() {
                compute::in_time()?;
                let room = tiled(c, h);
                if room < -0.71 * h {
                    continue;
                }
                let (d, g, narrow, grow) = near(c);
                let under = self.faced.iter().map(|(a, b, gap)| {
                    let e = sub(*b, *a);
                    let t = (dot(sub(c, *a), e) / dot(e, e)).clamp(0.0, 1.0);
                    at * gap + rise * dist(c, along(*a, e, t))
                }).fold(f64::INFINITY, f64::min);
                if h > (finer * grow * d + 0.7 * g).min(under).max(0.05 * set.hmax) {
                    for (sx, sy) in [(-1.0, -1.0), (1.0, -1.0), (-1.0, 1.0), (1.0, 1.0)] {
                        todo.push(([c[0] + sx * h / 4.0, c[1] + sy * h / 4.0], h / 2.0));
                    }
                } else if !narrow && d > 0.55 * h.min(1.5 * g) && room > 0.45 * h && copper(c) {
                    put(&mut cdt, c)?;
                }
            }
        }
        // Whatever is still too long, such as where lattice points fell next to vias, gets halved.
        for _ in 0..10 {
            let mut add: Vec<P2> = vec![];
            for e in cdt.undirected_edges().filter(|e| !e.is_constraint_edge()) {
                let [a, b] = e.positions().map(|p| [p.x, p.y]);
                let m = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
                if dist(a, b) > 1.5 * set.hmax && copper(m) && free(m) && clear(m, 0.02) && add.iter().all(|q| dist(*q, m) > 0.5 * set.hmax) {
                    add.push(m);
                }
            }
            if add.is_empty() {
                break;
            }
            for m in add {
                put(&mut cdt, m)?;
            }
        }
        // Back to plain arrays.
        self.pos = cdt.vertices().map(|v| [v.position().x, v.position().y]).collect();
        self.node = alias.into_iter().map(|(k, h)| (k, h.index())).collect();
        self.node.extend(self.pos.iter().enumerate().map(|(i, p)| (key(*p), i)));
        for p in self.lines.iter().flatten() {
            if let Some(i) = self.node.get(&key(close(*p))).copied() {
                self.node.entry(key(*p)).or_insert(i);
            }
        }
        // Points this close are one point; triangles between them vanish.
        let mut one: Vec<usize> = (0..self.pos.len()).collect();
        let mut bins: HashMap<Grid, Vec<usize>> = HashMap::new();
        for (i, p) in self.pos.iter().enumerate() {
            let c = ((p[0] / FLAT).floor() as i64, (p[1] / FLAT).floor() as i64);
            let near = (-1..=1).flat_map(|x| (-1..=1).map(move |y| (c.0 + x, c.1 + y))).filter_map(|c| bins.get(&c)).flatten();
            match near.copied().find(|o| dist(self.pos[*o], *p) < FLAT) {
                Some(o) => one[i] = o,
                None => bins.entry(c).or_default().push(i),
            }
        }
        self.node.values_mut().for_each(|i| *i = one[*i]);
        // An outline that something did cut no longer tells inside from outside.
        whole &= rim.iter().all(|(a, b)| cdt.get_edge_from_neighbors(*a, *b).is_some());
        let state = solid(&cdt, |a, b| whole && !rim.contains(&(a, b)), copper);
        let mut faces: Vec<([usize; 3], bool)> = vec![];
        for f in cdt.inner_faces() {
            let v = f.vertices().map(|v| one[v.fix().index()]);
            if v[0] != v[1] && v[1] != v[2] && v[2] != v[0] {
                faces.push((v, state[f.fix().index()]));
            }
        }
        flatten(&self.pos, &mut faces);
        let tris: Vec<[usize; 3]> = faces.into_iter().filter(|f| f.1).map(|f| f.0).collect();
        // Pair triangles that make a rectangle, longest shared edge first. A wall's edge stays.
        let hold: std::collections::HashSet<(usize, usize)> = self
            .lines
            .iter()
            .flat_map(|l| l.windows(2))
            .filter_map(|w| Some((*self.node.get(&key(w[0]))?, *self.node.get(&key(w[1]))?)))
            .map(|(a, b)| (a.min(b), a.max(b)))
            .collect();
        let mut by_edge: HashMap<(usize, usize), Vec<(usize, usize)>> = HashMap::new();
        for (t, v) in tris.iter().enumerate() {
            for k in 0..3 {
                let (a, b) = (v[(k + 1) % 3], v[(k + 2) % 3]);
                by_edge.entry((a.min(b), a.max(b))).or_default().push((t, v[k]));
            }
        }
        let mut diag: Vec<_> = by_edge.into_iter().filter(|(e, v)| v.len() == 2 && !hold.contains(e)).collect();
        diag.sort_by(|x, y| dist(self.pos[y.0.0], self.pos[y.0.1]).total_cmp(&dist(self.pos[x.0.0], self.pos[x.0.1])).then(x.0.cmp(&y.0)));
        let mut used = vec![false; tris.len()];
        let mut polys = vec![];
        for ((a, b), v) in diag {
            let ((t0, c), (t1, d)) = (v[0], v[1]);
            let p = |i: usize| self.pos[i];
            if used[t0] || used[t1] {
                continue;
            }
            // a-c-b-d is a rectangle when its diagonals halve each other and are equal.
            let size = dist(p(a), p(b));
            let mid = |i, j| [0.5 * (p(i)[0] + p(j)[0]), 0.5 * (p(i)[1] + p(j)[1])];
            let short = dist(p(a), p(c)).min(dist(p(b), p(c)));
            let tol = (0.01 * short).max(2.5 * SNAP).min(0.3 * short);
            if dist(mid(a, b), mid(c, d)) < tol && (dist(p(c), p(d)) - size).abs() < tol {
                (used[t0], used[t1]) = (true, true);
                let ccw = cross(sub(p(c), p(a)), sub(p(b), p(a))) > 0.0;
                polys.push(if ccw { [a, c, b, d] } else { [a, d, b, c] });
            }
        }
        polys.extend(tris.iter().zip(&used).filter(|(_, u)| !**u).map(|(t, _)| [t[0], t[1], t[2], usize::MAX]));
        // Copper that is one piece must be one piece of mesh, or it would silently be an open circuit.
        let mut up: Vec<usize> = (0..polys.len()).collect();
        let mut first: HashMap<(usize, usize), usize> = HashMap::new();
        for (i, q) in polys.iter().enumerate() {
            let n = if q[3] == usize::MAX { 3 } else { 4 };
            for e in 0..n {
                let (a, b) = (q[e], q[(e + 1) % n]);
                let o = *first.entry((a.min(b), a.max(b))).or_insert(i);
                let (x, y) = (root(&mut up, i), root(&mut up, o));
                up[x] = y;
            }
        }
        // And what is apart must stay apart, or it would silently be a short.
        let mut home: HashMap<usize, usize> = HashMap::new();
        for s in &self.sides {
            for w in s.nodes.windows(2) {
                let [Some(a), Some(b)] = [w[0], w[1]].map(|t| self.node.get(&key(s.at(t))).copied()) else { continue };
                let Some(q) = first.get(&(a.min(b), a.max(b))) else { continue };
                if *home.entry(root(&mut up, *q)).or_insert(s.island) != s.island {
                    return Err(format!("two pieces of copper near ({:.3}, {:.3}) mm are too close to tell apart in the mesh; let them overlap if they belong together, or leave at least 0.01 mm between them", s.a[0], s.a[1]));
                }
            }
        }
        let mut size: std::collections::BTreeMap<usize, f64> = Default::default();
        for (i, q) in polys.iter().enumerate() {
            let p = [0, 1, 2].map(|k| self.pos[q[k]]);
            *size.entry(root(&mut up, i)).or_default() += cross(sub(p[1], p[0]), sub(p[2], p[0])).abs();
        }
        let mut most: HashMap<usize, (f64, usize)> = HashMap::new();
        for (k, a) in &size {
            let e = most.entry(home.get(k).copied().unwrap_or(usize::MAX)).or_insert((*a, *k));
            if *a > e.0 {
                *e = (*a, *k);
            }
        }
        // The very tip of a spike may come off, too small to carry anything. No more than that.
        let spare: std::collections::HashSet<usize> = size.keys().copied().filter(|k| home.get(k).is_none_or(|i| most[i].1 != *k)).collect();
        if let Some(k) = size.iter().find(|(k, a)| spare.contains(k) && **a > 20.0 * FLAT * FLAT).map(|x| x.0) {
            let p = self.pos[polys[*k][0]];
            return Err(format!("the mesh came apart near ({:.3}, {:.3}), a fault of this program; a slightly different to_ghz or fidelity should get around it", p[0], p[1]));
        }
        let polys: Vec<[usize; 4]> = polys.into_iter().enumerate().filter(|(i, _)| !spare.contains(&root(&mut up, *i))).map(|x| x.1).collect();
        for q in &polys {
            let n = if q[3] == usize::MAX { 3 } else { 4 };
            let p3 = |i: usize| [self.pos[q[i]][0], self.pos[q[i]][1], self.z];
            let v = [p3(0), p3(1), p3(2), if n == 4 { p3(3) } else { p3(0) }];
            let e = |i: usize, j: usize| [v[j][0] - v[i][0], v[j][1] - v[i][1]];
            let area = if n == 3 { 0.5 * cross(e(0, 1), e(0, 2)).abs() } else { 0.5 * cross(e(0, 2), e(1, 3)).abs() };
            let center = [0, 1].map(|k| (0..n).map(|i| v[i][k]).sum::<f64>() / n as f64);
            let rise = self.sides.iter().filter(|s| s.rise > 0.0).filter(|s| {
                let on = |p: P2, d: f64| {
                    let q = sub(p, s.a);
                    dot(q, s.dir) > -d && dot(q, s.dir) < s.len + d && dot(q, s.normal()).abs() < d
                };
                if s.strip > 0.0 { on(center, s.strip) } else { v[..n].iter().any(|p| on([p[0], p[1]], 2.0 * FLAT)) }
            }).map(|s| s.rise).fold(0.0, f64::max);
            cells.push(Cell { shape: if n == 3 { Shape::Tri } else { Shape::Rect }, v, area, center: [center[0], center[1], self.z], layer: self.layer, rise });
        }
        Ok(polys)
    }
}

pub fn root(up: &mut [usize], mut i: usize) -> usize {
    while up[i] != i {
        up[i] = up[up[i]];
        i = up[i];
    }
    i
}

/// Points meant to lie on one line miss it by the rounding of coordinates, which leaves triangles of
/// next to no height. Dropping one would tear the copper on either side apart, so give its middle
/// point to the triangle across its longest edge.
fn flatten(pos: &[P2], faces: &mut Vec<([usize; 3], bool)>) {
    // The corner opposite the longest edge of a flat triangle.
    let height = |t: &[usize; 3]| {
        let len = |k: usize| dist(pos[t[(k + 1) % 3]], pos[t[(k + 2) % 3]]);
        let k = (0..3).max_by(|a, b| len(*a).total_cmp(&len(*b))).unwrap();
        (cross(sub(pos[t[1]], pos[t[0]]), sub(pos[t[2]], pos[t[0]])) / len(k), k, len(k))
    };
    let flat = |t: &[usize; 3]| Some(height(t)).filter(|h| h.0 < FLAT).map(|h| (h.1, (1e9 * h.2) as u64));
    // Longest first, so that what lies across the edge never reaches past its ends.
    let mut todo: std::collections::BinaryHeap<(u64, usize)> = faces.iter().enumerate().filter_map(|(i, f)| Some((flat(&f.0)?.1, i))).collect();
    if todo.is_empty() {
        return;
    }
    // Directed edges to their triangle.
    let mut of: HashMap<(usize, usize), usize> = HashMap::new();
    let edges = |t: [usize; 3]| [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])];
    for (i, f) in faces.iter().enumerate() {
        of.extend(edges(f.0).map(|e| (e, i)));
    }
    let mut gone = vec![false; faces.len()];
    // Every step shortens the longest edge or raises a triangle; the limit is a safeguard.
    let mut left = 50 * todo.len() + 1000;
    while let Some((_, i)) = todo.pop() {
        left -= 1;
        if left == 0 {
            break;
        }
        if gone[i] {
            continue;
        }
        let t = faces[i].0;
        let Some((k, len)) = flat(&t) else { continue };
        let (c, a, b) = (t[k], t[(k + 1) % 3], t[(k + 2) % 3]);
        let over = of.get(&(b, a)).copied();
        let new = over.map(|j| {
            let d = faces[j].0.into_iter().find(|v| *v != a && *v != b).unwrap();
            [[a, d, c], [d, b, c]]
        });
        // Next to one that is only just not flat, or was left before, two choices of diagonal could take turns forever.
        if let (Some(j), Some(new)) = (over, new)
            && flat(&faces[j].0).is_none_or(|f| f.1 > len)
            && new.iter().map(|n| height(n).0).fold(f64::MAX, f64::min) <= height(&t).0
        {
            faces[i].1 = faces[j].1;
            continue;
        }
        for e in edges(t) {
            of.remove(&e);
        }
        gone[i] = true;
        let (Some(j), Some(new)) = (over, new) else { continue };
        let (o, copper) = faces[j];
        for e in edges(o) {
            of.remove(&e);
        }
        gone[j] = true;
        // Both sides of the same sliver cancel.
        if o.contains(&c) {
            continue;
        }
        for n in new {
            of.extend(edges(n).map(|e| (e, faces.len())));
            todo.extend(flat(&n).map(|f| (f.1, faces.len())));
            faces.push((n, copper));
            gone.push(false);
        }
    }
    let mut it = gone.into_iter();
    faces.retain(|_| !it.next().unwrap());
}

fn strip_width(set: &Settings, width: f64, height: f64, gap: f64) -> f64 {
    (set.strip * width).min(0.4 * height).min(0.7 * gap).min(set.hmax / 3.0)
}

/// Offsets from a trace edge at which rows of tiles meet, up to `room`. One cell across a trace or
/// a gap of up to two layer gaps, then 1.2, 3.6 and 10.8 layer gaps wide, gives the inductance
/// of a trace within 0.5%: energy forgives a crude current.
fn rows(room: f64, gap: f64, max: f64) -> Vec<f64> {
    let (mut out, mut last, mut w) = (vec![0.0], 0.0, 1.2 * gap);
    while out.len() < 4 && w <= max && last + 0.4 * w <= room {
        last += w;
        out.push(last);
        w *= 3.0;
    }
    if room < 1.2 * gap || out.len() == 1 {
        return vec![0.0, room.min(max)];
    }
    // The last row ends where the room does, if that leaves no cell too wide.
    let k = if out.len() < 4 && w <= max { (room / last).min(1.1 * max / (w / 3.0)) } else { (room / last).min(1.0) };
    out.iter().map(|x| x * k).collect()
}

/// How far apart two convex shapes are (negative if they overlap), by the best separating side.
fn apart(p: &[P2], q: &[P2]) -> f64 {
    let one = |p: &[P2], q: &[P2]| {
        (0..p.len()).map(|i| {
            let e = sub(p[(i + 1) % p.len()], p[i]);
            let n = [e[1] / e[0].hypot(e[1]), -e[0] / e[0].hypot(e[1])];
            let far = p.iter().map(|x| dot(*x, n)).fold(f64::MIN, f64::max);
            q.iter().map(|x| dot(*x, n)).fold(f64::MAX, f64::min) - far
        }).fold(f64::MIN, f64::max)
    };
    one(p, q).max(one(q, p))
}

/// Tiles for a sheet under or over live traces. The return current varies quickly across a trace
/// but slowly along it, so tiles are as long as the trace's own cells. They leave out whatever is
/// near an outline, a bend or another trace; ordinary cells fill that in.
fn tile(sheet: &Sheet, sources: &[(&Sheet, f64)], set: &Settings) -> Result<Vec<[P2; 4]>, String> {
    struct Row<'a> { s: &'a Side, turn: [P2; 2], from: f64, to: f64, gap: f64 }
    let bounds = |p: &[P2]| p.iter().fold([f64::MAX, f64::MAX, f64::MIN, f64::MIN], |b, q| [b[0].min(q[0]), b[1].min(q[1]), b[2].max(q[0]), b[3].max(q[1])]);
    let far = |a: &[f64; 4], b: &[f64; 4], d: f64| a[0] > b[2] + d || b[0] > a[2] + d || a[1] > b[3] + d || b[1] > a[3] + d;
    let mut todo: Vec<(Row, f64, f64)> = vec![];
    for (o, gap) in sources {
        for (i, s) in o.sides.iter().enumerate().filter(|(_, s)| s.live && s.len > (1.5 * gap).max(0.5 * s.span.min(set.hmax))) {
            let n = s.normal();
            // Rows meet halfway to the next trace, and halfway across this one.
            let room = [0.13, 0.5, 0.87].iter().filter_map(|f| first(&o.sides, s.at(f * s.len), [-n[0], -n[1]], |k, x| k != i && x.live)).map(|r| r.0).fold(f64::INFINITY, f64::min);
            // At a gentle bend, rows of both sides meet on the line that halves the angle.
            let turn = [s.prev, s.next].map(|k| {
                let m = o.sides[k].normal();
                let c = 1.0 + dot(m, n);
                if c > 1.3 { [(m[0] + n[0]) / c, (m[1] + n[1]) / c] } else { n }
            });
            // Whichever side comes first covers a narrow trace or gap whole.
            let half = |x: f64| if x > 2.0 * gap { x / 2.0 } else { x };
            // Edges have moved outwards since the span was measured.
            let across = first(&o.sides, s.at(0.5 * s.len), n, |k, x| k != i && x.live).map_or(s.span, |r| if r.0 > s.span && r.0 < 1.4 * s.span { r.0 } else { s.span });
            for (room, sign) in [(half(across), 1.0), (half(room), -1.0)] {
                if room < 0.2 * gap && sign < 0.0 {
                    continue;
                }
                for w in rows(room, *gap, set.hmax).windows(2) {
                    let wide = w[1] - w[0];
                    // Room for the slant at either end.
                    let lean = [dot(turn[0], s.dir), -dot(turn[1], s.dir)].map(|x| (x * sign * w[1]).max(0.0) + 0.7 * wide);
                    if lean[0] + lean[1] > s.len && lean[0] + lean[1] > 1.5 * wide {
                        continue;
                    }
                    // Wide rows need not follow the trace's shortest cells.
                    let mut ts = vec![0.0];
                    for t in s.nodes.windows(2).filter(|t| t[0] >= lean[0] && t[0] <= s.len - lean[1]) {
                        let last = ts[ts.len() - 1];
                        if t[0] - last > 0.7 * wide || t[1] - last > 1.2 * set.hmax {
                            ts.push(t[0]);
                        }
                    }
                    ts.push(s.len);
                    for t in ts.windows(2) {
                        todo.push((Row { s, turn, from: sign * w[0], to: sign * w[1], gap: *gap }, t[0], t[1]));
                    }
                }
            }
        }
    }
    // The nearest sheet first, and rows close to their trace before those further out.
    todo.sort_by(|a, b| (b.0.gap, b.0.to.abs()).partial_cmp(&(a.0.gap, a.0.to.abs())).unwrap());
    let outline: Vec<([P2; 2], [f64; 4], f64)> = sheet.sides.iter().map(|s| ([s.a, s.b], bounds(&[s.a, s.b]), s.strip)).collect();
    let lines: Vec<([P2; 2], [f64; 4])> = sheet.lines.iter().flat_map(|l| l.windows(2)).map(|w| ([w[0], w[1]], bounds(w))).collect();
    let mut out: Vec<([P2; 4], [f64; 4], f64)> = vec![];
    while let Some((r, t0, t1)) = todo.pop() {
        compute::in_time()?;
        let at = |t: f64, o: f64| {
            let m = if t == 0.0 { r.turn[0] } else if t == r.s.len { r.turn[1] } else { r.s.normal() };
            along(r.s.at(t), m, o)
        };
        let q = if r.to > 0.0 { [at(t0, r.from), at(t1, r.from), at(t1, r.to), at(t0, r.to)] } else { [at(t0, r.to), at(t1, r.to), at(t1, r.from), at(t0, r.from)] };
        let wide = (r.to - r.from).abs();
        let b = bounds(&q);
        let good = (0..4).all(|i| cross(sub(q[(i + 1) % 4], q[i]), sub(q[(i + 2) % 4], q[(i + 1) % 4])) > 0.0)
            && sheet.under(q[0]).is_some()
            && outline.iter().all(|(s, c, strip)| { let d = (0.4 * wide).max(1.5 * strip); far(&b, c, d) || apart(&q, s) > d })
            && lines.iter().all(|(s, c)| far(&b, c, 3.0 * SNAP) || {
                // A corner part-way along an edge that a port's wall joins would cut that edge in two.
                let (e, l) = (sub(s[1], s[0]), dist(s[0], s[1]));
                apart(&q, s) > -3.0 * SNAP && q.iter().map(|p| sub(*p, s[0])).all(|p| cross(e, p).abs() > 5.0 * SNAP * l || (dot(p, e) / l).max(0.0).min(l - dot(p, e) / l) < 3.0 * SNAP)
            })
            // No other trace is closer to its middle. Those on sheets further away hardly show here.
            && sheet.faced.iter().filter(|f| f.2 < 1.01 * r.gap).all(|(a, e, gap)| {
                let own = 0.5 * (r.from + r.to).abs() / r.gap;
                far(&b, &bounds(&[*a, *e]), own * gap) || [0.0, 0.5, 1.0].iter().all(|f| off(along(r.s.at(t0 + f * (t1 - t0)), r.s.normal(), 0.5 * (r.from + r.to)), *a, *e) / gap > own - 0.02)
            })
            && out.iter().all(|(o, c, w)| { let d = 0.25 * wide.min(*w); far(&b, c, d) || { let a = apart(&q, o); a > d || a.abs() < 3.0 * SNAP } });
        if good {
            out.push((q, b, wide));
        } else if t1 - t0 > 2.0 * wide.max(0.6 * r.gap) {
            let m = 0.5 * (t0 + t1);
            todo.push((Row { s: r.s, ..r }, t0, m));
            todo.push((r, m, t1));
        }
    }
    Ok(out.into_iter().map(|t| t.0).collect())
}

/// Side length of a regular n-gon that acts like a round barrel of radius `r`.
fn barrel(at: P2, r: f64, n: usize) -> Vec<P2> {
    // A square conductor matches a round one of radius 0.59 x its side; larger n by equal area.
    let a = 2.0 * std::f64::consts::PI / n as f64;
    let rad = if n == 3 { r / 0.42175 / 3f64.sqrt() } else if n == 4 { r / 0.5902 / 2f64.sqrt() } else { r * (a / a.sin()).sqrt() };
    (0..n).map(|i| snap([at[0] + rad * ((i as f64 + 0.5) * a).cos(), at[1] + rad * ((i as f64 + 0.5) * a).sin()])).collect()
}

/// Outlines of layers, each worked out once however many parts and ports land there.
type Drawn = HashMap<usize, Vec<Vec<P2>>>;

/// The stretch of outline a port or part connects to, centred on `at`.
fn landing(d: &Design, drawn: &mut Drawn, layer: usize, at: P2) -> Result<(P2, P2), String> {
    let loops = match drawn.entry(layer) {
        Entry::Occupied(e) => e.into_mut(),
        Entry::Vacant(e) => e.insert(outline(&d.layer_ops(layer), &[])?),
    };
    let mut best: Option<(f64, P2, P2)> = None;
    for l in loops.iter() {
        for i in 0..l.len() {
            let (a, b) = (l[i], l[(i + 1) % l.len()]);
            let e = sub(b, a);
            let t = (dot(sub(at, a), e) / dot(e, e)).clamp(0.0, 1.0);
            let r = dist(at, along(a, e, t));
            if best.is_none_or(|x| r < x.0) {
                best = Some((r, a, b));
            }
        }
    }
    match best {
        Some((r, a, b)) if r < 0.02 => Ok((a, b)),
        _ => Err(format!("nothing to connect to at {}", d.unit.at(at))),
    }
}

/// Rectangle bridging `from` to `to`, as wide as the narrower landing and the neighbours allow.
fn bridge(d: &Design, drawn: &mut Drawn, layer: usize, from: P2, to: P2, room: f64) -> Result<(Vec<P2>, [P2; 2]), String> {
    let (len, dir) = (dist(from, to), sub(to, from));
    if len < 0.02 {
        return Err(format!("from and to must be at least {} apart", d.unit.len(0.02)));
    }
    let dir = [dir[0] / len, dir[1] / len];
    // Coordinates are mostly rounded, so an end meant to be on the edge, or in the middle of it, is there.
    let meant = |p: P2, d: &Design, drawn: &mut Drawn| -> Result<P2, String> {
        let (a, b) = landing(d, drawn, layer, p)?;
        let (mid, e) = ([0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])], sub(b, a));
        let t = cross(sub(a, p), e) / cross(dir, e);
        Ok(if dist(p, mid) < 0.01 { mid } else if t.abs() < 0.02 { along(p, dir, t) } else { p })
    };
    let (from, to) = (meant(from, d, drawn)?, meant(to, d, drawn)?);
    let (len, dir) = (dist(from, to), sub(to, from));
    let dir = [dir[0] / len, dir[1] / len];
    let n = [-dir[1], dir[0]];
    let (mut wide, mut ends) = (f64::MAX, vec![]);
    for p in [from, to] {
        let (a, b) = landing(d, drawn, layer, p)?;
        let (ta, tb) = (dot(sub(a, p), n), dot(sub(b, p), n));
        wide = wide.min(2.0 * ta.abs().min(tb.abs()).max(0.05));
        ends.push((a, b));
    }
    // Copper of either end may go on into the gap, such as a trace that leaves its pad below the part. The
    // middle of what is bare is where the two sides part.
    // For a part at a slant to both edges, all this runs along them: `lean` is how far forward per step aside.
    let slope = |(a, b): &(P2, P2)| { let e = sub(*b, *a); dot(e, dir) / dot(e, n) };
    let (k0, k1) = (slope(&ends[0]), slope(&ends[1]));
    let lean = if k0.abs().max(k1.abs()) < 2.0 && (k0 - k1).abs() < 0.3 { 0.5 * (k0 + k1) } else { 0.0 };
    let place = |p: P2| { let t = dot(sub(p, from), n); (dot(sub(p, from), dir) - lean * t, t) };
    let loops = &drawn[&layer];
    let size: Vec<f64> = loops.iter().map(|l| (0..l.len()).map(|i| cross(l[i], l[(i + 1) % l.len()])).sum()).collect();
    // A hole belongs to the smallest piece around it.
    let piece: Vec<usize> = (0..loops.len()).map(|i| if size[i] > 0.0 { i } else { (0..loops.len()).filter(|k| size[*k] > -size[i] && inside(&loops[*k], loops[i][0])).min_by(|a, b| size[*a].total_cmp(&size[*b])).unwrap_or(i) }).collect();
    let home = [0, 1].map(|k| loops.iter().position(|l| l.contains(&ends[k].0) && l.contains(&ends[k].1)).map(|i| piece[i]));
    // Both ends may be on one piece, as in a power divider. Then copper in the gap belongs to the end that is
    // nearer along the outline.
    let loop_of = [0, 1].map(|k| loops.iter().position(|l| l.contains(&ends[k].0) && l.contains(&ends[k].1)));
    let first = |k: usize| loop_of[k].and_then(|l| loops[l].iter().position(|p| *p == ends[k].0)).unwrap_or(0);
    let same = home[0] == home[1];
    let run: Vec<f64> = match loop_of[0].filter(|_| same && loop_of[0] == loop_of[1]) {
        Some(l) => std::iter::once(0.0).chain((0..loops[l].len()).scan(0.0, |r, i| { *r += dist(loops[l][i], loops[l][(i + 1) % loops[l].len()]); Some(*r) })).collect(),
        None => vec![],
    };
    let way = |i: usize, k: usize| { let (d, all) = ((run[i] - run[first(k)]).abs(), run[run.len() - 1]); d.min(all - d) };
    let (lo, hi) = (0.05 * len, 0.95 * len);
    // The middle of what is bare within `by` of the line between the ends, with a little on both sides of it,
    // and the room there.
    let fit = |by: f64| {
        let mut bare = [0.0, len];
        for (k, l) in loops.iter().enumerate().filter(|(k, _)| home.contains(&Some(piece[*k])) && (!same || !run.is_empty() && loop_of[0] == Some(*k))) {
            for (i, a) in l.iter().enumerate() {
                let b = l[(i + 1) % l.len()];
                let ((sa, ta), (sb, tb)) = (place(*a), place(b));
                // The stretch of this edge that is that near.
                let cut = |t: f64| sa + (sb - sa) * (t - ta) / (tb - ta);
                let (s0, s1) = if ta.min(tb) > by || ta.max(tb) < -by || ta == tb && by == 0.0 || by > 0.0 && ends.contains(&(*a, b)) {
                    continue;
                } else if ta == tb {
                    (sa, sb)
                } else {
                    (cut(ta.clamp(-by, by)), cut(tb.clamp(-by, by)))
                };
                let mine = if same { way(i, 0) < way(i, 1) } else { home[0] == Some(piece[k]) };
                for s in [s0, s1].into_iter().filter(|s| *s > lo && *s < hi) {
                    if mine { bare[0] = bare[0].max(s) } else { bare[1] = bare[1].min(s) }
                }
            }
        }
        let (mid, band) = if bare[1] - bare[0] > 0.02 { (0.5 * (bare[0] + bare[1]), 0.1 * (bare[1] - bare[0])) } else { (0.5 * len, 0.1 * len) };
        // Other copper beside the gap, such as a pour cut out around the part, must not touch the bridge.
        let mut room = room;
        // Nor may the line across it run into the edges that it starts from, when the part is at a slant to them.
        for ((a, b), s) in ends.iter().zip([0.0, len]) {
            let ((sa, ta), (sb, tb)) = (place(*a), place(*b));
            // Not one that it leaves sideways, such as the end of a trace with the ground point beside it.
            if (sb - sa).abs() < 4.0 * (tb - ta).abs() {
                room = room.min(0.6 * ((mid - s) * (tb - ta) / (sb - sa)).abs());
            }
        }
        for (l, p) in loops.iter().zip(&piece) {
            for (i, a) in l.iter().enumerate() {
                let b = &l[(i + 1) % l.len()];
                if ends.contains(&(*a, *b)) {
                    continue;
                }
                // The stretch of this edge next to the gap, less a little at both ends of it.
                let ((sa, ta), (sb, tb)) = (place(*a), place(*b));
                let least = |lo: f64, hi: f64, any: bool| {
                    if sa.max(sb) <= lo || sa.min(sb) >= hi || ta * tb <= 0.0 && !any {
                        return f64::INFINITY;
                    }
                    let at = |s: f64| if (sb - sa).abs() < 1e-9 { ta.abs().min(tb.abs()) } else { (ta + (tb - ta) * (s - sa) / (sb - sa)).abs() };
                    1.7 * at(sa.min(sb).max(lo)).min(at(sa.max(sb).min(hi)))
                };
                // The ends' own copper may touch the bridge, but not where its two sides part.
                let near = least(lo, hi, false);
                room = room.min(if home.contains(&Some(*p)) { near.max(0.3 * wide).min(least(mid - band, mid + band, true)) } else { near });
            }
        }
        (mid, room)
    };
    let (mut mid, mut room) = fit(0.0);
    // Copper that passes close by the line takes all the room there, so look for a place clear of it.
    if room < 0.3 * wide {
        let other = fit(0.15 * wide);
        if other.1 > room {
            (mid, room) = other;
        }
    }
    // A bridge a little narrower than its trace leaves steps that the mesh evens out, past the ends of
    // the cut where the part sits: copper then closed around it. So as wide as the trace, or clearly less.
    let w = if 2.0 * len >= 0.8 * wide && room >= wide { wide } else { (2.0 * len).min(room).min(0.8 * wide) };
    let q = |s: f64, t: f64| {
        let (s, t) = (s + lean * t * w / 2.0, t * w / 2.0);
        snap([from[0] + dir[0] * s + n[0] * t, from[1] + dir[1] * s + n[1] * t])
    };
    // Overlap the landings a little so the union is watertight.
    let o = 0.01;
    Ok((vec![q(-o, -1.0), q(len + o, -1.0), q(len + o, 1.0), q(-o, 1.0)], [q(mid, -1.0), q(mid, 1.0)]))
}

/// What `warm` found out about each via, and how many pieces of copper were left out.
struct Relevance {
    alive: Vec<bool>,
    signal: Vec<bool>,
    /// Ties one ground to another; no trace, grounded or not, ends on it.
    plain: Vec<bool>,
    dropped: usize,
}

/// Mark the sides worth resolving: copper wired to ports or parts, and whatever faces it. Pours and
/// other nets further away only need their overall shape.
fn warm(d: &Design, r: &Region, set: &Settings, sheets: &mut [Sheet], seeds: &[usize]) -> Relevance {
    // What copper is must not depend on how finely it is meshed.
    let cell = set.hmax.max(set.wave / 18.0);
    let mut live: Vec<(usize, usize)> = vec![];
    let find = |layer: usize, p: P2| sheets.iter().position(|s| s.layer == layer).and_then(|k| Some((k, sheets[k].island(p)?)));
    live.extend(d.ports.iter().filter_map(|p| find(p.layer, p.at)));
    // On a large board, copper behind a choke or a pull-up of some 250 ohms or more is no signal's.
    let omega = std::f64::consts::PI * 3e11 / set.wave; // Waves on a board are half as fast as in air.
    let open = |p: &Part| !set.thrift || match p.element {
        Element::R(r) => r < 250.0,
        Element::L { h, .. } => omega * h < 250.0,
        Element::C { .. } => true,
    };
    let links: Vec<([(usize, usize); 2], bool)> = d.parts.iter().filter_map(|p| Some(([find(p.layer, p.from)?, find(p.layer, p.to)?], open(p)))).collect();
    // Follow vias; one that reaches a bounding plane grounds its island.
    let hops: Vec<(Vec<(usize, usize)>, bool)> = d
        .vias
        .iter()
        .map(|v| {
            let on = |l: usize| l >= v.span.0 && l <= v.span.1;
            let at = (0..sheets.len()).filter(|k| on(sheets[*k].layer)).filter_map(|k| sheets[k].joined(v).map(|i| (k, i))).collect();
            let wired = |l: usize| on(l) && d.stack.plane_net(l) == v.net.as_deref();
            (at, r.bottom.is_some_and(wired) || r.top.is_some_and(wired))
        })
        .collect();
    live.extend(seeds.iter().flat_map(|k| hops[*k].0.iter().copied()));
    // Ground is whatever ports return to, and everything stitched to it.
    let mut returns = std::collections::HashSet::new();
    let mut grounded: std::collections::HashSet<(usize, usize)> = hops.iter().filter(|h| h.1).flat_map(|h| h.0.iter().copied()).collect();
    for p in &d.ports {
        let (layer, at) = match p.back {
            Return::Layer(l) => (l, p.at),
            Return::Point(t) => (p.layer, t),
        };
        if let Some(k) = sheets.iter().position(|s| s.layer == layer) {
            returns.extend(sheets[k].island(at).map(|i| (k, i)));
        }
    }
    grounded.extend(&returns);
    for _ in 0..4 {
        for (at, _) in &hops {
            if at.iter().any(|x| grounded.contains(x)) {
                grounded.extend(at);
            }
        }
    }
    // Half the outline length stands for the length of a trace.
    let mut half: HashMap<(usize, usize), f64> = HashMap::new();
    for (k, s) in sheets.iter().enumerate() {
        for x in &s.sides {
            *half.entry((k, x.island)).or_default() += 0.5 * x.len;
        }
    }
    // But a resonator or a stub that ends in a via is no ground: neither copper on a net of its own,
    // nor a small piece or a strip, whatever the band. A pour is, and what ports return to.
    let mut parts_of: HashMap<(usize, usize), (f64, bool, bool)> = HashMap::new();
    let polys: Vec<_> = d.shapes.iter().filter(|c| !c.cut).map(|c| (c, c.outline.polygon())).collect();
    // Without a plane, what ports return to says which net is ground.
    let mut nets: std::collections::HashSet<&str> = r.bottom.into_iter().chain(r.top).filter_map(|l| d.stack.plane_net(l)).collect();
    for (k, s) in sheets.iter().enumerate() {
        for x in s.sides.iter().filter(|x| returns.contains(&(k, x.island))) {
            let p = along(x.at(x.len / 2.0), x.normal(), 1e-3);
            nets.extend(polys.iter().filter(|(c, poly)| c.layer == s.layer && inside(poly, p)).filter_map(|(c, _)| c.net.as_deref()));
        }
    }
    for (k, s) in sheets.iter().enumerate() {
        for x in s.sides.iter().filter(|x| grounded.contains(&(k, x.island))) {
            let e = parts_of.entry((k, x.island)).or_default();
            e.0 += 0.5 * cross(x.a, x.b);
            let p = along(x.at(x.len / 2.0), x.normal(), 1e-3);
            for (c, _) in polys.iter().filter(|(c, poly)| c.layer == s.layer && inside(poly, p)) {
                e.1 |= c.pour.is_some();
                e.2 |= c.net.as_deref().is_none_or(|n| nets.contains(n));
            }
        }
    }
    let heights: Vec<f64> = sheets.iter().map(|s| s.h).collect();
    let element = |x: &(usize, usize)| !returns.contains(x) && parts_of.get(x).is_some_and(|(area, pour, ground)| {
        !pour && (!ground || *area < (set.wave / 6.0).powi(2) || !set.thrift && *area < 5.0 * heights[x.0] * half[x])
    });
    let mut k = 0;
    while k < live.len() {
        let me = live[k];
        // Signals pass through parts, but not on from ground into whatever else is tied to it.
        let past = links.iter().filter(|l| l.1 && !grounded.contains(&me) && l.0.contains(&me)).flat_map(|l| &l.0);
        for x in hops.iter().filter(|h| h.0.contains(&me)).flat_map(|h| &h.0).chain(past) {
            if !live.contains(x) {
                live.push(*x);
            }
        }
        k += 1;
    }
    // Copper long enough to resonate passes energy on through its neighbours, as in a coupled
    // filter, so it counts as live too, also where a via grounds one end.
    // Counting whatever hangs on the same vias.
    let long: std::collections::HashSet<(usize, usize)> = half.keys().copied().filter(|x| {
        let all: std::collections::HashSet<_> = hops.iter().filter(|h| h.0.contains(x)).flat_map(|h| &h.0).chain([x]).collect();
        all.into_iter().map(|i| half.get(i).unwrap_or(&0.0)).sum::<f64>() > set.wave / 8.0
    }).collect();
    // Distances from points along a side to the nearest of these edges, seen from above without `z`.
    let lies = |hot: &[(P2, P2, f64)], x: &Side, reach: f64, z: Option<f64>| -> Vec<f64> {
        let n = (x.len / reach).ceil().clamp(1.0, 200.0) as usize;
        (0..=n).map(|i| x.at(x.len * i as f64 / n as f64)).map(|p| hot.iter().map(|(a, b, h)| off(p, *a, *b).hypot(z.map_or(0.0, |z| z - h))).fold(f64::INFINITY, f64::min)).collect()
    };
    let mut hot: Vec<(P2, P2, f64)> = vec![];
    let mut near = std::collections::HashSet::new();
    let mut fresh = live.clone();
    while !fresh.is_empty() {
        let mut added: Vec<(P2, P2, f64)> = vec![];
        for (k, s) in sheets.iter_mut().enumerate() {
            // On grounded copper only free-standing arms count (an inverted-F, say), not the fingers of
            // a pour between other traces, nor what is left between a hole and the edge of the board.
            let clear = (4.0 * s.h).min(cell);
            let arms: Vec<bool> = s.sides.iter().map(|x| {
                let n = x.normal();
                x.span <= 1.5 * cell && x.gap > clear && first(&s.sides, along(x.at(x.len / 2.0), n, 1e-5), n, |_, o| !o.fixed && !o.pin).is_none_or(|(_, j)| s.sides[j].gap > 0.5 * clear)
            }).collect();
            for (x, arm) in s.sides.iter_mut().zip(arms).filter(|(x, _)| fresh.contains(&(k, x.island))) {
                x.hot = !x.pin && (!grounded.contains(&(k, x.island)) || arm || element(&(k, x.island)));
                x.live = x.hot && !x.fixed && x.narrow;
                x.faces = false;
                if x.hot {
                    added.push((x.a, x.b, s.z));
                }
            }
        }
        fresh.clear();
        hot.extend(&added);
        for (k, s) in sheets.iter_mut().enumerate() {
            let reach = 2.5 * s.h.min(cell);
            // How far each piece of copper runs right next to a hot one.
            let mut run: std::collections::BTreeMap<usize, f64> = Default::default();
            for x in s.sides.iter_mut().filter(|x| !x.hot) {
                let least = lies(&added, x, reach, Some(s.z)).into_iter().fold(f64::INFINITY, f64::min);
                x.hot = least < reach && !x.fixed;
                x.faces = x.hot;
                let me = (k, x.island);
                if least < 2.0 * reach && !live.contains(&me) && (!grounded.contains(&me) || element(&me)) {
                    let d = lies(&added, x, reach, Some(s.z));
                    let close = d.iter().filter(|d| **d < 1.5 * s.h).count() as f64 / d.len() as f64;
                    // Holes around vias make no line of a plane.
                    *run.entry(x.island).or_default() += if x.pin { 0.0 } else if d.iter().any(|d| *d < 0.5 * s.h) { set.wave } else { close * x.len };
                    if long.contains(&me) || least < reach || !set.thrift {
                        near.insert(me);
                    }
                }
            }
            // The edges of a wide plane are far from a trace that runs right across it.
            for (a, b, _) in added.iter().filter(|a| (a.2 - s.z).abs() > 1e-9 && (a.2 - s.z).abs() < reach) {
                let n = (dist(*a, *b) / reach).ceil().clamp(1.0, 200.0) as usize;
                let over = (0..n).filter_map(|i| s.under(along(*a, sub(*b, *a), (i as f64 + 0.5) / n as f64))).map(|i| (k, i));
                near.extend(over.filter(|me| !live.contains(me) && !grounded.contains(me)));
            }
            for (i, run) in run {
                let me = (k, i);
                // On a large board, only copper that couples as strongly as in a filter. Everywhere, of
                // what is grounded: a guard ring at the edge of the board is no resonator.
                if long.contains(&me) && (!set.thrift && !grounded.contains(&me) || run > set.wave / 10.0) {
                    live.push(me);
                    fresh.push(me);
                }
            }
        }
    }
    // Other nets out of reach carry little worth solving for. Vias keep a chain of islands together.
    let mut keep: std::collections::HashSet<_> = live.iter().chain(&grounded).copied().chain(near).chain(links.into_iter().flat_map(|l| l.0)).collect();
    for _ in 0..4 {
        for (at, _) in &hops {
            if at.iter().any(|x| keep.contains(x)) {
                keep.extend(at);
            }
        }
    }
    let dropped = half.keys().filter(|x| !keep.contains(x)).count();
    // The bare pad of a via, on a layer where it joins nothing, matters only next to a signal.
    for (v, (at, _)) in d.vias.iter().zip(&hops) {
        for x in at.iter().filter(|x| (grounded.contains(x) || !live.contains(x)) && half[x] < 2.0 * (v.pad + v.drill)) {
            let reach = 5.0 * sheets[x.0].h.min(cell);
            let beside: Vec<_> = hot.iter().filter(|a| a.2 == sheets[x.0].z).copied().collect();
            if sheets[x.0].sides.iter().filter(|s| s.island == x.1).all(|s| lies(&beside, s, reach, None).iter().all(|d| *d > reach)) {
                keep.remove(x);
            }
        }
    }
    for (k, s) in sheets.iter_mut().enumerate() {
        s.traces = hot.iter().map(|a| (a.0, a.1)).collect();
        s.sides.iter_mut().for_each(|x| x.kept = keep.contains(&(k, x.island)));
    }
    let signal: Vec<bool> = hops.iter().enumerate().map(|(k, (at, g))| !g && (seeds.contains(&k) || at.iter().any(|x| live.contains(x) && !grounded.contains(x)))).collect();
    let mut alive: Vec<bool> = hops.iter().zip(&signal).map(|((at, g), s)| *g || *s || at.iter().any(|x| keep.contains(x) || grounded.contains(x))).collect();
    // On a large board, vias that tie a pour to a solid plane far from signals need not be closer than
    // a tenth of a wavelength.
    if set.thrift {
        let idle = |k: usize| !signal[k] && hops[k].1 && hot.iter().all(|(a, b, _)| off(d.vias[k].at, *a, *b) > FAR * set.wave)
            && (0..signal.len()).all(|j| !signal[j] || dist(d.vias[k].at, d.vias[j].at) > FAR * set.wave);
        let (far, mut stay): (Vec<usize>, Vec<usize>) = (0..alive.len()).filter(|k| alive[*k]).partition(|k| idle(*k));
        for k in far {
            let ties = |j: usize| hops[j].0.iter().filter(|x| keep.contains(x)).collect::<Vec<_>>();
            let alike = |j: &usize| hops[*j].1 == hops[k].1 && ties(*j) == ties(k) && dist(d.vias[*j].at, d.vias[k].at) < FAR * set.wave;
            if stay.iter().any(alike) {
                alive[k] = false;
            } else {
                stay.push(k);
            }
        }
    }
    Relevance {
        alive,
        plain: d.vias.iter().zip(&signal).map(|(v, s)| !s && hot.iter().all(|(a, b, _)| off(v.at, *a, *b) > v.pad)).collect(),
        signal,
        dropped,
    }
}

/// `seeds` are vias known to carry signal in a neighbouring region.
pub fn build(d: &Design, r: &Region, set: &Settings, seeds: &[usize]) -> Result<Mesh, String> {
    let mut sheets: Vec<Sheet> = r
        .sheets
        .iter()
        .map(|&(layer, z)| Sheet {
            layer,
            z,
            h: r.sheets.iter().map(|s| s.1).chain(r.bottom.map(|_| 0.0)).chain(r.top.map(|_| r.height())).map(|o| (o - z).abs()).filter(|d| *d > 1e-9).fold(r.height(), f64::min),
            ops: d.layer_ops(layer),
            keep: vec![],
            lines: vec![],
            sides: vec![],
            traces: vec![],
            faced: vec![],
            tiles: vec![],
            node: HashMap::new(),
            pos: vec![],
        })
        .collect();
    let mut drawn = Drawn::new();
    let mut walls: Vec<WallRun> = vec![];
    let mut wall_edges = std::collections::HashSet::new();
    let (lowest, highest) = (r.bottom.unwrap_or(usize::MAX), r.top.unwrap_or(0));

    let mut posts: Vec<(usize, f64, f64)> = vec![];
    for (k, v) in d.vias.iter().enumerate() {
        let (top, bot) = (v.span.0.max(highest), v.span.1.min(lowest));
        if top >= bot {
            continue;
        }
        let ends = |l: usize| r.z_of(l).unwrap_or(if r.sheets.first().is_some_and(|s| l < s.0) { r.height() } else { 0.0 });
        let (z0, z1) = (ends(bot), ends(top));
        if z1 - z0 < 1e-6 {
            continue;
        }
        posts.push((k, z0, z1));
    }

    // A first look at the copper alone, without via holes or parts that would join signals to ground,
    // tells one from the other and what is worth keeping.
    for s in &mut sheets {
        s.make_sides(set, &wall_edges)?;
    }
    compute::in_time()?;
    let first = warm(d, r, set, &mut sheets, seeds);
    compute::in_time()?;
    let bare: Vec<Vec<Side>> = sheets.iter_mut().map(|s| std::mem::take(&mut s.sides)).collect();

    // Parts and coplanar ports bridge a gap in the sheet.
    let mut gaps: Vec<(usize, [P2; 2], P2)> = vec![];
    let bridges = d.parts.iter().map(|p| (p.name.clone(), p.layer, p.from, p.to)).chain(d.ports.iter().filter_map(|p| match p.back {
        Return::Point(t) => Some((format!("port {}", p.id), p.layer, p.at, t)),
        _ => None,
    }));
    let bridges: Vec<_> = bridges.collect();
    for (k, (what, layer, from, to)) in bridges.iter().enumerate() {
        let (layer, from, to) = (*layer, *from, *to);
        // Two bridges that touched would join their gaps into a short.
        let room = bridges.iter().enumerate().filter(|(j, b)| *j != k && b.1 == layer).map(|(_, b)| crate::design::room([from, to], [b.2, b.3])).fold(f64::INFINITY, f64::min);
        let here = sheets.iter().position(|s| s.layer == layer);
        if let Some(i) = here {
            let (poly, line) = bridge(d, &mut drawn, layer, from, to, room).map_err(|e| format!("{what}: {e}"))?;
            sheets[i].ops.push((poly, Act::Add));
            sheets[i].keep.extend(line);
            sheets[i].lines.push(line.to_vec());
            gaps.push((i, line, sub(to, from)));
        } else {
            gaps.push((usize::MAX, [[0.0; 2]; 2], [0.0; 2]));
        }
    }

    // A port in the middle of an edge uses the whole trace end. Elsewhere, on the side of a pour
    // say, it gets a stretch of its own.
    for p in &d.ports {
        let (Return::Layer(back), Some(i)) = (&p.back, sheets.iter().position(|s| s.layer == p.layer)) else { continue };
        let (a, b) = landing(d, &mut drawn, p.layer, p.at).map_err(|e| format!("port {}: {e}", p.id))?;
        sheets[i].keep.push(p.at);
        let e = sub(b, a);
        let len = e[0].hypot(e[1]);
        let at = dot(sub(p.at, a), e) / len;
        let reach = r.z_of(*back).map_or(1.0, |z| (z - sheets[i].z).abs()).max(0.25);
        if (at - len / 2.0).abs() < 0.02 * len + 0.02 || len < 3.0 * reach {
            continue;
        }
        let q = [(at - reach).max(0.0), (at + reach).min(len)].map(|t| snap(along(a, e, t / len)));
        sheets[i].ops.push((vec![q[0], q[1], q[0]], Act::Cut));
        sheets[i].keep.extend(q);
    }

    for (k, z0, z1) in posts {
        let v = &d.vias[k];
        if !first.alive[k] {
            continue;
        }
        if v.drill < 0.02 {
            return Err(format!("via at {}: a drill of {} is no hole; give the real one, or leave the via out", d.unit.at(v.at), d.unit.len(v.drill)));
        }
        let rad = v.drill / 2.0;
        let on = |s: &Sheet| s.layer >= v.span.0 && s.layer <= v.span.1;
        let mut pts = barrel(v.at, rad, if set.thrift && first.plain[k] && v.pad > 1.5 * v.drill { 3 } else { set.barrel });
        for i in 0..pts.len() {
            let (a, b) = (key(pts[i]), key(pts[(i + 1) % pts.len()]));
            wall_edges.insert((a.min(b), a.max(b)));
        }
        for s in sheets.iter_mut().filter(|s| on(s)) {
            s.ops.push((pts.clone(), Act::Cut));
            s.keep.extend(&pts);
        }
        pts.push(pts[0]);
        walls.push(WallRun { pts, z0, z1, port: None, via: Some(k) });
    }
    for (s, bare) in sheets.iter_mut().zip(&bare) {
        s.make_sides(set, &wall_edges)?;
        s.inherit(bare, set);
    }
    let dropped = first.dropped;
    for (k, s) in sheets.iter_mut().enumerate() {
        compute::in_time()?;
        s.place_nodes(set, s.h);
        compute::in_time()?;
        let t = if let crate::stack::Layer::Copper { t, .. } = d.stack.0[s.layer] { t } else { 0.0 };
        let ports: Vec<P2> = d.ports.iter().filter(|p| p.layer == s.layer && matches!(p.back, Return::Layer(_))).map(|p| p.at).collect();
        // The edges of thick copper face the lighter of the two media around it.
        // Of a thin outer coat, such as solder mask, less counts than of the air beyond it: for a line to
        // slow down as in the 2D solver, on boards of 0.1 to 1.6 mm and copper of 18 to 70 um.
        let (mut z, mut er) = (0.0, [1.0, 1.0]);
        let last = r.media.len().wrapping_sub(1);
        for (i, (h, m)) in r.media.iter().enumerate() {
            let bare = |z: f64| !r.sheets.iter().any(|s| (s.1 - z).abs() < 1e-9);
            let coat = 1.0 + (m.er - 1.0) * h / (h + 0.5 * t);
            if (z + h - s.z).abs() < 1e-9 { er[0] = if i == 0 && r.bottom.is_none() && bare(z) { coat } else { m.er } }
            if (z - s.z).abs() < 1e-9 { er[1] = if i == last && r.top.is_none() && bare(z + h) { coat } else { m.er } }
            z += h;
        }
        let share = 0.5 * (1.0 + er[0].min(er[1]) / er[0].max(er[1]));
        s.push(set, t.max(1e-6), share, 0.5 * (er[0] + er[1]), &ports, gaps.iter_mut().filter(|g| g.0 == k).flat_map(|g| &mut g.1));
    }
    for k in 0..sheets.len() {
        // Sheets run in one order of height, so neighbours in the list are neighbours in space.
        let near = [k.checked_sub(1), Some(k + 1)].into_iter().flatten().filter_map(|o| sheets.get(o));
        let z = sheets[k].z;
        let faced = near.flat_map(|o| o.sides.iter().filter(|x| x.live).map(move |x| (x.a, x.b, (o.z - z).abs()))).collect();
        sheets[k].faced = faced;
    }
    let mut widths = vec![0.0; d.ports.len()];

    // Upright ports hang from the outline nodes of the trace end.
    for (k, p) in d.ports.iter().enumerate() {
        let Return::Layer(back) = p.back else { continue };
        let Some(zt) = r.sheets.iter().find(|s| s.0 == p.layer).map(|s| s.1) else { continue };
        let Some(zb) = r.z_of(back) else {
            return Err(format!("port {}: a solid plane lies between {} and its ref {}", p.id, d.stack.name(p.layer), d.stack.name(back)));
        };
        let sheet = sheets.iter().find(|s| s.layer == p.layer).unwrap();
        let near = |s: &Side| dist(p.at, s.at(dot(sub(p.at, s.a), s.dir).clamp(0.0, s.len)));
        let side = sheet.sides.iter().min_by(|a, b| near(a).total_cmp(&near(b))).filter(|s| near(s) < 0.02).ok_or(format!("port {}: no copper edge at its position", p.id))?;
        widths[k] = side.drawn;
        let pts: Vec<P2> = side.nodes.iter().map(|t| snap(side.at(*t))).collect();
        if pts.len() < 2 {
            return Err(format!("port {}: no usable trace end here; the trace is probably too short or covered by other copper", p.id));
        }
        let inward = side.normal();
        // The wall of the port would join copper it passes through, or miss it, as luck has it.
        for s in sheets.iter().filter(|s| s.layer > p.layer.min(back) && s.layer < p.layer.max(back)) {
            let solid = |m: P2| copper(s.ops.iter().filter(|o| inside(&o.0, m)).map(|o| &o.1));
            if pts.windows(2).any(|w| solid(along([0.5 * (w[0][0] + w[1][0]), 0.5 * (w[0][1] + w[1][1])], inward, 0.01))) {
                return Err(format!("port {}: copper on {} lies between it and its ref {}; use ref {} there, or cut that copper away", p.id, d.stack.name(s.layer), d.stack.name(back), d.stack.name(s.layer)));
            }
        }
        if let Some(s) = sheets.iter_mut().find(|s| s.layer == back) {
            let barrel = |m: P2| d.vias.iter().any(|v| dist(v.at, m) < 0.6 * v.drill);
            let bare = pts.windows(2).map(|w| along([0.5 * (w[0][0] + w[1][0]), 0.5 * (w[0][1] + w[1][1])], inward, 0.01)).find(|m| s.under(*m).is_none() && !barrel(*m));
            if let Some(m) = bare {
                let none = if s.ops.is_empty() { format!(". Nothing is drawn on {0}: if it is all ground, give it \"plane\": true in the stackup", d.stack.name(back)) } else { String::new() };
                return Err(format!("port {}: its ref {} has no copper under the trace end at {}; a port needs ground below its whole width{none}", p.id, d.stack.name(back), d.unit.at(m)));
            }
            // Where ground ends level with the port, the wall stands on its edge. Nodes of that edge's own
            // would cut the wall's cells in two.
            for x in &mut s.sides {
                let on: Vec<f64> = pts.iter().map(|p| dot(sub(*p, x.a), x.dir)).collect();
                let (lo, hi) = on.iter().fold((f64::MAX, f64::MIN), |r, t| (r.0.min(*t), r.1.max(*t)));
                if x.fixed || pts.iter().any(|p| cross(x.dir, sub(*p, x.a)).abs() > 5.0 * SNAP) || hi < 5.0 * SNAP || lo > x.len - 5.0 * SNAP {
                    continue;
                }
                let last = x.nodes.len() - 1;
                let mut k = 0;
                x.nodes.retain(|t| { k += 1; k == 1 || k == last + 1 || *t < lo - 5.0 * SNAP || *t > hi + 5.0 * SNAP });
                x.nodes.extend(on.iter().filter(|t| **t > 5.0 * SNAP && **t < x.len - 5.0 * SNAP));
                x.nodes.sort_by(f64::total_cmp);
            }
            s.lines.push(pts.clone());
        }
        walls.push(WallRun { pts, z0: zt.min(zb), z1: zt.max(zb), port: Some(k), via: None });
    }

    let tiles: Result<Vec<Vec<[P2; 4]>>, String> = (0..sheets.len()).map(|k| {
        let near: Vec<(&Sheet, f64)> = [k.checked_sub(1), Some(k + 1)].into_iter().flatten().filter_map(|o| sheets.get(o)).map(|o| (o, (o.z - sheets[k].z).abs())).collect();
        tile(&sheets[k], &near, set)
    }).collect();
    for (s, t) in sheets.iter_mut().zip(tiles?) {
        s.tiles = t;
    }

    let signal = (0..d.vias.len()).filter(|k| first.signal[*k]).collect();
    let mut mesh = Mesh { dropped, signal, widths, ports: vec![vec![]; d.ports.len()], parts: vec![vec![]; d.parts.len()], ..Default::default() };
    // Every cell edge: which halves meet there. Sheet edges by (sheet, node, node).
    let mut meet: HashMap<(usize, usize, usize), Vec<Half>> = HashMap::new();
    for (k, s) in sheets.iter_mut().enumerate() {
        let first = mesh.cells.len();
        for (i, q) in s.triangulate(set, &mut mesh.cells)?.iter().enumerate() {
            let cell = first + i;
            let v = mesh.cells[cell].v;
            let n = if q[3] == usize::MAX { 3 } else { 4 };
            for e in 0..n {
                let (a, b) = (q[e], q[(e + 1) % n]);
                let half = if n == 3 {
                    Half { cell, from: v[(e + 2) % 3], axis: [0.0; 3] }
                } else {
                    let far = v[(e + 2) % 4];
                    let near = v[(e + 1) % 4];
                    let l = dist([near[0], near[1]], [far[0], far[1]]);
                    Half { cell, from: far, axis: [(near[0] - far[0]) / l, (near[1] - far[1]) / l, 0.0] }
                };
                meet.entry((k, a.min(b), a.max(b))).or_default().push(half);
            }
        }
    }

    // Walls, cut at every dielectric boundary and sheet, and into pieces no taller than hmax.
    let mut cuts = vec![0.0];
    for (h, _) in &r.media {
        cuts.push(cuts[cuts.len() - 1] + h);
    }
    let mut ends: Vec<(usize, Vec<usize>)> = vec![];
    let mut torn: Option<(P2, Option<usize>)> = None;
    for w in &walls {
        let mut zs = vec![w.z0];
        zs.extend(cuts.iter().copied().filter(|z| *z > w.z0 + 1e-9 && *z < w.z1 - 1e-9));
        zs.push(w.z1);
        let mut fine = vec![zs[0]];
        for p in zs.windows(2) {
            let n = ((p[1] - p[0]) / set.hmax).ceil().max(1.0) as usize;
            fine.extend((1..=n).map(|i| p[0] + (p[1] - p[0]) * i as f64 / n as f64));
        }
        for q in w.pts.windows(2) {
            let mut below: Option<Half> = None;
            for (i, z) in fine.windows(2).enumerate() {
                let (za, zb) = (z[0], z[1]);
                let cell = mesh.cells.len();
                let v = |p: P2, z: f64| [p[0], p[1], z];
                let len = dist(q[0], q[1]);
                mesh.cells.push(Cell {
                    shape: Shape::Wall,
                    v: [v(q[0], za), v(q[1], za), v(q[1], zb), v(q[0], zb)],
                    area: len * (zb - za),
                    center: [0.5 * (q[0][0] + q[1][0]), 0.5 * (q[0][1] + q[1][1]), 0.5 * (za + zb)],
                    layer: if w.port.is_some() { PORT } else { VIA },
                    rise: 0.0,
                });
                let down = Half { cell, from: v(q[0], zb), axis: [0.0, 0.0, -1.0] };
                let up = Half { cell, from: v(q[0], za), axis: [0.0, 0.0, 1.0] };
                let mut join = |z: f64, mine: Half, other: Option<Half>, mesh: &mut Mesh, is_end: bool| {
                    // On a sheet: join its edge. Otherwise straight on, or into a plane.
                    let sheet = sheets.iter().position(|s| (s.z - z).abs() < 1e-9);
                    let edge = sheet.and_then(|k| Some((k, *sheets[k].node.get(&key(q[0]))?, *sheets[k].node.get(&key(q[1]))?))).map(|(k, a, b)| (k, a.min(b), a.max(b)));
                    let copper = edge.filter(|e| meet.contains_key(e));
                    if let (Some(k), None) = (sheet, copper)
                        && (sheets[k].borders(q[0], q[1]) || sheets[k].under([0.5 * (q[0][0] + q[1][0]), 0.5 * (q[0][1] + q[1][1])]).is_some())
                    {
                        torn = Some((q[0], w.port));
                    }
                    if let Some(e) = copper {
                        let list = meet.get_mut(&e).unwrap();
                        list.extend(other);
                        // Wall first, so its current is the sum of the bases at this edge.
                        list.insert(0, mine);
                        if let (Some(p), true) = (w.port, is_end) {
                            ends.push((p, vec![e.0, e.1, e.2]));
                        }
                    } else if let Some(o) = other {
                        mesh.bases.push(Basis { a: o, b: Some(mine) });
                    } else if let Some(plane) = if z < 1e-9 { r.bottom } else if z > r.height() - 1e-9 { r.top } else { None } {
                        if let Some(v) = w.via
                            && d.vias[v].net.as_deref() != d.stack.plane_net(plane)
                        {
                            // A hole in the plane. Signals pass on to the next region; others end.
                            if !first.signal[v] && !seeds.contains(&v) {
                                return;
                            }
                            let n = mesh.bases.len();
                            match mesh.links.iter_mut().find(|l| (l.0, l.1) == (v, plane)) {
                                Some(l) => l.2.push(n),
                                None => mesh.links.push((v, plane, vec![n])),
                            }
                        }
                        mesh.bases.push(Basis { a: mine, b: None });
                        if let (Some(p), true) = (w.port, is_end) {
                            mesh.ports[p].push(mesh.bases.len() - 1);
                        }
                    }
                };
                let last = i + 2 == fine.len();
                // The port gap is at the end away from the trace.
                let at_bottom = w.port.is_some_and(|p| r.z_of(d.ports[p].layer).unwrap() > w.z0 + 1e-9);
                join(za, down, below.take(), &mut mesh, i == 0 && at_bottom);
                if last {
                    join(zb, up, None, &mut mesh, !at_bottom);
                } else {
                    below = Some(up);
                }
            }
        }
    }
    // A wall that should join copper but does not would silently be an open circuit.
    if let Some((p, port)) = torn {
        // Mostly the drawing is at fault, so say how.
        if let Some((index, port)) = port.map(|k| (k, &d.ports[k]))
            && let Return::Layer(back) = port.back
        {
            let foot = walls.iter().find(|w| w.port == Some(index)).map_or(vec![], |w| w.pts.windows(2).flat_map(|w| (0..=16).map(|i| along(w[0], sub(w[1], w[0]), i as f64 / 16.0))).collect());
            let reach = |s: &Sheet| foot.iter().filter(|m| s.under(**m).is_some()).count();
            let net = |layer: usize, m: P2| d.shapes.iter().rev().find(|c| c.layer == layer && !c.cut && c.pour.is_none() && (inside(&c.outline.polygon(), m) || crate::design::edge_distance(&c.outline.polygon(), m) < 0.02)).and_then(|c| c.net.as_deref());
            if let Some(n) = net(port.layer, port.at).filter(|n| net(back, port.at) == Some(*n)) {
                return Err(format!("port {}: on its ref {} there is copper of its own net {n} below it, at {}, and no ground; move the port to a trace end that has ground below, or use to for a ground point on the same layer", port.id, d.stack.name(back), d.unit.at(port.at)));
            }
            if let Some(s) = sheets.iter().find(|s| s.layer == back && reach(s) < foot.len()) {
                return Err(format!("port {}: its ref {} has copper under only a part of the trace end, near {}; a port needs ground below its whole width", port.id, d.stack.name(s.layer), d.unit.at(p)));
            }
        }
        return Err(format!("could not join the copper at {} to the via or port there; move it slightly or simplify the copper around it", d.unit.at(p)));
    }
    let mut edges: Vec<_> = meet.into_iter().collect();
    edges.sort_by_key(|e| e.0);
    // Of each gap, the edges on its middle with the cells on both sides, and what cells the edges next to it join.
    let mut middle: Vec<(Vec<(usize, usize, usize)>, Vec<(usize, usize)>)> = vec![Default::default(); gaps.len()];
    for (e, list) in edges {
        let first = mesh.bases.len();
        for b in &list[1..] {
            mesh.bases.push(Basis { a: list[0], b: Some(*b) });
        }
        for (p, k) in &ends {
            if k[..] == [e.0, e.1, e.2] {
                mesh.ports[*p].extend(first..mesh.bases.len());
            }
        }
        for (g, (sheet, line, _)) in gaps.iter().enumerate().filter(|g| g.1.0 == e.0) {
            let (q, l) = (|i: usize| sub(sheets[*sheet].pos[i], line[0]), sub(line[1], line[0]));
            let len = l[0].hypot(l[1]);
            let on = |i: usize| cross(l, q(i)).abs() < NEAR * len && dot(q(i), l) > -NEAR * len && dot(q(i), l) < len * (len + NEAR);
            match (on(e.1), on(e.2)) {
                (true, true) if list.len() == 2 => middle[g].0.push((first, list[0].cell, list[1].cell)),
                (true, false) | (false, true) => middle[g].1.extend(list.windows(2).map(|w| (w[0].cell, w[1].cell))),
                _ => {}
            }
        }
    }
    let coplanar: Vec<usize> = (0..d.ports.len()).filter(|p| matches!(d.ports[*p].back, Return::Point(_))).collect();
    for (g, (met, tied)) in middle.iter().enumerate() {
        let (_, line, dir) = &gaps[g];
        let side = |c: usize| {
            let (c, l) = (&mesh.cells[c], sub(line[1], line[0]));
            let by = |p: &P3| cross(l, sub([p[0], p[1]], line[0])) / l[0].hypot(l[1]) * cross(l, *dir).signum();
            // Also a strip as thin that the line runs along, in a gap of a few micrometres.
            if c.v.iter().all(|p| by(p).abs() < NEAR) || by(&c.center).abs() < 0.2 * NEAR { 0.0 } else { c.area * by(&c.center).signum() }
        };
        let on = across(met, tied, side);
        for (i, ahead) in &on {
            let b = &mut mesh.bases[*i];
            if let (false, Some(x)) = (ahead, b.b) {
                *b = Basis { a: x, b: Some(b.a) };
            }
        }
        let list = if g < d.parts.len() { &mut mesh.parts[g] } else { &mut mesh.ports[coplanar[g - d.parts.len()]] };
        list.extend(on.iter().map(|x| x.0));
    }
    // Without a basis across its gap, a part would be a short and a port would see an open end.
    for ((sheet, line, _), (what, on)) in gaps.iter().zip(&bridges).zip(mesh.parts.iter().chain(coplanar.iter().map(|p| &mesh.ports[*p]))).map(|((g, b), on)| (g, (&b.0, on))) {
        if *sheet != usize::MAX && on.is_empty() {
            return Err(format!("{what}: could not connect it at {}; check that copper ends on both sides of its gap, and that it runs straight across", d.unit.at(line[0])));
        }
    }
    if let Some((a, b)) = joined(d, r, &mesh, !set.thrift)? {
        return Err(format!("the mesh joins copper at {} and {} that is apart, a fault of this program; a slightly different to_ghz or fidelity should get around it", d.unit.at(a), d.unit.at(b)));
    }
    Ok(mesh)
}

/// The edges where current passes the middle of a bridge, each with whether it runs from `a` to `b` of its
/// basis as the part does. Of all edges on that line, `met`, some do not count: flat triangles on it have other
/// edges there, which the same current would pass again, and an edge at the end of the line may have the same
/// copper on both sides. So what matters is which side the cells belong to, as joined by the edges `tied` next
/// to the line. `side` is the area of a cell, below zero before the line and nothing on it.
fn across(met: &[(usize, usize, usize)], tied: &[(usize, usize)], side: impl Fn(usize) -> f64) -> Vec<(usize, bool)> {
    let mut of: HashMap<usize, usize> = HashMap::new();
    let mut up: Vec<usize> = vec![];
    let mut sum: Vec<f64> = vec![];
    for c in met.iter().flat_map(|m| [m.1, m.2]).chain(tied.iter().flat_map(|t| [t.0, t.1])) {
        of.entry(c).or_insert_with(|| {
            up.push(up.len());
            sum.push(side(c));
            up.len() - 1
        });
    }
    for (a, b) in tied {
        let (a, b) = (root(&mut up, of[a]), root(&mut up, of[b]));
        if a != b {
            up[a] = b;
            sum[b] += sum[a];
        }
    }
    let ends: Vec<(usize, usize)> = met.iter().map(|m| (root(&mut up, of[&m.1]), root(&mut up, of[&m.2]))).collect();
    // Flat cells go with the side they touch, those before the line first, so the part sits beyond them.
    let mut flat: Vec<usize> = ends.iter().flat_map(|e| [e.0, e.1]).filter(|i| sum[*i] == 0.0).collect();
    for from in [-1.0, 1.0] {
        while let Some(k) = flat.iter().position(|i| ends.iter().any(|e| e.0 == *i && sum[e.1] * from > 0.0 || e.1 == *i && sum[e.0] * from > 0.0)) {
            sum[flat.swap_remove(k)] = from * f64::MIN_POSITIVE;
        }
    }
    met.iter().zip(ends).filter(|(_, e)| sum[e.0] * sum[e.1] < 0.0).map(|(m, e)| (m.0, sum[e.0] < 0.0)).collect()
}

/// Two points of copper that are apart in the drawing but joined in the mesh, other than by ports and
/// parts, which bridge gaps. Of large boards, which may lose holes far from any signal along with what is
/// in them, only what ports and parts sit on counts.
fn joined(d: &Design, r: &Region, m: &Mesh, all: bool) -> Result<Option<(P2, P2)>, String> {
    let own: std::collections::HashSet<usize> = m.ports.iter().chain(&m.parts).flatten().copied().collect();
    let mut up: Vec<usize> = (0..m.cells.len()).collect();
    for b in m.bases.iter().enumerate().filter(|(i, _)| !own.contains(i)).map(|b| b.1) {
        let Some(o) = &b.b else { continue };
        if [b.a.cell, o.cell].iter().all(|c| m.cells[*c].shape != Shape::Wall) {
            let (x, y) = (root(&mut up, b.a.cell), root(&mut up, o.cell));
            up[x] = y;
        }
    }
    for &(layer, _) in &r.sheets {
        let loops = outline(&d.layer_ops(layer), &[])?;
        let size: Vec<f64> = loops.iter().map(|l| 0.5 * (0..l.len()).map(|i| cross(l[i], l[(i + 1) % l.len()])).sum::<f64>()).collect();
        let boxes: Vec<[P2; 2]> = loops.iter().map(|l| around(l)).collect();
        // The smallest outline around a point says which piece it is on.
        let on = |p: P2| (0..loops.len()).filter(|i| (0..2).all(|k| boxes[*i][0][k] <= p[k] && p[k] <= boxes[*i][1][k]) && inside(&loops[*i], p)).min_by(|a, b| size[*a].abs().total_cmp(&size[*b].abs())).filter(|i| size[*i] > 0.0);
        let ends = d.parts.iter().filter(|p| p.layer == layer).flat_map(|p| [p.from, p.to]).chain(d.ports.iter().filter(|p| p.layer == layer).map(|p| p.at));
        let near: std::collections::HashSet<usize> = ends.filter_map(|p| {
            let to = |i: &usize| (0..loops[*i].len()).map(|k| off(p, loops[*i][k], loops[*i][(k + 1) % loops[*i].len()])).fold(f64::MAX, f64::min);
            (0..loops.len()).map(|i| (to(&i), i)).min_by(|a, b| a.0.total_cmp(&b.0)).map(|x| x.1)
        }).collect();
        let mut of: HashMap<usize, (usize, P2)> = HashMap::new();
        for (i, c) in m.cells.iter().enumerate().filter(|(_, c)| c.layer == layer) {
            let p = [c.center[0], c.center[1]];
            let Some(k) = on(p).filter(|k| all || near.contains(k)) else { continue };
            let e = of.entry(root(&mut up, i)).or_insert((k, p));
            if e.0 != k {
                return Ok(Some((e.1, p)));
            }
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    /// Traces at odd angles, as an agent found them torn or refused.
    /// Each pair of segments that meets is split there, also where many lie in a few rows.
    #[test]
    fn arranged_segments_only_meet_at_their_ends() {
        let mut r = 7u64;
        let mut next = |n: u64| { r = r.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((r >> 33) % n) as i64 };
        let mut segs: Vec<(Grid, Grid)> = (0..120).map(|k| { let (x, y, w) = (next(40000), next(40000), if k % 10 == 0 { 40000 } else { 3000 }); ((x, y), (x + next(w as u64), y + next(w as u64) - w / 2)) }).collect();
        // Along each other, and all at one height.
        segs.extend([((0, 500), (40000, 500)), ((100, 500), (30000, 500)), ((200, 500), (200, 39000)), ((200, 700), (200, 900))]);
        let out = arrange(segs.clone());
        assert!(out.len() > segs.len());
        for (i, &(a, b)) in out.iter().enumerate() {
            for &(c, d) in &out[i + 1..] {
                let side = |p: Grid, q: Grid, r: Grid| ((q.0 - p.0) * (r.1 - p.1) - (q.1 - p.1) * (r.0 - p.0)).signum();
                assert!(side(a, b, c) * side(a, b, d) >= 0 || side(c, d, a) * side(c, d, b) >= 0, "{a:?} {b:?} crosses {c:?} {d:?}");
            }
        }
    }

    #[test]
    fn slanted_traces_hold_together() {
        let mut bad = vec![];
        let st = json!([{"copper":"top"},{"er":4.3,"h":0.8},{"copper":"gnd","plane":true}]);
        let mut cases = vec![
            (json!([{"layer":"top","path":[[0,0],[-5,5]],"width":2},{"layer":"top","path":[[-4.01,4.01],[-14,14]],"width":2.5}]), [-14.0, 14.0]),
            (json!([{"layer":"top","path":[[0,0],[-7.64,7.64]],"width":2},{"layer":"top","path":[[-6.65,6.65],[-14,14]],"width":1.5}]), [-14.0, 14.0]),
            (json!([{"layer":"top","path":[[0,0],[17.32,10]],"width":2}]), [17.32, 10.0]),
        ];
        let mut seed = 1u64;
        let mut rnd = |lo: f64, hi: f64| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((lo + (hi - lo) * (seed >> 33) as f64 / (1u64 << 31) as f64) * 100.0).round() / 100.0
        };
        for k in 0..400 {
            let (a, len) = (if k % 2 == 0 { 45.0 } else { rnd(0.0, 360.0) } * std::f64::consts::PI / 180.0, 20.0);
            let at = |t: f64| [(t * a.cos() * 100.0).round() / 100.0, (t * a.sin() * 100.0).round() / 100.0];
            let (m, o) = (rnd(5.0, 15.0), rnd(0.0, 1.5));
            cases.push((json!([{"layer":"top","path":[[0,0],at(m)],"width":rnd(0.3, 3.0)},{"layer":"top","path":[at(m - o),at(len)],"width":rnd(0.3, 3.0)}]), at(len)));
        }
        for (copper, end) in cases {
            let d = Design::parse(&json!({"stackup":st,"copper":copper,"ports":[{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":end,"layer":"top","ref":"gnd"}]})).unwrap();
            for hmax in [0.9, 1.5, 2.6, 4.4] {
                for (strip, thrift) in [(0.15, false), (0.15, true), (0.0, false)] {
                    let set = Settings { hmax, wave: 24.0 * hmax, strip, barrel: 4, thrift };
                    match build(&d, &regions(&d)[0], &set, &[]) {
                        Err(e) => bad.push(format!("{copper} {hmax} {strip} {thrift}: {e}")),
                        Ok(m) => {
                            let parts = m.pieces();
                            if parts != 1 {
                                bad.push(format!("{copper} {hmax} {strip} {thrift}: in {parts} pieces"));
                            }
                            let thin = m.cells.iter().filter(|c| c.shape != Shape::Wall).map(|c| { let l = (0..3).map(|i| dist([c.v[i][0], c.v[i][1]], [c.v[i + 1][0], c.v[i + 1][1]])).fold(0.0, f64::max); 2.0 * c.area / l }).fold(f64::MAX, f64::min);
                            if thin < 0.2 * FLAT {
                                bad.push(format!("{copper} {hmax} {strip} {thrift}: a cell only {thin:.6} high"));
                            }
                        }
                    }
                }
            }
        }
        bad.iter().take(12).for_each(|b| println!("{b}"));
        assert!(bad.is_empty(), "{} bad", bad.len());
    }

    pub fn stats(name: &str, hmax: f64, thrift: bool) -> Mesh {
        let d = Design::parse(&crate::design::read(&format!("tests/boards/{name}/design.json")).unwrap()).unwrap();
        let set = Settings { hmax, wave: 18.0 * hmax, strip: 0.15, barrel: 4, thrift };
        let mut last = Mesh::default();
        for r in regions(&d) {
            let t = std::time::Instant::now();
            match build(&d, &r, &set, &[]) {
                Ok(m) => {
                    let c = |s: Shape| m.cells.iter().filter(|c| c.shape == s).count();
                    let thin = m.cells.iter().flat_map(|c| (0..3).map(move |i| (c, dist([c.v[i][0], c.v[i][1]], [c.v[i + 1][0], c.v[i + 1][1]]) + (c.v[i][2] - c.v[i + 1][2]).abs()))).filter(|x| x.1 > 0.0).min_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
                    println!("  shortest edge {:.4} at {:.3?}", thin.1, thin.0.center);
                    println!("{name}: {} unknowns, {} rect {} tri {} wall, ports {:?} parts {:?}, {:?}", m.bases.len(), c(Shape::Rect), c(Shape::Tri), c(Shape::Wall),
                        m.ports.iter().map(Vec::len).collect::<Vec<_>>(), m.parts.iter().map(Vec::len).collect::<Vec<_>>(), t.elapsed());
                    last = m;
                }
                Err(e) => println!("{name}: {e}"),
            }
        }
        last
    }

    #[test]
    fn corpus_meshes() {
        for (b, h) in [("line50", 3.4), ("usb_pair", 3.0), ("cpwg_fence", 1.4), ("stub_notch", 3.4), ("hairpin", 3.4), ("branchline", 3.0), ("patch", 1.4), ("ifa", 2.48), ("iot_module", 1.32), ("subghz_radio", 2.62), ("gnss_frontend", 2.09), ("digital4", 3.18), ("array2x2", 1.6)] {
            stats(b, h, ["iot_module", "subghz_radio", "gnss_frontend", "digital4"].contains(&b));
        }
    }

    /// A stub that ends in a via is a circuit element, however fine the mesh and whatever its net is
    /// called. It once counted as ground on fine meshes, with 11% more inductance.
    #[test]
    fn grounded_stubs_are_no_ground() {
        for net in ["GND", "RF"] {
            let d = Design::parse(&json!({
                "stackup": [{"copper":"top"},{"er":4.2,"h":0.2},{"copper":"gnd","plane":true}],
                "copper": [{"layer":"top","net":net,"path":[[0,0],[8,0]],"width":0.4},{"layer":"top","net":net,"path":[[0,0.8],[8,0.8]],"width":0.4},{"layer":"top","net":net,"path":[[8,0],[8,0.8]],"width":0.4}],
                "vias": [{"at":[8,0],"drill":0.3,"net":"GND","tie":true}],
                "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"}]})).unwrap();
            for hmax in [3.0, 1.0, 0.3, 0.2] {
                let m = build(&d, &regions(&d)[0], &Settings { hmax, wave: 70.0, strip: 0.1, barrel: 8, thrift: false }, &[]).unwrap();
                // Both sides of both arms have cells that know of the thickness, all the way along.
                for y in [-0.2, 0.2, 0.6, 1.0] {
                    let long: f64 = m.cells.iter().filter(|c| c.rise > 0.0 && (c.center[1] - y).abs() < 0.06).map(|c| c.v.iter().map(|v| v[0]).fold(f64::MIN, f64::max) - c.v.iter().map(|v| v[0]).fold(f64::MAX, f64::min)).sum();
                    assert!(long > 6.5, "{net} {hmax} {y}: {long}");
                }
            }
        }
    }

    /// All resonators of an interdigital filter are circuit elements, those in the middle too, at any
    /// band and whatever their net. Coarse edges there moved a wideband filter by 3% with the band, and
    /// openEMS disagreed. A guard ring that merely passes by stays ground.
    #[test]
    fn every_grounded_resonator_counts() {
        for net in [Some("GND"), Some("RF"), None] {
            for wave in [40.0, 18.0, 8.0] {
                let mut copper = vec![json!({"layer":"top","path":[[-2.5,2],[0,2]],"width":1.1}), json!({"layer":"top","path":[[4.8,2],[7.3,2]],"width":1.1}), json!({"layer":"top","net":"GND","path":[[-2,9],[7,9]],"width":1.0})];
                copper.extend((0..5).map(|i| json!({"layer":"top","net":net,"rect":[1.0 * i as f64, if i % 2 == 0 { -0.3 } else { 0.0 }, 1.0 * i as f64 + 0.8, if i % 2 == 0 { 6.0 } else { 6.3 }]})));
                copper.iter_mut().filter(|c| c["net"].is_null()).for_each(|c| { c.as_object_mut().unwrap().remove("net"); });
                let mut vias: Vec<serde_json::Value> = (0..5).map(|i| json!({"at":[1.0 * i as f64 + 0.4, if i % 2 == 0 { 0.0 } else { 6.0 }],"drill":0.3,"net":"GND","tie":true})).collect();
                vias.extend([json!({"at":[-1.5,9],"drill":0.3,"net":"GND"}), json!({"at":[6.5,9],"drill":0.3,"net":"GND"})]);
                let d = Design::parse(&json!({"stackup": [{"copper":"top"},{"er":3.66,"h":0.508},{"copper":"gnd","plane":true}], "copper": copper, "vias": vias,
                    "ports": [{"id":1,"at":[-2.5,2],"layer":"top","ref":"gnd"},{"id":2,"at":[7.3,2],"layer":"top","ref":"gnd"}]})).unwrap();
                let m = build(&d, &regions(&d)[0], &Settings { hmax: wave / 24.0, wave, strip: 0.1, barrel: 8, thrift: false }, &[]).unwrap();
                let fine = |on: &dyn Fn(&Cell) -> bool, k: usize| m.cells.iter().filter(|c| c.rise > 0.0 && on(c)).map(|c| c.v.iter().map(|v| v[k]).fold(f64::MIN, f64::max) - c.v.iter().map(|v| v[k]).fold(f64::MAX, f64::min)).sum::<f64>();
                for i in 0..5 {
                    for x in [i as f64, i as f64 + 0.8] {
                        let long = fine(&|c| (c.center[0] - x).abs() < 0.09 && c.center[1] < 7.0, 1);
                        assert!(long > 4.0, "{net:?} {wave} {x}: {long}");
                    }
                }
                assert_eq!(fine(&|c| c.center[1] > 8.0, 0), 0.0, "{net:?} {wave}");
            }
        }
    }

    /// Stitched ground on a board without a solid plane is still ground.
    #[test]
    fn stitched_ground_needs_no_plane() {
        let d = Design::parse(&json!({
            "stackup": [{"copper":"top"},{"er":4.2,"h":0.5},{"copper":"bot"}],
            "copper": [{"layer":"top","net":"RF","path":[[0,0],[20,0]],"width":0.9},{"layer":"bot","net":"GND","rect":[-2,-8,22,24]},{"layer":"top","net":"GND","rect":[0,6,20,23]}],
            "vias": [{"at":[1,7],"drill":0.3,"net":"GND"},{"at":[19,7],"drill":0.3,"net":"GND"},{"at":[10,22],"drill":0.3,"net":"GND"}],
            "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"bot"},{"id":2,"at":[20,0],"layer":"top","ref":"bot"}]})).unwrap();
        let m = build(&d, &regions(&d)[0], &Settings { hmax: 2.0, wave: 48.0, strip: 0.1, barrel: 8, thrift: false }, &[]).unwrap();
        let fine = |on: &dyn Fn(f64) -> bool| m.cells.iter().filter(|c| c.layer == 0 && c.rise > 0.0 && on(c.center[1])).count();
        assert!(fine(&|y| y.abs() < 1.0) > 20);
        assert_eq!(fine(&|y| y > 5.0), 0);
    }

    /// What a mesh joins or parts that the drawing does not. Copper counts as drawn: ports and parts
    /// bridge gaps, but their own current does not make one piece of two.
    fn faults(d: &Design, r: &Region, m: &Mesh) -> Vec<String> {
        let mut bad = vec![];
        let own: std::collections::HashSet<usize> = m.ports.iter().chain(&m.parts).flatten().copied().collect();
        let group = |walls: bool| {
            let mut up: Vec<usize> = (0..m.cells.len()).collect();
            for (_, b) in m.bases.iter().enumerate().filter(|(i, _)| !own.contains(i)) {
                let Some(o) = &b.b else { continue };
                if walls || [b.a.cell, o.cell].iter().all(|c| m.cells[*c].shape != Shape::Wall) {
                    let (x, y) = (root(&mut up, b.a.cell), root(&mut up, o.cell));
                    up[x] = y;
                }
            }
            (0..up.len()).map(|i| root(&mut up, i)).collect::<Vec<_>>()
        };
        let (flat, all) = (group(false), group(true));
        for &(layer, _) in &r.sheets {
            let loops = outline(&d.layer_ops(layer), &[]).unwrap();
            let size = |l: &[P2]| 0.5 * (0..l.len()).map(|i| cross(l[i], l[(i + 1) % l.len()])).sum::<f64>();
            // The smallest outline around a point says which piece it is on.
            let on = |p: P2| (0..loops.len()).filter(|i| inside(&loops[*i], p)).min_by(|a, b| size(&loops[*a]).abs().total_cmp(&size(&loops[*b]).abs())).filter(|i| size(&loops[*i]) > 0.0);
            // A hole splits no copper, so go on to the outline around the hole for those just inside it.
            let mut of: HashMap<usize, (usize, P2)> = HashMap::new();
            let mut has: HashMap<usize, (usize, P2)> = HashMap::new();
            for (i, c) in m.cells.iter().enumerate().filter(|(_, c)| c.layer == layer) {
                let p = [c.center[0], c.center[1]];
                let Some(k) = on(p) else { continue };
                let e = of.entry(flat[i]).or_insert((k, p));
                if e.0 != k {
                    bad.push(format!("copper at {:.3?} and {p:.3?} is joined on layer {layer}", e.1));
                    break;
                }
                let e = has.entry(k).or_insert((all[i], p));
                if e.0 != all[i] {
                    bad.push(format!("copper at {:.3?} and {p:.3?} is apart on layer {layer}", e.1));
                    break;
                }
            }
        }
        for (k, p) in d.ports.iter().enumerate().filter(|(k, p)| r.sheets.iter().any(|s| s.0 == p.layer) && m.ports[*k].is_empty()) {
            bad.push(format!("port {} is open ({k})", p.id));
        }
        bad
    }

    /// Every way copper was once joined, parted or refused that the drawing did not ask for, as the
    /// smallest layout that showed it. Lengths in mm.
    fn once_wrong() -> Vec<(&'static str, serde_json::Value)> {
        let on = |t: f64, er: f64, h: f64, ghz: f64, rest: serde_json::Value| {
            let mut d = json!({"stackup": [{"copper": "top", "t": t}, {"er": er, "h": h}, {"copper": "gnd", "plane": true}], "ports": [{"id": 1, "at": [0, 0], "layer": "top", "ref": "gnd"}],
                "sweep": {"from_ghz": 1, "to_ghz": ghz}});
            d.as_object_mut().unwrap().extend(rest.as_object().unwrap().clone());
            d
        };
        let line = |to: f64, w: f64| json!({"layer": "top", "net": "RF", "path": [[0, 0], [to, 0]], "width": w});
        let pour = |clear: f64, to: f64| json!({"layer": "top", "net": "GND", "pour": true, "clear": clear, "rect": [0, -4, to, 4]});
        // Thick copper on both sides of a narrow gap once met in the middle.
        let slant = |x: f64| [x * 0.9, x * 0.436];
        vec![
            ("thick lips", on(0.07, 3.0, 0.2, 6.0, json!({"copper": [{"layer": "top", "net": "RF", "path": [[0, 0], slant(4.0)], "width": 0.5}, {"layer": "top", "net": "B", "path": [slant(4.05), slant(8.0)], "width": 0.5}]}))),
            // A pour cut out just as wide as the pads touched the bridge under the part, on both sides.
            ("pads as wide as the hole", on(0.035, 4.3, 0.2, 6.0, json!({"copper": [{"layer": "top", "net": "GND", "pour": true, "clear": 0.2, "rect": [0.3, -4, 7.7, 4]}, {"layer": "top", "net": "RF", "path": [[0, 0], [3.6, 0]], "width": 1.2}, {"layer": "top", "net": "B", "path": [[4.4, 0], [8, 0]], "width": 1.2}, {"layer": "top", "cut": true, "rect": [3.6, -0.6, 4.4, 0.6]}],
                "parts": [{"name": "P", "layer": "top", "from": [3.6, 0], "to": [4.4, 0], "r": 50}]}))),
            // Flat triangles at the slanted pads were taken for gaps, and the part led nowhere.
            ("slanted pads", on(0.07, 10.2, 0.1, 10.0, json!({"copper": [{"layer": "top", "net": "RF", "path": [[0, 0], [3.278072, 1.438973]], "width": 0.1}, {"layer": "top", "net": "RF", "poly": [[3.023471, 1.272606], [3.298169, 1.39319], [2.983276, 1.364172]]},
                {"layer": "top", "net": "B", "path": [[3.369638, 1.479168], [6.64771, 2.918141]], "width": 0.1}], "parts": [{"name": "P", "layer": "top", "from": [3.278072, 1.438973], "to": [3.369638, 1.479168], "r": 0}]}))),
            ("part beside other copper", on(0.035, 3.66, 0.1, 6.0, json!({"copper": [line(4.95, 0.22), {"layer": "top", "net": "B", "path": [[5.05, 0], [10, 0]], "width": 0.22}, {"layer": "top", "net": "GND", "rect": [0.79, 0.16, 1.39, 1.36]}],
                "parts": [{"name": "P", "layer": "top", "from": [4.95, 0], "to": [5.05, 0], "r": 25}]}))),
            // A bridge wider than the gap that is left of the trace below it joined both sides through that trace.
            ("trace with a gap below a part", on(0.035, 4.5, 0.93, 3.0, json!({"copper": [{"layer": "top", "net": "RF", "path": [[0, 0], [9.1, 0]], "width": 1.75}, {"layer": "top", "net": "B", "path": [[10.9, 0], [20, 0]], "width": 1.75},
                {"layer": "top", "net": "X", "path": [[10, -5], [10, -0.22]], "width": 0.2}, {"layer": "top", "net": "X", "path": [[10, 0.22], [10, 5]], "width": 0.2}], "parts": [{"name": "P", "layer": "top", "from": [9.1, 0], "to": [10.9, 0], "r": 100}]}))),
            // A trace that leaves its pad below the part, past the middle of the gap, had copper on both sides of it.
            ("own trace below a part", on(0.035, 4.5, 0.93, 3.0, json!({"copper": [{"layer": "top", "net": "RF", "path": [[0, 0], [9.1, 0]], "width": 1.75}, {"layer": "top", "net": "B", "rect": [10.9, -0.875, 12, 0.875]}, {"layer": "top", "net": "B", "path": [[11.4, 0], [9.9, 0], [9.9, 5]], "width": 0.3}],
                "parts": [{"name": "P", "layer": "top", "from": [9.1, 0], "to": [10.9, 0.5], "r": 100}]}))),
            ("trace that turns back in a pour", on(0.035, 4.5, 0.93, 3.0, json!({"copper": [{"layer": "top", "net": "GND", "pour": true, "clear": 0.2, "rect": [0.5, -7, 28, 7]}, {"layer": "top", "net": "RF", "path": [[0, 0], [14, 0], [11, 0], [11, 3.5], [20, 3.5]], "width": 0.3}]}))),
            ("spike in a pour", on(0.07, 2.2, 0.2, 10.0, json!({"copper": [{"layer": "top", "net": "RF", "poly": [[8.55, -0.01], [7.11, -0.6], [8.34, -1.55]]}, pour(0.06, 10.33)]}))),
            ("spike by a line in a pour", on(0.035, 3.0, 0.254, 3.0, json!({"copper": [line(10.98, 0.64), {"layer": "top", "net": "B", "poly": [[5.02, 1.2], [6.03, 0.43], [6.8, 1.44]]}, pour(0.05, 10.98)]}))),
            ("round pad in a pour", on(0.07, 2.2, 0.1, 10.0, json!({"copper": [{"layer": "top", "net": "B", "circle": [5.91, 2.65, 0.3]}, pour(0.12, 9.0)]}))),
            ("round pad by a trace in a pour", on(0.07, 10.2, 1.6, 10.0, json!({"copper": [{"layer": "top", "net": "RF", "path": [[6.82, 1.1], [9.47, 1.1]], "width": 0.29}, {"layer": "top", "net": "RF", "circle": [6.29, 0.61, 0.77]}, pour(0.05, 11.52)]}))),
            ("narrow mouth", on(0.035, 3.66, 1.6, 10.0, json!({"copper": [{"layer": "top", "net": "RF", "path": [[7.18, 0.67], [8.7074, 2.1974]], "width": 0.28}, pour(0.3, 9.23)]}))),
            ("legs shorter than the trace is wide", on(0.035, 4.4, 0.2, 3.0, json!({"copper": [{"layer": "top", "net": "RF", "path": [[4.4, 3.5], [4.4, 3.3], [4.3, 3.3], [1.7, 0.6]], "width": 0.6}, pour(0.1, 9.0)]}))),
            ("corners that touch", on(0.018, 6.15, 0.508, 3.0, json!({"copper": [{"layer": "top", "net": "RF", "rect": [0, -1, 4, 1]}, {"layer": "top", "net": "RF", "poly": [[4, 1], [8, 2], [7, 3]]}]}))),
            ("corner on an edge", on(0.035, 3.66, 0.508, 10.0, json!({"copper": [line(11.54, 1.12), {"layer": "top", "net": "RF", "poly": [[7.78, -0.56], [8.29, -2.03], [8.46, -1.15]]}]}))),
            ("gap of 1 um", on(0.035, 3.0, 0.2, 6.0, json!({"copper": [line(8.0, 0.5), {"layer": "top", "net": "B", "rect": [2, 0.251, 6, 1]}]}))),
            // Where the clearances of vias just touch, a neck is left that is less than one point wide.
            ("clearances that touch", on(0.07, 10.2, 0.508, 3.0, json!({"copper": [pour(0.127, 9.75)],
                "vias": [{"at": [5.51, 1.167], "drill": 0.2, "pad": 0.45, "net": "A"}, {"at": [6.0005, 2.466], "drill": 0.2, "pad": 0.45, "net": "B"}, {"at": [5.1401, 0.5669], "drill": 0.2, "pad": 0.45, "net": "C"}, {"at": [6.0993, 3.163], "drill": 0.2, "pad": 0.45, "net": "D"}]}))),
            ("neck between clearances", on(0.07, 10.2, 0.2, 10.0, json!({"copper": [pour(0.127, 7.4)],
                "vias": [{"at": [4.75, -0.547], "drill": 0.2, "pad": 0.45, "net": "A"}, {"at": [4.0789, -0.7461], "drill": 0.2, "pad": 0.45, "net": "B"}, {"at": [4.1474, -1.4458], "drill": 0.2, "pad": 0.45, "net": "C"}, {"at": [4.6394, -1.222], "drill": 0.2, "pad": 0.45, "net": "D"}]}))),
            ("port level with its ground", json!({"stackup": [{"copper": "top", "t": 0.035}, {"er": 10.2, "h": 1.6}, {"copper": "bot"}], "copper": [{"layer": "top", "net": "RF", "path": [[0, 0], [8, 0]], "width": 1}, {"layer": "bot", "net": "GND", "rect": [0, -2, 10, 2]}],
                "ports": [{"id": 1, "at": [0, 0], "layer": "top", "ref": "bot"}], "sweep": {"from_ghz": 1, "to_ghz": 10}})),
            ("slanted port in one layer", json!({"stackup": [{"copper": "top", "t": 0.035}, {"er": 3.0, "h": 0.8}, {"copper": "bot"}], "copper": [{"layer": "top", "net": "RF", "path": [[0, 0], [7.3253, 3.2157]], "width": 0.9}, {"layer": "top", "net": "GND", "path": [[-0.6833, 1.5566], [6.642, 4.7723]], "width": 2.3}],
                "ports": [{"id": 1, "at": [0.2768, 0.6130], "layer": "top", "to": [0.2366, 0.7046]}], "sweep": {"from_ghz": 1, "to_ghz": 10}})),
        ]
    }

    #[test]
    fn copper_joins_as_drawn() {
        let mut bad = vec![];
        for (name, d) in once_wrong() {
            let d = Design::parse(&d).unwrap();
            assert_eq!(d.problems().0, Vec::<String>::new(), "{name}");
            let all = at_every_size(&d);
            if let Some(e) = all.first() {
                bad.push(format!("{name}: {} times, {e}", all.len()));
            }
        }
        assert!(bad.is_empty(), "{}", bad.join("\n"));
    }

    /// The bridge under a part once came out 2 um narrower than its trace, where the gap is about half as
    /// long as the trace is wide. The mesh evened that out past the ends of the cut, and closed copper
    /// around a resistor, which then acted as a short whatever its value.
    #[test]
    fn a_part_is_no_short_at_any_width() {
        for k in 0..60 {
            let (gap, w) = (0.5255, 0.8 + 0.01 * k as f64 + 0.0005);
            let d = Design::parse(&json!({"stackup": [{"copper": "top", "t": 0.035}, {"er": 3.66, "h": 0.508}, {"copper": "gnd", "plane": true}],
                "copper": [{"layer": "top", "net": "A", "path": [[-8, 0], [-gap / 2.0, 0]], "width": w}, {"layer": "top", "net": "B", "path": [[gap / 2.0, 0], [8, 0]], "width": w},
                    {"layer": "top", "net": "GND", "rect": [-1.26, w / 2.0 + gap, -0.31, w / 2.0 + gap + 1.1]}],
                "parts": [{"name": "RS", "layer": "top", "from": [-gap / 2.0, 0], "to": [gap / 2.0, 0], "r": 37}, {"name": "RP", "layer": "top", "from": [-0.6, w / 2.0], "to": [-0.6, w / 2.0 + gap], "r": 300}],
                "ports": [{"id": 1, "at": [-8, 0], "layer": "top", "ref": "gnd"}, {"id": 2, "at": [8, 0], "layer": "top", "ref": "gnd"}], "sweep": {"from_ghz": 1.9, "to_ghz": 4.2}})).unwrap();
            let bad = at_every_size(&d);
            assert!(bad.is_empty(), "{w}: {}", bad.join("\n"));
        }
    }

    /// The current crosses the gap of a part once. A flat triangle on the middle of the bridge put two edges in
    /// series there, and 100 ohm counted as 400.
    #[test]
    fn a_part_counts_once() {
        let d = Design::parse(&json!({"stackup": [{"copper": "top", "t": 0.035}, {"er": 4.5, "h": 0.93}, {"copper": "bottom", "plane": true, "net": "GND"}],
            "copper": [{"layer": "top", "net": "GND", "pour": true, "clear": 0.2, "poly": [[27.8, 11.7422], [27.8, 0], [0.2, 0], [0.2, 11.7422]]},
                {"layer": "top", "net": "A", "path": [[13.5583, 4.4121], [13.5583, 7.2665], [7.4, 7.2665], [3, 4.522]], "width": 0.2}, {"layer": "top", "net": "Z", "path": [[14.4417, 4.9221], [15.3972, 5.8776], [25, 7.2422]], "width": 0.2},
                {"layer": "top", "net": "A", "poly": [[13.1645, 4.5543], [13.6322, 4.8243], [13.9522, 4.27], [13.4845, 4]]}, {"layer": "top", "net": "Z", "poly": [[14.0478, 5.0643], [14.5155, 5.3343], [14.8355, 4.78], [14.3678, 4.51]]}],
            "parts": [{"name": "R1", "layer": "top", "from": [13.8042, 4.5263], "to": [14.2078, 4.7871], "r": 100}],
            "ports": [{"id": 1, "at": [25, 7.2422], "layer": "top", "ref": "bottom"}], "sweep": {"from_ghz": 0.1, "to_ghz": 1}})).unwrap();
        let wave = 299.79 / 4.5f64.sqrt();
        for cells in [0.2, 0.5, 1.0, 2.0, 4.0, 10.0, 18.0, 24.0, 39.0, 60.0] {
            for thrift in [false, true] {
                let m = build(&d, &regions(&d)[0], &Settings { hmax: wave / cells, wave, strip: 0.15, barrel: 4, thrift }, &[]).unwrap();
                let edges: Vec<Vec<P2>> = m.parts[0].iter().map(|b| {
                    let (x, y) = (&m.cells[m.bases[*b].a.cell].v, &m.cells[m.bases[*b].b.as_ref().unwrap().cell].v);
                    x.iter().filter(|q| y.contains(q)).map(|q| [q[0], q[1]]).collect()
                }).collect();
                let at = |q: P2| dot(sub(q, [14.006, 4.6567]), [-0.5427, 0.8399]);
                let (lo, hi) = edges.iter().flatten().fold((f64::MAX, f64::MIN), |r, q| (r.0.min(at(*q)), r.1.max(at(*q))));
                let sum: f64 = edges.iter().map(|e| (at(e[0]) - at(e[1])).abs()).sum();
                assert!(hi > lo && sum < 1.001 * (hi - lo), "at {cells} {thrift}: {edges:?}");
            }
        }
    }

    /// The same for ends that are a few micrometres off the edge or its middle, as rounded coordinates are, and
    /// for parts at a slant or with a trace of their own in the gap: the mesh is in two pieces but for the part,
    /// and each edge of the part joins them the same way round.
    #[test]
    fn a_part_sits_between_two_sides() {
        let line = |net: &str, x0: f64, x1: f64, y: f64, w: f64| json!({"layer": "top", "net": net, "path": [[x0, y], [x1, y]], "width": w});
        let pair = |w: f64, g: f64, y: f64| vec![line("A", -5.0, -g / 2.0, 0.0, w), line("B", g / 2.0, 5.0, y, w)];
        let with = |mut c: Vec<serde_json::Value>, more: serde_json::Value| { c.push(more); c };
        let cases = [
            ("end 2.5 um inside", pair(1.5, 1.0, 0.0), [-0.4975, 0.0], [0.5, 0.0]),
            ("1 um off the middle", pair(1.5, 1.0, 0.0), [-0.5, 0.001], [0.5, 0.001]),
            ("3 um off both ways", pair(0.3, 0.3, 0.0), [-0.153, 0.003], [0.147, -0.002]),
            ("spur at the end", pair(0.5, 0.15, 0.01), [-0.075, -0.04], [0.075, 0.15]),
            ("steep slant", pair(1.5, 0.3, 0.0), [-0.15, -0.4], [0.15, 0.3]),
            ("gap of 50 um", pair(1.0, 0.05, 0.0), [-0.025, 0.05], [0.025, -0.04]),
            ("trace close to the part", with(pair(1.5, 2.0, 0.0), json!({"layer": "top", "net": "B", "path": [[1.1, 0.2], [-0.3, 0.2], [-0.3, 2.0]], "width": 0.35})), [-1.0, 0.0], [1.0, 0.0]),
        ];
        for (what, copper, from, to) in cases {
            let d = Design::parse(&json!({"stackup": [{"copper": "top"}, {"er": 4.3, "h": 0.8}, {"copper": "gnd", "plane": true}], "copper": copper, "parts": [{"name": "R1", "layer": "top", "from": from, "to": to, "r": 100}],
                "ports": [{"id": 1, "at": [-5, 0], "layer": "top", "ref": "gnd"}, {"id": 2, "at": [5, if what.starts_with("spur") { 0.01 } else { 0.0 }], "layer": "top", "ref": "gnd"}], "sweep": {"from_ghz": 0.1, "to_ghz": 1}})).unwrap();
            let wave = 299.79 / 4.3f64.sqrt();
            for cells in [0.5, 1.0, 2.0, 5.0, 18.0, 24.0, 60.0, 180.0] {
                let m = build(&d, &regions(&d)[0], &Settings { hmax: wave / cells, wave, strip: 0.15, barrel: 4, thrift: false }, &[]).unwrap_or_else(|e| panic!("{what} at {cells}: {e}"));
                let mut up: Vec<usize> = (0..m.cells.len()).collect();
                for (_, b) in m.bases.iter().enumerate().filter(|(i, _)| !m.parts[0].contains(i)) {
                    if let Some(o) = &b.b {
                        let (x, y) = (root(&mut up, b.a.cell), root(&mut up, o.cell));
                        up[x] = y;
                    }
                }
                let sides: std::collections::HashSet<(usize, usize)> = m.parts[0].iter().map(|b| (root(&mut up, m.bases[*b].a.cell), root(&mut up, m.bases[*b].b.unwrap().cell))).collect();
                assert!(sides.len() == 1 && sides.iter().all(|s| s.0 != s.1), "{what} at {cells}: {sides:?}");
            }
        }
    }

    /// Where both ends are on one piece, a trace that reaches into the gap belongs to the end it comes from.
    /// Cut on its other side, it was a short across the part.
    #[test]
    fn a_part_within_a_loop_is_not_shorted() {
        let mut copper = vec![json!({"layer": "top", "net": "A", "rect": [-1.5, -0.7, -0.5, 0.7]}), json!({"layer": "top", "net": "A", "rect": [0.5, -0.7, 1.5, 0.7]}), json!({"layer": "top", "net": "A", "path": [[-1.3, 0], [-1.3, 9], [1.3, 9], [1.3, 0]], "width": 0.3})];
        let cut = |copper: &[serde_json::Value]| {
            let d = Design::parse(&json!({"stackup": [{"copper": "top"}, {"er": 4.3, "h": 0.8}, {"copper": "gnd", "plane": true}], "copper": copper, "parts": [{"name": "R1", "layer": "top", "from": [-0.5, 0], "to": [0.5, 0], "r": 100}],
                "ports": [{"id": 1, "at": [-1.5, 0], "layer": "top", "ref": "gnd"}]})).unwrap();
            bridge(&d, &mut Drawn::new(), 0, d.parts[0].from, d.parts[0].to, f64::INFINITY).unwrap().1.map(|p| p[0])
        };
        assert_eq!(cut(&copper), [0.0; 2]);
        copper.push(json!({"layer": "top", "net": "A", "path": [[1, 0.2], [-0.1, 0.2], [-0.1, -1.7]], "width": 0.15}));
        assert!(cut(&copper).iter().all(|x| (-0.45..-0.2).contains(x)), "{:?}", cut(&copper));
    }

    /// A pour keeps off the inner corner of a bend, also where that reaches past a last leg shorter than it.
    #[test]
    fn pours_keep_off_short_legs() {
        for leg in [0.1, 0.2, 0.3, 0.45, 0.6, 1.0] {
            let d = Design::parse(&json!({"stackup": [{"copper": "top"}, {"er": 4.3, "h": 0.8}, {"copper": "gnd", "plane": true}], "copper": [{"layer": "top", "net": "GND", "pour": true, "clear": 0.15, "rect": [-7, -4, 4, 4]}, {"layer": "top", "net": "RF", "path": [[-6, 0], [0, 0], [0, leg]], "width": 1}],
                "ports": [{"id": 1, "at": [-6, 0], "layer": "top", "ref": "gnd"}]})).unwrap();
            assert_eq!(outline(&d.layer_ops(0), &[]).unwrap().len(), 3, "leg of {leg}");
        }
    }

    /// Each step of signoff must be a finer mesh for copper with teeth as well. It once got no points inside
    /// and the same cells along its sides, so 948 unknowns after 920 passed for converged with waves 1% slow.
    #[test]
    fn teeth_get_finer_at_each_step() {
        let line = |y: f64, up: f64| {
            let mut l: Vec<P2> = (0..17).map(|i| [0.541 * i as f64, y + if i % 2 == 0 { 0.0 } else { 0.765 }]).collect();
            l.extend([[8.656, y + 1.46 * up], [0.0, y + 1.46 * up]]);
            l
        };
        let d = Design::parse(&json!({"stackup": [{"copper": "top", "t": 0.035}, {"er": 3.66, "h": 0.508}, {"copper": "gnd", "plane": true}],
            "copper": [{"layer": "top", "net": "A", "poly": line(0.0, -0.5)}, {"layer": "top", "net": "B", "poly": line(0.55, 1.0)}],
            "ports": [{"id": 1, "at": [0, -0.36], "layer": "top", "ref": "gnd"}, {"id": 2, "at": [0, 1.3], "layer": "top", "ref": "gnd"}], "sweep": {"from_ghz": 2, "to_ghz": 4}})).unwrap();
        let size = |by: f64| build(&d, &regions(&d)[0], &Settings { hmax: 41.0 / SIGNOFF / by, wave: 41.0, strip: 0.08, barrel: 8, thrift: false }, &[]).unwrap().bases.len();
        let n = [1.0, 1.4, 2.0].map(size);
        assert!(n[1] as f64 > 1.25 * n[0] as f64 && n[2] as f64 > 1.25 * n[1] as f64, "{n:?}");
    }

    /// Copper acts wider than drawn, more so across a gap. A needle or a tiny flat at the bottom of each
    /// notch once held back the whole sides next to it, and a coupler lost 1.7 dB.
    #[test]
    fn a_needle_holds_no_edge_back() {
        let area = |wide: f64, high: f64| {
            let saw = |up: f64| {
                let mut l: Vec<P2> = vec![];
                for i in 0..13 {
                    let deep = (i % 2 == 0) == (up > 0.0);
                    let (x, y) = (0.541 * i as f64, if i % 2 == 0 { 0.0 } else { 0.765 } + if up > 0.0 { 0.0 } else { 0.55 });
                    if deep && i % 12 > 0 {
                        l.extend([[x - wide / 2.0, y], [x, y + up * high], [x + wide / 2.0, y]]);
                    } else {
                        l.push([x, y]);
                    }
                }
                l.extend([6.492, 0.0].map(|x| [x, if up > 0.0 { -0.75 } else { 2.1 }]));
                l
            };
            let d = Design::parse(&json!({"stackup": [{"copper": "top", "t": 0.035}, {"er": 3.66, "h": 0.508}, {"copper": "gnd", "plane": true}],
                "copper": [{"layer": "top", "net": "A", "poly": saw(1.0)}, {"layer": "top", "net": "B", "poly": saw(-1.0)}],
                "ports": [{"id": 1, "at": [0, -0.5], "layer": "top", "ref": "gnd"}, {"id": 2, "at": [0, 1.3], "layer": "top", "ref": "gnd"}], "sweep": {"from_ghz": 2, "to_ghz": 4}})).unwrap();
            let r = &regions(&d)[0];
            let m = build(&d, r, &Settings { hmax: 1.5, wave: 40.0, strip: 0.15, barrel: 4, thrift: false }, &[]).unwrap();
            m.cells.iter().filter(|c| c.layer == 0).map(|c| c.area).sum::<f64>()
        };
        let plain = area(0.0, 0.0);
        for (w, h) in [(0.0007, 0.004), (0.002, 0.01), (0.005, 0.01), (0.01, 0.03), (0.01, 0.0), (0.04, 0.0)] {
            let now = area(w, h);
            // What the drawing itself lost: a wider notch at the bottom, less the needle.
            let want = plain - 11.0 * 0.5 * w * (0.765 - h);
            assert!((now - want).abs() < 0.004 * plain, "{w} by {h} mm: {now} mm2, not {want}");
        }
    }

    /// A plane that nobody tied to ground lies under the whole line, but its edges are far away. It was
    /// once left out as too far, and the line got the impedance it has without it.
    #[test]
    fn floating_planes_count() {
        let d = Design::parse(&json!({"stackup": [{"copper": "top"}, {"er": 4.4, "h": 0.2}, {"copper": "low"}],
            "copper": [{"layer": "top", "net": "RF", "path": [[0, 0], [8, 0]], "width": 0.4}, {"layer": "top", "net": "GND", "rect": [0, 0.5, 8, 2]}, {"layer": "low", "net": "GND", "rect": [-4, -4, 12, 6]}],
            "ports": [{"id": 1, "at": [0.3, 0.2], "layer": "top", "to": [0.3, 0.5]}, {"id": 2, "at": [7.7, 0.2], "layer": "top", "to": [7.7, 0.5]}], "sweep": {"from_ghz": 1, "to_ghz": 6}})).unwrap();
        for thrift in [false, true] {
            for r in regions(&d) {
                let m = build(&d, &r, &Settings { hmax: 1.4, wave: 25.0, strip: 0.15, barrel: 4, thrift }, &[]).unwrap();
                assert_eq!(m.dropped, 0);
            }
        }
    }

    /// Where the drawing is at fault, say how.
    #[test]
    fn errors_name_the_fault() {
        let four = |copper: serde_json::Value, more: serde_json::Value| {
            let mut d = json!({"stackup": [{"copper": "top"}, {"er": 4.4, "h": 0.2}, {"copper": "in"}, {"er": 4.4, "h": 0.2}, {"copper": "low"}], "copper": copper, "ports": [{"id": 1, "at": [0, 0], "layer": "top", "ref": "low"}],
                "sweep": {"from_ghz": 1, "to_ghz": 6}});
            d.as_object_mut().unwrap().extend(more.as_object().unwrap().clone());
            Design::parse(&d).unwrap()
        };
        let (line, low) = (json!({"layer": "top", "net": "RF", "path": [[0, 0], [8, 0]], "width": 0.4}), json!({"layer": "low", "net": "GND", "rect": [-1, -2, 9, 2]}));
        for (d, want) in [
            (four(json!([line, low, {"layer": "in", "net": "GND", "rect": [-1, -2, 9, 2]}]), json!({})), "copper on in lies between it and its ref low"),
            (four(json!([line, {"layer": "low", "net": "GND", "rect": [-1, 0.05, 9, 2]}]), json!({})), "a port needs ground below its whole width"),
            (four(json!([line, low]), json!({"vias": [{"at": [4, 0], "drill": 0.00001, "pad": 0.4, "net": "RF"}]})), "is no hole"),
        ] {
            let all = at_every_size(&d);
            assert!(!all.is_empty() && all.iter().all(|e| e.contains(want)), "{want}: {all:?}");
        }
    }

    /// What is wrong with the mesh at any size of cell in use.
    fn at_every_size(d: &Design) -> Vec<String> {
        let er = d.stack.0.iter().map(|l| if let crate::stack::Layer::Diel { mat, .. } = l { mat.er } else { 1.0 }).fold(1.0, f64::max);
        let wave = 299.792458 / (d.sweep.unwrap().1 / 1e9) / er.sqrt();
        let mut bad = vec![];
        for (cells, strip, barrel) in [(0.2, 0.15, 4), (10.0, 0.15, 4), (18.0, 0.15, 4), (24.0, 0.15, 4), (28.0, 0.08, 8), (39.0, 0.057, 8)] {
            for thrift in [false, true] {
                for r in regions(d) {
                    bad.extend(match build(d, &r, &Settings { hmax: wave / cells, wave, strip, barrel, thrift }, &[]) {
                        Err(e) => vec![e],
                        // Large boards may lose small holes far from the ports, with what is in them.
                        Ok(_) if thrift => vec![],
                        Ok(m) => faults(d, &r, &m),
                    }.into_iter().map(|e| format!("at {cells} {thrift}: {e}")));
                }
            }
        }
        bad
    }

    /// Edges move outward a little, but never across a gap: not even to copper they are joined to
    /// elsewhere, here by a part.
    #[test]
    fn narrow_gaps_stay_open() {
        for gap in [0.02, 0.04, 0.06, 0.08] {
            for turn in [0.0, 0.2] {
                let d = Design::parse(&json!({
                    "stackup": [{"copper":"top"},{"er":4.4,"h":0.71},{"copper":"bot","plane":true}],
                    "copper": [{"layer":"top","path":[[0,0],[9.0 * turn, 9],[9.0 * turn, 10]],"width":0.6}, {"layer":"top","net":"GND","path":[[9.0 * turn, 10.4],[9.0 * turn, 14],[-4, 14],[-4, 5],[-3, 5]],"width":0.6},
                        {"layer":"top","net":"GND","rect":[-3.5, 3, 5.0 * turn - 0.75 - gap, 7]}, {"layer":"top","net":"GND","circle":[5.0 * turn - 0.6 - gap, 5, 0.3]}],
                    "vias": [{"at":[-3,6.5],"drill":0.3,"net":"GND","tie":true}],
                    "parts": [{"name":"R1","layer":"top","from":[9.0 * turn, 10],"to":[9.0 * turn, 10.4],"r":0}],
                    "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"bot"}]})).unwrap();
                for hmax in [4.0, 2.0, 1.0] {
                    for thrift in [false, true] {
                        // Outlines that cross are an error.
                        build(&d, &regions(&d)[0], &Settings { hmax, wave: 55.0, strip: 0.15, barrel: 4, thrift }, &[]).unwrap_or_else(|e| panic!("{gap} {turn} {hmax} {thrift}: {e}"));
                    }
                }
            }
        }
    }

    /// Copper beside every edge that no current can cross would be a crack in the board.
    #[test]
    fn meshes_have_no_cracks() {
        let mut bad = 0;
        for b in ["boards/stub_notch", "boards/hairpin", "boards/patch", "boards/gnss_cp", "boards/layer_hop", "boards/pair_hop", "boards/branchline", "measured/bpf_via_1g5", "measured/lpf_stubs", "measured/lpf_stepped", "measured/ring_fr4", "boards/usb_pair", "boards/cpwg_fence", "boards/ifa"] {
            let d = Design::parse(&crate::design::read(&format!("tests/{b}/design.json")).unwrap()).unwrap();
            let er = d.stack.0.iter().map(|l| if let crate::stack::Layer::Diel { mat, .. } = l { mat.er } else { 1.0 }).fold(1.0, f64::max);
            let wave = 299.792458 / (d.sweep.unwrap().1 / 1e9) / er.sqrt();
            for (cells, strip) in [(10.0, 0.0), (18.0, 0.15), (24.0, 0.15), (28.0, 0.08), (39.0, 0.057), (56.0, 0.04), (78.0, 0.029)] {
                for r in regions(&d) {
                    let Ok(m) = build(&d, &r, &Settings { hmax: wave / cells, wave, strip, barrel: 8, thrift: false }, &[]) else { continue };
                    if m.cells.len() > 9000 {
                        continue;
                    }
                    let mut ways = vec![0; m.cells.len()];
                    m.bases.iter().for_each(|b| { ways[b.a.cell] += 1; b.b.iter().for_each(|h| ways[h.cell] += 1) });
                    let flat: Vec<(usize, Vec<P2>)> = m.cells.iter().enumerate().filter(|(_, c)| c.shape != Shape::Wall).map(|(i, c)| (i, c.v[..if c.shape == Shape::Tri { 3 } else { 4 }].iter().map(|p| [p[0], p[1]]).collect())).collect();
                    for (i, v) in &flat {
                        // Sides of this cell with copper beyond, against the ways out.
                        let near: Vec<&(usize, Vec<P2>)> = flat.iter().filter(|(k, _)| k != i && m.cells[*k].layer == m.cells[*i].layer && dist([m.cells[*k].center[0], m.cells[*k].center[1]], [m.cells[*i].center[0], m.cells[*i].center[1]]) < 3.0 * wave / cells).collect();
                        let open = (0..v.len()).filter(|k| {
                            let (a, b) = (v[*k], v[(k + 1) % v.len()]);
                            let mid = [0.5 * (a[0] + b[0]), 0.5 * (a[1] + b[1])];
                            let c = m.cells[*i].center;
                            let l = dist(mid, [c[0], c[1]]);
                            let p = [mid[0] + (mid[0] - c[0]) * 2e-4 / l, mid[1] + (mid[1] - c[1]) * 2e-4 / l];
                            near.iter().any(|(_, q)| crate::design::inside(q, p))
                        }).count();
                        if open > ways[*i] {
                            bad += 1;
                            println!("{b} at {cells}: cell at {:.3?} has copper on {open} sides, ways out {}", m.cells[*i].center, ways[*i]);
                        }
                    }
                }
            }
        }
        assert_eq!(bad, 0);
    }

    /// Trace ends of any width, and a port part-way along the side of a wide area.
    #[test]
    fn ports_attach_to_any_edge() {
        for (w, at, width) in [(0.1, [0.0, 0.0], 0.1), (4.5, [0.0, 0.0], 4.5), (20.0, [0.0, 0.0], 20.0), (20.0, [0.0, 6.0], 1.0), (20.0, [12.0, -10.0], 1.0)] {
            let d = Design::parse(&json!({
                "stackup": [{"copper":"top"},{"er":4.0,"h":0.5},{"copper":"gnd","plane":true}],
                "copper": [{"layer":"top","path":[[0,0],[30,0]],"width":w}],
                "ports": [{"id":1,"at":at,"layer":"top","ref":"gnd"}]})).unwrap();
            for hmax in [0.7, 3.0, 40.0] {
                let m = build(&d, &regions(&d)[0], &Settings { hmax, wave: 60.0, strip: 0.15, barrel: 4, thrift: false }, &[]).unwrap_or_else(|e| panic!("{w} {at:?} {hmax}: {e}"));
                let got: f64 = m.ports[0].iter().map(|b| m.bases[*b].a.cell).map(|c| dist([m.cells[c].v[0][0], m.cells[c].v[0][1]], [m.cells[c].v[1][0], m.cells[c].v[1][1]])).sum();
                // Edges of the trace are moved out a little; the width as drawn is kept aside.
                assert!(got > width - 0.01 && got < 1.5 * width + 0.01, "{w} {at:?} {hmax}: {got}");
                assert!((m.widths[0] - width).abs() < 0.01, "{w} {at:?} {hmax}: {}", m.widths[0]);
            }
        }
    }

    /// A pad exactly as wide as its trace grazes both edges and once tore the far end loose.
    #[test]
    fn pad_as_wide_as_its_trace() {
        for w in [0.499, 0.4999, 0.5, 0.5001, 0.501] {
            let d = Design::parse(&json!({
                "stackup": [{"copper":"top"},{"er":4.2,"h":0.2},{"copper":"gnd","plane":true}],
                "copper": [{"layer":"top","net":"G","path":[[0,0],[9,0]],"width":w}], "vias": [{"at":[9,0],"drill":0.3,"pad":0.5,"net":"G"}],
                "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"}]})).unwrap();
            for hmax in [0.3, 1.2, 5.0] {
                build(&d, &regions(&d)[0], &Settings { hmax, wave: 60.0, strip: 0.15, barrel: 4, thrift: false }, &[]).unwrap_or_else(|e| panic!("{w} {hmax}: {e}"));
            }
        }
    }

    /// Cells much longer than the limit resolve no charge along a trace, yet everything still
    /// connects and adds up, so only their size gives them away.
    #[test]
    fn no_cell_is_longer_than_allowed() {
        let check = |name: &str, d: &Design, set: &Settings| {
            for r in regions(d) {
                let Ok(m) = build(d, &r, set, &[]) else { continue };
                // Barrels keep their sides whole, and with them the cells around a large hole.
                let limit = d.vias.iter().map(|v| 0.9 * v.drill).fold(1.6 * set.hmax, f64::max);
                for c in m.cells.iter().filter(|c| c.shape != Shape::Wall) {
                    let n = if c.shape == Shape::Tri { 3 } else { 4 };
                    let long = (0..n).map(|i| (0..3).map(|k| (c.v[(i + 1) % n][k] - c.v[i][k]).powi(2)).sum::<f64>().sqrt()).fold(0.0, f64::max);
                    assert!(long < limit, "{name}, limit {}: {long:.2} long at {:?}", set.hmax, c.center);
                }
            }
        };
        let set = |hmax: f64| Settings { hmax, wave: 24.0 * hmax, strip: 0.15, barrel: 4, thrift: false };
        for (sx, sy) in [(1.0, 1.0), (-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)] {
            for (a, b) in [(17.0, 5.6), (5.6, 17.0), (17.0, 17.0)] {
                for flip in [false, true] {
                    let mut pts = vec![[0.0, 0.0], [sx * a, 0.0], [sx * a, sy * b]];
                    if flip {
                        pts = pts.iter().map(|p| [p[1], p[0]]).collect();
                    }
                    let d = Design::parse(&json!({"stackup": [{"copper":"top"},{"er":4.4,"h":1.0},{"copper":"gnd","plane":true}],
                        "copper": [{"layer":"top","path":pts,"width":1.0}], "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"}]})).unwrap();
                    for h in [0.8, 1.6, 2.3, 4.0] {
                        check(&format!("{pts:?}"), &d, &set(h));
                    }
                }
            }
        }
        for e in std::fs::read_dir("tests/boards").unwrap() {
            let p = e.unwrap().path().join("design.json");
            let d = Design::parse(&serde_json::from_str(&std::fs::read_to_string(&p).unwrap()).unwrap()).unwrap();
            for h in [1.5, 3.0] {
                check(p.to_str().unwrap(), &d, &set(h));
                check(p.to_str().unwrap(), &d, &Settings { thrift: true, ..set(h) });
            }
        }
    }

    #[test]
    fn graded_divisions_have_no_slivers() {
        for i in 1..400 {
            for (g, grow) in [(0.1, 1.8), (0.33, 1.8), (1.0, 1.8), (0.42, 3.0)] {
                let len = 0.05 * i as f64;
                let mut x = vec![0.0];
                x.extend(grade(len, g, 1.7, grow));
                x.push(len);
                let steps: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
                assert!(steps.iter().all(|s| *s > (0.5 * g).min(0.99 * len) && *s < 1.7 * 1.2), "{len} {g}: {steps:?}");
            }
        }
    }

    #[test]
    fn area_is_conserved_and_flux_is_consistent() {
        let d = Design::parse(&json!({
            "stackup": [{"copper":"top"},{"er":4.0,"h":0.5},{"copper":"gnd","plane":true}],
            "copper": [{"layer":"top","net":"A","path":[[0,0],[10,0],[14,4]],"width":1.0},{"layer":"top","net":"A","rect":[4,0,5,6]},
                       {"layer":"top","net":"A","circle":[14,4,1.5]},{"layer":"top","cut":true,"rect":[13.7,3.7,14.3,4.3]}],
            "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"}]})).unwrap();
        let r = &regions(&d)[0];
        let ops = d.layer_ops(r.sheets[0].0);
        let want: f64 = outline(&ops, &[]).unwrap().iter().map(|l| 0.5 * (0..l.len()).map(|i| cross(l[i], l[(i + 1) % l.len()])).sum::<f64>()).sum();
        for (hmax, strip) in [(2.0, 0.15), (0.5, 0.1), (5.0, 0.0)] {
            let m = build(&d, r, &Settings { hmax, wave: 30.0, strip, barrel: 4, thrift: false }, &[]).unwrap();
            let got: f64 = m.cells.iter().filter(|c| c.shape != Shape::Wall).map(|c| c.area).sum();
            // Edges move out by up to a fifth of the width each.
            println!("hmax {hmax} strip {strip}: area {got:.3}, drawn {want:.3}");
            assert!(got > want && got < if strip > 0.0 { 1.1 } else { 1.2 } * want, "{got} {want}");
            assert!(!m.ports[0].is_empty());
        }
    }
}
