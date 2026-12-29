//! Method of moments: fill the impedance matrix over mesh cells, solve for port currents.
//!
//! Static images carry everything singular and are integrated analytically over the source cell,
//! once per mesh. The rest of each kernel is smooth and is sampled from tables at each frequency.
use crate::design::{Design, Element};
use crate::fill::{Batch, Far, Room, Sums};
use crate::green::{Bound, Green, Image, Level, Media, Pair};
use crate::materials::{EPS0, MU0, surface_resistance};
use crate::mesh::{Basis, Cell, Mesh, P3, Region, Shape};
use crate::spare::{Block, Spare};
use crate::stack::Layer;
use crate::loops::Loops;
use crate::near::{self, Polygon, Spot, Spots};
use crate::solve::{double, single};
use faer::{Mat, MatMut, c64};
use rayon::prelude::*;
use std::f64::consts::PI;
use std::sync::Mutex;

/// Gauss points on [0, 1].
/// Energy that a field gathered at an edge gives up per length the edge moves, spread over the cell.
/// Exactly pi/8 for a thin strip and a small move. For cells of the usual width this value agrees
/// with the 2D solver, within about 1% for pairs with copper up to 0.7 gaps thick.
const EDGE: f64 = 0.65;
const G1: [(f64, f64); 1] = [(0.5, 1.0)];
const G2: [(f64, f64); 2] = [(0.2113248654051871, 0.5), (0.7886751345948129, 0.5)];
const G3: [(f64, f64); 3] = [(0.1127016653792583, 0.2777777777777778), (0.5, 0.4444444444444444), (0.8872983346207417, 0.2777777777777778)];
const G5: [(f64, f64); 5] = [
    (0.0469100770306680, 0.1184634425280945),
    (0.2307653449471584, 0.2393143352496832),
    (0.5, 0.2844444444444444),
    (0.7692346550528415, 0.2393143352496832),
    (0.9530899229693319, 0.1184634425280945),
];
const G8: [(f64, f64); 8] = [
    (0.0198550717512319, 0.0506142681451881),
    (0.1016667612931866, 0.1111905172266872),
    (0.2372337950418355, 0.1568533229389437),
    (0.4082826787521751, 0.181341891689181),
    (0.591717321247825, 0.181341891689181),
    (0.7627662049581645, 0.1568533229389437),
    (0.8983332387068134, 0.1111905172266872),
    (0.9801449282487681, 0.0506142681451881),
];
/// Triangle rules: barycentric coordinates and weight (sum 1).
const T3: [(f64, f64, f64); 3] = [(2.0 / 3.0, 1.0 / 6.0, 1.0 / 3.0), (1.0 / 6.0, 2.0 / 3.0, 1.0 / 3.0), (1.0 / 6.0, 1.0 / 6.0, 1.0 / 3.0)];
const T7: [(f64, f64, f64); 7] = [
    (1.0 / 3.0, 1.0 / 3.0, 0.225),
    (0.0597158717897698, 0.4701420641051151, 0.1323941527885062),
    (0.4701420641051151, 0.0597158717897698, 0.1323941527885062),
    (0.4701420641051151, 0.4701420641051151, 0.1323941527885062),
    (0.7974269853530873, 0.1012865073234563, 0.1259391805448271),
    (0.1012865073234563, 0.7974269853530873, 0.1259391805448271),
    (0.1012865073234563, 0.1012865073234563, 0.1259391805448271),
];

fn line_rule(n: usize) -> &'static [(f64, f64)] {
    match n {
        0 | 1 => &G1,
        2 => &G2,
        3 => &G3,
        4 | 5 => &G5,
        _ => &G8,
    }
}

fn sub(a: P3, b: P3) -> P3 {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: P3, b: P3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn norm(a: P3) -> f64 {
    dot(a, a).sqrt()
}

/// Points that resolve distances of about `reach` along a side.
fn along(len: f64, reach: f64) -> usize {
    let r = len / reach.max(1e-9);
    if r < 0.35 { 1 } else if r < 1.0 { 2 } else if r < 2.0 { 3 } else if r < 5.0 { 5 } else { 8 }
}

/// Points and weights (summing to the area) resolving distances of about `reach`.
fn points(c: &Cell, reach: f64, extra: usize, out: &mut Vec<(P3, f64)>) {
    out.clear();
    let n = |len: f64| along(len, reach) + extra;
    if c.shape == Shape::Tri {
        let k = n(c.area.sqrt() * 1.5);
        let mut push = |a: P3, b: P3, d: P3, area: f64, rule: &[(f64, f64, f64)]| {
            for (u, v, w) in rule {
                let t = 1.0 - u - v;
                out.push((std::array::from_fn(|i| u * a[i] + v * b[i] + t * d[i]), w * area));
            }
        };
        let v = &c.v;
        match k {
            1 => out.push((c.center, c.area)),
            2 => push(v[0], v[1], v[2], c.area, &T3),
            3 => push(v[0], v[1], v[2], c.area, &T7),
            _ => {
                let m = |a: P3, b: P3| -> P3 { std::array::from_fn(|i| 0.5 * (a[i] + b[i])) };
                let (p, q, r) = (m(v[0], v[1]), m(v[1], v[2]), m(v[2], v[0]));
                for t in [[v[0], p, r], [p, v[1], q], [r, q, v[2]], [p, q, r]] {
                    push(t[0], t[1], t[2], c.area / 4.0, &T7);
                }
            }
        }
        return;
    }
    let (e1, e2) = (sub(c.v[1], c.v[0]), sub(c.v[3], c.v[0]));
    // Static integrals (`extra`) vary over a long cell where its neighbour ends, so cut it up.
    let side = |e: P3| {
        let r = norm(e) / reach.max(1e-9);
        let k = if r < 5.0 || extra == 0 { 1 } else { (r / 3.0).ceil().min(40.0) as usize };
        let rule = if k == 1 { line_rule(n(norm(e))) } else { &G5 };
        (0..k).flat_map(move |i| rule.iter().map(move |(u, w)| ((i as f64 + u) / k as f64, w / k as f64)))
    };
    for (u, wu) in side(e1) {
        for (t, wt) in side(e2) {
            out.push((std::array::from_fn(|i| c.v[0][i] + u * e1[i] + t * e2[i]), wu * wt * c.area));
        }
    }
}

/// Moments of a kernel over a pair of cells, with positions relative to the cell centres.
/// Order: 1, r (2), r' (2), r r' (4). In-plane axes are x, y for sheets; z only for walls.
#[derive(Clone, Copy)]
struct Moments<T>([T; 9]);

fn accumulate(m: &mut [f64; 9], a: [f64; 2], w: f64, i0: f64, i1: [f64; 2]) {
    m[0] += w * i0;
    m[1] += w * a[0] * i0;
    m[2] += w * a[1] * i0;
    m[3] += w * i1[0];
    m[4] += w * i1[1];
    m[5] += w * a[0] * i1[0];
    m[6] += w * a[0] * i1[1];
    m[7] += w * a[1] * i1[0];
    m[8] += w * a[1] * i1[1];
}

/// In-plane pair of coordinates carrying current: (x, y) on sheets, (z, 0) on walls.
fn plane(c: &Cell, p: P3) -> [f64; 2] {
    if c.shape == Shape::Wall { [p[2] - c.center[2], 0.0] } else { [p[0] - c.center[0], p[1] - c.center[1]] }
}

/// One cell's share of a basis function: f = scale * D (r - from), in `plane` coordinates.
#[derive(Clone, Copy)]
pub struct Form {
    pub basis: usize,
    /// +-1/area: the charge this half carries per unit current, up to 1/jw.
    pub div: f64,
    /// f = m r + c, with m symmetric 2x2.
    m: [f64; 3],
    c: [f64; 2],
}

impl Form {
    /// Value at a point in `plane` coordinates.
    pub fn at(&self, r: [f64; 2]) -> [f64; 2] {
        [self.m[0] * r[0] + self.m[1] * r[1] + self.c[0], self.m[1] * r[0] + self.m[2] * r[1] + self.c[1]]
    }
}

fn forms(mesh: &Mesh) -> Vec<Vec<Form>> {
    let mut out = vec![vec![]; mesh.cells.len()];
    for (k, Basis { a, b }) in mesh.bases.iter().enumerate() {
        for (h, sign) in [(Some(a), 1.0), (b.as_ref(), -1.0)] {
            let Some(h) = h else { continue };
            let c = &mesh.cells[h.cell];
            let from = plane(c, h.from);
            let div = sign / c.area;
            let (m, s) = if c.shape == Shape::Tri {
                ([1.0, 0.0, 1.0], 0.5 * div)
            } else {
                let u = if c.shape == Shape::Wall { [h.axis[2], 0.0] } else { [h.axis[0], h.axis[1]] };
                ([u[0] * u[0], u[0] * u[1], u[1] * u[1]], div)
            };
            let m = m.map(|x| x * s);
            out[h.cell].push(Form { basis: k, div, m, c: [-(m[0] * from[0] + m[1] * from[1]), -(m[1] * from[0] + m[2] * from[1])] });
        }
    }
    out
}

/// Integral over both cells of f_i . f_j K, from moments.
fn vector_term(i: &Form, j: &Form, k: &Moments<c64>) -> c64 {
    let k = &k.0;
    // f_i = Mi r + ci, f_j = Mj r' + cj.
    let mm = [i.m[0] * j.m[0] + i.m[1] * j.m[1], i.m[0] * j.m[1] + i.m[1] * j.m[2], i.m[1] * j.m[0] + i.m[2] * j.m[1], i.m[1] * j.m[1] + i.m[2] * j.m[2]];
    let mc = [i.m[0] * j.c[0] + i.m[1] * j.c[1], i.m[1] * j.c[0] + i.m[2] * j.c[1]];
    let cm = [i.c[0] * j.m[0] + i.c[1] * j.m[1], i.c[0] * j.m[1] + i.c[1] * j.m[2]];
    let cc = i.c[0] * j.c[0] + i.c[1] * j.c[1];
    k[0] * cc + k[1] * mc[0] + k[2] * mc[1] + k[3] * cm[0] + k[4] * cm[1] + k[5] * mm[0] + k[6] * mm[1] + k[7] * mm[2] + k[8] * mm[3]
}

/// Static integrals for one near pair: per image, moments of 1/(4 pi R) (only the first for a
/// wall-sheet pair). Images are numbered as in the shared sets.
struct Near {
    b: usize,
    images: Vec<Moments<f64>>,
    /// Where the rest of the kernels is sampled on both cells, and for a wall and a sheet where all
    /// of the vector kernel is.
    rest: [u32; 2],
    fine: Option<[u32; 2]>,
}

/// Room for the points of one pair: number of the image, position on the observer, weight, and
/// position from where the source is seen as in that image.
#[derive(Default)]
struct Static {
    pts: Vec<(P3, f64)>,
    at: Vec<(usize, [f64; 2], f64, P3)>,
}

/// Quadrature points of a cell: position, weight, table level.
type Points = Vec<(P3, f64, usize)>;

pub struct Solver {
    design: Design,
    region: Region,
    pub mesh: Mesh,
    forms: Vec<Vec<Form>>,
    levels: Vec<Level>,
    sets: Vec<Vec<Image>>,
    /// Level of each sheet cell; first of the two sample levels of each wall cell.
    level: Vec<usize>,
    size: Vec<f64>,
    rmax: f64,
    /// For each cell, its near pairs with index <= its own, sorted.
    near: Vec<Vec<Near>>,
    spots: Spots,
    /// Highest frequency, as bits, at which single precision was not enough.
    weak: std::sync::atomic::AtomicU64,
    loops: Loops,
    far: Far,
    pub spare: std::sync::Arc<Spare>,
}

/// A += A^T, in halves down to tiles that fit the cache.
fn add_transpose(mut a: MatMut<'_, c64>) {
    fn swap(mut b: MatMut<'_, c64>, mut c: MatMut<'_, c64>) {
        let (m, n) = (b.nrows(), b.ncols());
        if m.max(n) <= 64 {
            for j in 0..n {
                for i in 0..m {
                    let sum = b[(i, j)] + c[(j, i)];
                    (b[(i, j)], c[(j, i)]) = (sum, sum);
                }
            }
        } else if m >= n {
            let ((b1, b2), (c1, c2)) = (b.split_at_row_mut(m / 2), c.split_at_col_mut(m / 2));
            rayon::join(|| swap(b1, c1), || swap(b2, c2));
        } else {
            let ((b1, b2), (c1, c2)) = (b.split_at_col_mut(n / 2), c.split_at_row_mut(n / 2));
            rayon::join(|| swap(b1, c1), || swap(b2, c2));
        }
    }
    let n = a.nrows();
    if n <= 1 {
        if n == 1 {
            a[(0, 0)] *= 2.0;
        }
        return;
    }
    let (a11, a12, a21, a22) = a.split_at_mut(n / 2, n / 2);
    rayon::join(|| swap(a12, a21), || rayon::join(|| add_transpose(a11), || add_transpose(a22)));
}

impl Solver {
    pub fn new(design: Design, region: Region, mesh: Mesh) -> Self {
        // Walls sample at two Gauss heights, stored as consecutive levels sharing one image set.
        let mut levels: Vec<Level> = vec![];
        let mut like: Vec<usize> = vec![];
        let mut known: Vec<(bool, i64, i64, usize)> = vec![];
        let level = mesh
            .cells
            .iter()
            .map(|c| {
                let vertical = c.shape == Shape::Wall;
                let q = |z: f64| (z * 1e7).round() as i64;
                let k = (vertical, q(c.v[0][2]), q(c.v[3][2]));
                if let Some(x) = known.iter().find(|x| (x.0, x.1, x.2) == k) {
                    return x.3;
                }
                let first = levels.len();
                let zs = if vertical { G2.map(|(t, _)| c.v[0][2] + t * (c.v[3][2] - c.v[0][2])).to_vec() } else { vec![c.center[2]] };
                for z in zs {
                    levels.push(Level { z, vertical });
                    like.push(first);
                }
                known.push((k.0, k.1, k.2, first));
                first
            })
            .collect();
        let size: Vec<f64> = mesh.cells.iter().map(|c| (0..4).map(|i| norm(sub(c.v[i], c.center))).fold(0.0, f64::max)).collect();
        let (mut lo, mut hi) = ([f64::MAX; 2], [f64::MIN; 2]);
        for v in mesh.cells.iter().flat_map(|c| c.v) {
            for k in 0..2 {
                lo[k] = lo[k].min(v[k]);
                hi[k] = hi[k].max(v[k]);
            }
        }
        let rmax = (hi[0] - lo[0]).hypot(hi[1] - lo[1]).max(1.0) * 1.01;
        let forms = forms(&mesh);
        let loops = Loops::new(&mesh);
        let mut s = Self { design, region, mesh, forms, levels, sets: vec![], level, size, rmax, near: vec![], spots: Default::default(), weak: Default::default(), loops, far: Default::default(), spare: Default::default() };
        let mut media = s.media(1e9);
        media.layers.iter_mut().for_each(|l| l.1.im = 0.0);
        s.sets = Green::image_sets(&media, &s.levels, &like);
        s.near = s.find_near();
        s.place_spots();
        s.far = Far::new(&s.mesh, &s.forms, |c, two| s.far_points(c, two), |c, p| plane(&s.mesh.cells[c], p), |a| s.near[a].iter().map(|h| h.b).collect());
        s
    }

    pub fn unknowns(&self) -> usize {
        self.mesh.bases.len()
    }

    pub fn region(&self) -> &Region {
        &self.region
    }

    pub fn media(&self, f_hz: f64) -> Media {
        let bound = |p: Option<usize>| match p.map(|i| &self.design.stack.0[i]) {
            Some(Layer::Copper { sigma, rough_um, .. }) => {
                let r = surface_resistance(f_hz, *sigma, rough_um * 1e-6);
                Bound::Ground(c64::new(r, r))
            }
            _ => Bound::Open,
        };
        Media { layers: self.region.media.iter().map(|(h, d)| (*h, d.eps(f_hz))).collect(), bottom: bound(self.region.bottom), top: bound(self.region.top) }
    }

    /// (observer, source) in the order the tables are stored.
    fn order(&self, a: usize, b: usize) -> (usize, usize, Pair) {
        let wall = |c: usize| self.mesh.cells[c].shape == Shape::Wall;
        match (wall(a), wall(b)) {
            (true, false) => (a, b, Pair::Mixed),
            (false, true) => (b, a, Pair::Mixed),
            (w, _) => {
                let (o, s) = if self.level[a] <= self.level[b] { (a, b) } else { (b, a) };
                (o, s, if w { Pair::Barrel } else { Pair::Sheet })
            }
        }
    }

    /// Pairs too close for plain quadrature, with their static integrals.
    fn find_near(&self) -> Vec<Vec<Near>> {
        let cells = &self.mesh.cells;
        let n = self.levels.len();
        (0..cells.len())
            .into_par_iter()
            .map(|a| {
                let mut buf = Static::default();
                let mut out = vec![];
                for b in 0..=a {
                    let d = sub(cells[a].center, cells[b].center);
                    let (rho, reach) = (d[0].hypot(d[1]), self.size[a] + self.size[b]);
                    if rho > 2.0 * reach {
                        continue;
                    }
                    let (o, s, kind) = self.order(a, b);
                    let set = &self.sets[self.level[o] * n + self.level[s]];
                    let (co, cs) = (&cells[o], &cells[s]);
                    let half = |c: &Cell| if c.shape == Shape::Wall { 0.5 * (c.v[3][2] - c.v[0][2]) } else { 0.0 };
                    let mut images = Self::static_moments(co, cs, set, |im| {
                        let gap = ((co.center[2] - im.flip * cs.center[2] - im.shift).abs() - half(co) - half(cs)).max(0.0);
                        (rho - reach).max(0.0).hypot(gap)
                    }, &mut buf);
                    if o != a && kind != Pair::Mixed {
                        for m in &mut images {
                            let k = m.0;
                            m.0 = [k[0], k[3], k[4], k[1], k[2], k[5], k[7], k[6], k[8]];
                        }
                    }
                    out.push(Near { b, images, rest: [0; 2], fine: None });
                }
                out
            })
            .collect()
    }

    /// Moments of 1/(4 pi R) for each image: analytic over the source, numeric over the observer,
    /// which is at least `space` away.
    fn static_moments(o: &Cell, s: &Cell, images: &[Image], space: impl Fn(&Image) -> f64, buf: &mut Static) -> Vec<Moments<f64>> {
        let n = if s.shape == Shape::Tri { 3 } else { 4 };
        let narrow = |c: &Cell| if c.shape == Shape::Tri { c.area.sqrt() } else { norm(sub(c.v[1], c.v[0])).min(norm(sub(c.v[3], c.v[0]))) };
        let least = 0.6 * narrow(s).max(narrow(o));
        let mut out = vec![Moments([0.0; 9]); images.len()];
        for flip in [1.0, -1.0] {
            // Rather than the source, which stays in place, the observer is moved for each image.
            buf.at.clear();
            for (k, im) in images.iter().enumerate().filter(|(_, im)| im.flip == flip) {
                points(o, space(im).max(least), 1, &mut buf.pts);
                buf.at.extend(buf.pts.iter().map(|(p, w)| (k, plane(o, *p), w / (4.0 * PI), [p[0], p[1], p[2] - im.shift])));
            }
            if buf.at.is_empty() {
                continue;
            }
            let mirror = |p: P3| [p[0], p[1], flip * p[2]];
            let v: [P3; 4] = std::array::from_fn(|i| mirror(s.v[i]));
            let (polygon, c) = (Polygon::new(&v[..n]), mirror(s.center));
            for at in buf.at.chunks(near::N) {
                let r = std::array::from_fn(|x| std::array::from_fn(|i| at[i.min(at.len() - 1)].3[x]));
                let (i0, i1) = polygon.potentials(&r);
                for (i, (k, a, w, p)) in at.iter().enumerate() {
                    // r'/R with r' measured from the source centre, along the unmirrored axes.
                    let r1 = |x: usize| i1[x][i] + (p[x] - c[x]) * i0[i];
                    let r1 = if s.shape == Shape::Wall { [flip * r1(2), 0.0] } else { [r1(0), r1(1)] };
                    accumulate(&mut out[*k].0, *a, *w, i0[i], r1);
                }
            }
        }
        out
    }

    /// Decide where the kernels are sampled for every near pair.
    fn place_spots(&mut self) {
        let mut near = std::mem::take(&mut self.near);
        let mut spots = Spots::default();
        let mut set = |c: usize, reach: f64| {
            let cell = &self.mesh.cells[c];
            let side = |k: usize| norm(sub(cell.v[k], cell.v[0]));
            let counts = match cell.shape {
                Shape::Tri => [along(cell.area.sqrt() * 1.5, reach), 1],
                Shape::Rect => [along(side(1), reach), along(side(3), reach)],
                Shape::Wall => [along(side(1), reach).min(3), 2],
            };
            spots.set(c, counts, |out| self.sample(c, reach, counts[0], out))
        };
        for (a, hits) in near.iter_mut().enumerate() {
            for hit in hits.iter_mut().filter(|h| !self.forms[a].is_empty() && !self.forms[h.b].is_empty()) {
                let b = hit.b;
                let d = sub(self.mesh.cells[a].center, self.mesh.cells[b].center);
                let rho = d[0].hypot(d[1]);
                // What remains after the images varies over the board height, not the cell distance.
                let reach = (0.5 * self.region.height()).max(0.5 * rho);
                hit.rest = [set(a, reach), set(b, reach)];
                if self.order(a, b).2 == Pair::Mixed {
                    // 1/rho near a shared edge: sample more finely.
                    let fine = rho.max(0.25 * self.size[a].min(self.size[b]).min(reach));
                    hit.fine = Some([set(a, fine), set(b, fine)]);
                }
            }
        }
        (self.near, self.spots) = (near, spots);
    }

    /// Quadrature points of a cell at its table heights, `count` along the foot of a wall.
    fn sample(&self, c: usize, reach: f64, count: usize, out: &mut Vec<Spot>) {
        let (cell, l) = (&self.mesh.cells[c], self.level[c]);
        let mut push = |p: P3, w: f64, level: usize| out.push(Spot { x: p[0], y: p[1], w, level, at: plane(cell, p) });
        if cell.shape != Shape::Wall {
            let mut tmp = vec![];
            points(cell, reach, 0, &mut tmp);
            tmp.iter().for_each(|(p, w)| push(*p, *w, l));
            return;
        }
        let e = sub(cell.v[1], cell.v[0]);
        for (u, w) in line_rule(count) {
            for k in 0..2 {
                push([cell.v[0][0] + u * e[0], cell.v[0][1] + u * e[1], self.levels[l + k].z], w * 0.5 * cell.area, l + k);
            }
        }
    }

    /// The same for a cell seen from afar, with two points along the sides that `two` says and else one.
    fn far_points(&self, c: usize, two: [bool; 2]) -> Points {
        let (cell, l) = (&self.mesh.cells[c], self.level[c]);
        let at = |a: P3, b: P3, d: P3, u: f64, v: f64| -> P3 { std::array::from_fn(|i| a[i] + u * (b[i] - a[i]) + v * (d[i] - a[i])) };
        let v = &cell.v;
        let rule = |k: usize| line_rule(1 + usize::from(two[k]));
        match cell.shape {
            Shape::Tri if two[0] => T3.iter().map(|(a, b, w)| (at(v[2], v[0], v[1], *a, *b), w * cell.area, l)).collect(),
            Shape::Tri => vec![(cell.center, cell.area, l)],
            Shape::Rect => rule(0).iter().flat_map(|(u, wu)| rule(1).iter().map(move |(t, wt)| (at(v[0], v[1], v[3], *u, *t), wu * wt * cell.area, l))).collect(),
            Shape::Wall => rule(0).iter().flat_map(|(u, w)| (0..2).map(move |k| {
                let p = at(v[0], v[1], v[0], *u, 0.0);
                ([p[0], p[1], self.levels[l + k].z], w * 0.5 * cell.area, l + k)
            })).collect(),
        }
    }

    /// Interactions of cell `a` with all that are near, added to `sums`.
    fn close(&self, g: &Green, a: usize, zl: c64, zc: c64, buf: &mut Buffers, sums: &mut Sums) {
        let hits = || self.near[a].iter().filter(|h| !self.forms[h.b].is_empty());
        let (rest, fine) = (&mut buf.rest, &mut buf.fine);
        for (batch, fine) in [(&mut *rest, false), (&mut *fine, true)] {
            batch.clear();
            for [x, y] in hits().filter_map(|h| if fine { h.fine } else { Some(h.rest) }) {
                for p in self.spots.of(x) {
                    for q in self.spots.of(y) {
                        batch.push(g.slot(p.level, q.level), (p.x - q.x).powi(2) + (p.y - q.y).powi(2));
                    }
                }
            }
        }
        rest.look_up::<false>(g);
        fine.look_up::<true>(g);
        let (mut rest, mut fine) = (rest.k.iter(), fine.r2.iter().zip(&fine.k));
        for hit in hits() {
            let b = hit.b;
            let half = if a == b { 0.5 } else { 1.0 };
            let (o, s, kind) = self.order(a, b);
            let images = g.images(self.level[o], self.level[s]).iter().zip(&hit.images);
            let [pa, pb] = hit.rest.map(|r| self.spots.of(r));
            let mut phi = c64::ZERO;
            if kind != Pair::Mixed {
                let mut m = [[0.0; 2]; 9];
                for p in pa {
                    for (q, k) in pb.iter().zip(&mut rest) {
                        let w = p.w * q.w;
                        phi += c64::new(k[0], k[1]) * w;
                        let (r, t) = (p.at, q.at);
                        for (m, x) in m.iter_mut().zip([1.0, r[0], r[1], t[0], t[1], r[0] * t[0], r[0] * t[1], r[1] * t[0], r[1] * t[1]]) {
                            *m = [m[0] + x * w * k[2], m[1] + x * w * k[3]];
                        }
                    }
                }
                let mut m = m.map(|m| c64::new(m[0], m[1]));
                for (im, st) in images {
                    phi += im.phi * st.0[0];
                    for (m, x) in m.iter_mut().zip(st.0) {
                        *m += im.vec * x;
                    }
                }
                let m = Moments(m);
                for (k, i) in self.forms[a].iter().enumerate() {
                    for j in &self.forms[b] {
                        sums.add(k, j.basis, (zl * vector_term(i, j, &m) + zc * phi * (i.div * j.div)) * half);
                    }
                }
                continue;
            }
            // Wall against sheet: the potential as above, and Kzr along the horizontal direction.
            for p in pa {
                for (q, k) in pb.iter().zip(&mut rest) {
                    phi += c64::new(k[0], k[1]) * (p.w * q.w);
                }
            }
            for (im, st) in images {
                phi += im.phi * st.0[0];
            }
            // Moments of Kzr u and Kzr z u, each alone and times the sheet position.
            let mut m = [[c64::ZERO; 6]; 2];
            let [pa, pb] = hit.fine.unwrap().map(|r| self.spots.of(r));
            for p in pa {
                for (q, (r2, k)) in pb.iter().zip(&mut fine) {
                    if *r2 < 1e-18 {
                        continue;
                    }
                    let (wall, sheet) = if o == a { (p, q) } else { (q, p) };
                    let k = c64::new(k[2], k[3]) * (p.w * q.w / r2.sqrt());
                    let (z, t) = (wall.at[0], sheet.at);
                    let u = [k * (wall.x - sheet.x), k * (wall.y - sheet.y)];
                    for (i, x) in [u[0], u[1], u[0] * t[0], u[0] * t[1], u[1] * t[0], u[1] * t[1]].into_iter().enumerate() {
                        m[0][i] += x;
                        m[1][i] += x * z;
                    }
                }
            }
            for (k, i) in self.forms[a].iter().enumerate() {
                for j in &self.forms[b] {
                    let (w, h) = if o == a { (i, j) } else { (j, i) };
                    // u . (M r + c)
                    let flow = |k: &[c64; 6]| k[0] * h.c[0] + k[1] * h.c[1] + k[2] * h.m[0] + (k[3] + k[4]) * h.m[1] + k[5] * h.m[2];
                    let v = flow(&m[0]) * w.c[0] + flow(&m[1]) * w.m[0];
                    sums.add(k, j.basis, zl * v + zc * phi * (w.div * h.div));
                }
            }
        }
    }

    /// Series impedance of the sheet metal of a cell, ohms per square.
    fn metal(&self, c: &Cell, f_hz: f64) -> c64 {
        if c.layer == crate::mesh::PORT {
            return c64::ZERO;
        }
        let (sigma, rough, t) = match self.design.stack.0.get(c.layer) {
            Some(Layer::Copper { sigma, rough_um, t, .. }) => (*sigma, *rough_um * 1e-6, *t * 1e-3),
            _ => (crate::materials::COPPER_SIGMA, 0.0, 25e-6),
        };
        let rs = surface_resistance(f_hz, sigma, rough);
        let delta = crate::materials::skin_depth(f_hz, sigma);
        // Current enters from one side of a slab of thickness t.
        let x = c64::new(t / delta, t / delta);
        let e = (x * -2.0).exp();
        c64::new(rs, rs) * (c64::new(1.0, 0.0) + e) / (c64::new(1.0, 0.0) - e)
    }

    /// Currents (columns of `x`: basis coefficients per port) as point sources for far fields.
    pub fn sources(&self, x: &Mat<c64>, kmax: f64) -> crate::far::Sources {
        let ports = x.ncols();
        let mut out = crate::far::Sources { at: vec![], vertical: vec![], j: vec![], ports };
        let mut tmp = vec![];
        for (c, forms) in self.mesh.cells.iter().zip(&self.forms) {
            if forms.is_empty() {
                continue;
            }
            // Fields vary over a wavelength; one point does for a cell below 1/20 of that.
            points(c, 0.9 / kmax, 0, &mut tmp);
            for (p, w) in &tmp {
                let r = plane(c, *p);
                out.at.push(*p);
                out.vertical.push(c.shape == Shape::Wall);
                for q in 0..ports {
                    let (mut a, mut b) = (c64::ZERO, c64::ZERO);
                    for f in forms {
                        let k = x[(f.basis, q)] * *w;
                        a += k * (f.m[0] * r[0] + f.m[1] * r[1] + f.c[0]);
                        b += k * (f.m[1] * r[0] + f.m[2] * r[1] + f.c[1]);
                    }
                    out.j.push([a, b]);
                }
            }
        }
        out
    }

    /// Impedance matrix without parts or ports.
    fn fill(&self, f_hz: f64) -> Block<'_, c64> {
        let n = self.unknowns();
        let w = 2.0 * PI * f_hz;
        let g = Green::with_sets(&self.media(f_hz), &self.levels, f_hz, self.rmax, &self.sets, 1.5);
        let (zl, zc) = (c64::new(0.0, w * MU0 * 1e-3), c64::new(0.0, -1e3 / (w * EPS0)));
        // Rows are collected in the columns of the matrix, as there may be no memory for both.
        let mut z = self.spare.zeros(n, n);
        let rows: Vec<Mutex<&mut [c64]>> = z.as_mut().try_as_col_major_mut().unwrap().col_iter_mut().map(|c| Mutex::new(c.as_slice_mut())).collect();
        (0..self.mesh.cells.len()).into_par_iter().for_each_init(Buffers::default, |buf, a| {
            let fa = &self.forms[a];
            if fa.is_empty() {
                return;
            }
            let n = self.far.upto(a);
            let mut sums = std::mem::take(&mut buf.sums);
            sums.clear(n, 1 + usize::from(self.mesh.cells[a].shape == Shape::Wall));
            self.far.add(&g, a, zl.im, zc.im, &mut buf.room, &mut sums);
            self.close(&g, a, zl, zc, buf, &mut sums);
            let c = &self.mesh.cells[a];
            let zs = self.metal(c, f_hz);
            // Edges are moved out for the thickness of copper as its current asks for, which is too
            // much for its charge: that finds it harder to get there.
            let tight = c64::new(0.0, -EDGE * c.rise * 1e3 * c.area / (w * EPS0));
            points(c, 0.7 * self.size[a], 0, &mut buf.tmp);
            for (k, i) in fa.iter().enumerate() {
                for j in fa {
                    let s: f64 = buf.tmp.iter().map(|(p, w)| {
                        let r = plane(c, *p);
                        let f = |f: &Form| [f.m[0] * r[0] + f.m[1] * r[1] + f.c[0], f.m[1] * r[0] + f.m[2] * r[1] + f.c[1]];
                        let (x, y) = (f(i), f(j));
                        w * (x[0] * y[0] + x[1] * y[1])
                    }).sum();
                    sums.add(k, j.basis, zs * (0.5 * s) + tight * (0.5 * i.div * j.div));
                }
            }
            for (k, i) in fa.iter().enumerate() {
                self.far.finish(a, k, zl.im, zc.im, &sums, &mut rows[i.basis].lock().unwrap());
            }
            buf.sums = sums;
        });
        drop(rows);
        add_transpose(z.as_mut());
        z
    }

    /// Admittance matrix over the ports (zero if elsewhere) and then the links of this region, and
    /// all currents at 1 V. Part impedances are multiplied by `lumped`.
    pub fn solve(&self, f_hz: f64, lumped: f64) -> (Mat<c64>, Mat<c64>) {
        let mut held = self.fill(f_hz);
        let mut z = held.as_mut();
        let w = 2.0 * PI * f_hz;
        for (p, group) in self.design.parts.iter().zip(&self.mesh.parts) {
            let zp = match p.element {
                Element::R(r) => c64::new(r, 0.0),
                Element::L { h, q } => c64::new(q.map_or(0.0, |q| w * h / q), w * h),
                Element::C { f, q } => {
                    let x = 1.0 / (w * f);
                    c64::new(q.map_or(0.0, |q| x / q), -x)
                }
            };
            for i in group {
                for j in group {
                    z[(*i, *j)] += zp * lumped;
                }
            }
        }
        let n = self.unknowns();
        let groups: Vec<&Vec<usize>> = self.mesh.ports.iter().chain(self.mesh.links.iter().map(|l| &l.2)).collect();
        let np = groups.len();
        let mut rhs = Mat::<c64>::zeros(n, np);
        for (p, group) in groups.iter().enumerate() {
            for i in group.iter() {
                rhs[(*i, p)] = c64::ONE;
            }
        }
        self.loops.change(z.as_mut());
        self.loops.gather(rhs.as_mut());
        // Positive numbers compare like their bits.
        use std::sync::atomic::Ordering::Relaxed;
        let x = (f_hz.to_bits() > self.weak.load(Relaxed)).then(|| single(z.as_ref(), &rhs, &self.spare)).flatten().unwrap_or_else(|| {
            self.weak.fetch_max(f_hz.to_bits(), Relaxed);
            double(z.as_ref(), &rhs, &self.spare)
        });
        let cur = self.loops.spread(&x);
        let y = Mat::from_fn(np, np, |p, q| groups[p].iter().map(|i| cur[(*i, q)]).sum::<c64>());
        (y, cur)
    }
}

#[derive(Default)]
struct Buffers {
    room: Room,
    rest: Batch,
    fine: Batch,
    sums: Sums,
    tmp: Vec<(P3, f64)>,
}

#[cfg(test)]
mod tests {
    use super::*;

    fn potential(r: P3, v: &[P3]) -> (f64, P3) {
        let (i0, i1) = Polygon::new(v).potentials(&r.map(|x| [x; near::N]));
        (i0[0], i1.map(|x| x[0]))
    }
    use crate::mesh::{Settings, build, regions};
    use serde_json::{Value, json};

    fn quad(v: &[P3], r: P3, n: usize) -> (f64, P3) {
        // Brute force over a rectangle.
        let (e1, e2) = (sub(v[1], v[0]), sub(v[3], v[0]));
        let da = norm(e1) * norm(e2) / (n * n) as f64;
        let (mut i0, mut i1) = (0.0, [0.0; 3]);
        for i in 0..n {
            for j in 0..n {
                let (a, b) = ((i as f64 + 0.5) / n as f64, (j as f64 + 0.5) / n as f64);
                let q: P3 = std::array::from_fn(|k| v[0][k] + a * e1[k] + b * e2[k]);
                let d = norm(sub(q, r));
                i0 += da / d;
                for k in 0..3 {
                    i1[k] += da * (q[k] - r[k]) / d;
                }
            }
        }
        (i0, i1)
    }

    #[test]
    fn analytic_potential_matches_brute_force() {
        let sheet = [[0.0, 0.0, 1.0], [2.0, 0.0, 1.0], [2.0, 0.3, 1.0], [0.0, 0.3, 1.0]];
        let wall = [[0.0, 0.0, 0.0], [0.6, 0.8, 0.0], [0.6, 0.8, 0.5], [0.0, 0.0, 0.5]];
        for v in [sheet, wall] {
            for r in [[0.7, 0.9, 0.4], [1.0, 0.1, 1.3], [3.0, -1.0, 1.0], [0.3, 0.4, 0.9], [-0.2, 0.2, 0.2]] {
                let ((a, av), (b, mut bv)) = (potential(r, &v), quad(&v, r, 400));
                // The analytic vector leaves out the part along the normal.
                let e = |i: usize| sub(v[i], v[0]);
                let nn = { let (p, q) = (e(1), e(3)); [p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0]] };
                let k = dot(bv, nn) / dot(nn, nn);
                bv = std::array::from_fn(|i| bv[i] - k * nn[i]);
                assert!((a / b - 1.0).abs() < 1e-4, "{r:?} {a} {b}");
                assert!(norm(sub(av, bv)) < 1e-4 * b, "{r:?} {av:?} {bv:?}");
            }
        }
        // Continuous onto the surface and its edge.
        let (a, b) = (potential([1.0, 0.1, 1.0], &sheet).0, potential([1.0, 0.1, 1.0 + 1e-7], &sheet).0);
        assert!((a - b).abs() < 1e-5 && potential([1.0, 0.0, 1.0], &sheet).0.is_finite());
    }

    /// Long thin cells side by side, face to face and end to end, shifted against each other so that
    /// the source ends part-way along the observer.
    #[test]
    fn long_cells_integrate_like_many_short_ones() {
        let cell = |x: f64, y: f64, z: f64, l: f64, w: f64| Cell { shape: Shape::Rect, v: [[x, y, z], [x + l, y, z], [x + l, y + w, z], [x, y + w, z]], area: l * w, center: [x + l / 2.0, y + w / 2.0, z], layer: 0, rise: 0.0 };
        let im = Image { flip: 1.0, shift: 0.0, phi: c64::ZERO, vec: c64::ZERO };
        let mut tmp = Static::default();
        for (dx, dy, dz) in [(0.0, 0.0, 0.0), (0.0, 0.1, 0.0), (1.3, 0.1, 0.0), (1.3, 0.0, 0.1), (0.9, 0.05, 0.1), (2.6, 0.0, 0.0), (1.3, 0.5, 0.0)] {
            let (o, s) = (cell(0.0, 0.0, 0.0, 2.6, 0.1), cell(dx, dy, dz, 2.6, 0.1));
            let space = f64::max(dy - 0.1, 0.0).hypot(dz);
            let got = Solver::static_moments(&o, &s, &[im], |_| space, &mut tmp)[0].0;
            let n = 104;
            let mut want = [0.0; 9];
            for (i, j) in (0..n).flat_map(|i| (0..4).map(move |j| (i, j))) {
                let l = 2.6 / n as f64;
                let part = cell(i as f64 * l, j as f64 * 0.025, 0.0, l, 0.025);
                let m = Solver::static_moments(&part, &s, &[im], |_| 0.0, &mut tmp)[0].0;
                let (x, y) = (part.center[0] - o.center[0], part.center[1] - o.center[1]);
                // Positions there are relative to the short cell.
                for (k, v) in [m[0], m[1] + x * m[0], m[2] + y * m[0], m[3], m[4], m[5] + x * m[3], m[6] + x * m[4], m[7] + y * m[3], m[8] + y * m[4]].into_iter().enumerate() {
                    want[k] += v;
                }
            }
            let off = (got[0] / want[0] - 1.0).abs().max((got[5] - want[5]).abs() / want[0] / 1.69);
            println!("shift {dx} {dy} {dz}: off by {off:.1e}");
            assert!(off < 3e-4);
        }
    }

    pub fn run(v: Value, set: Settings, f: f64) -> (Mat<c64>, usize) {
        let d = Design::parse(&v).unwrap();
        let r = regions(&d);
        let m = build(&d, &r[0], &set, &[]).unwrap();
        let n = m.bases.len();
        let s = Solver::new(d.clone(), r[0].clone(), m);
        let t = std::time::Instant::now();
        let (y, _) = s.solve(f, 1.0);
        println!("  {} unknowns, {} levels, {:?}", n, s.levels.len(), t.elapsed());
        (y, n)
    }

    #[test]
    fn half_wave_dipole_in_free_space() {
        // Thin strip dipole of width w behaves as a wire of radius w/4. King-Middleton and NEC
        // put a wire with length/diameter near 500 at 0.47 to 0.48 wavelengths at resonance, near 72 ohm.
        let lam = 300.0;
        // So just below and above that the reactance must change sign.
        for (frac, sign) in [(0.465, -1.0), (0.49, 1.0)] {
            let l = frac * lam;
            let v = json!({"stackup":[{"copper":"top"},{"er":1.0,"h":1.0}],
                "copper":[{"layer":"top","path":[[-l/2.0,0.0],[-0.5,0.0]],"width":0.6},{"layer":"top","path":[[0.5,0.0],[l/2.0,0.0]],"width":0.6}],
                "ports":[{"id":1,"at":[-0.5,0.0],"layer":"top","to":[0.5,0.0]}]});
            let (y, _) = run(v, Settings { hmax: 10.0, wave: 300.0, strip: 0.0, barrel: 4, thrift: false }, 0.299792458e9 * 1000.0 / lam);
            let z = y[(0, 0)].inv();
            assert!(z.im * sign > 0.0 && (62.0..82.0).contains(&z.re), "{frac}: {z}");
        }
    }
}
