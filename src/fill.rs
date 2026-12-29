//! Interactions of cells that are far apart, which are nearly all of them, many at a time.
//!
//! The same sums as `Solver::interact` for such pairs. What makes them quick: points and basis
//! functions of each cell are worked out once, kernels are looked up in batches that the compiler
//! can put into vectors, and the few numbers that are needed are the only ones that are formed.
use crate::green::Green;
use crate::mesh::{Mesh, Shape};
use crate::mom::Form;
use faer::c64;
use rayon::prelude::*;

/// Entries of a batch of lookups.
const BATCH: usize = 512;

/// Quadrature points of one cell for one range of distances.
#[derive(Clone, Copy, Default)]
struct Rule {
    first: u32,
    points: u32,
    /// Where values of the basis functions start: for each point, for each function.
    values: u32,
}

#[derive(Clone, Copy)]
struct Site {
    x: f64,
    y: f64,
    wall: bool,
    /// First basis function, and how many.
    form: u32,
    forms: u32,
    /// Beyond these distances, squared, one point does along the first and the second side.
    lone: [f64; 2],
    rules: [Rule; 4],
}

#[derive(Clone, Copy)]
struct Point {
    x: f64,
    y: f64,
    w: f64,
    level: u32,
}

#[derive(Default)]
pub struct Far {
    sites: Vec<Site>,
    points: Vec<Point>,
    /// Basis functions at the points: (x, y) on sheets, (z, 0) on walls.
    values: Vec<[f64; 2]>,
    /// The charge that each function carries, and its number.
    div: Vec<f64>,
    basis: Vec<u32>,
    /// One more than the highest function on this cell or any before it.
    upto: Vec<usize>,
    /// Points of the coarsest rule of all cells, by level.
    groups: Vec<Group>,
    /// For each cell, those before it that are not near but where that rule is not enough, with the
    /// rules that are, and which points of the groups these and near cells have: group and place.
    finer: Vec<Vec<(u32, u8, u8)>>,
    skip: Vec<Vec<(u32, u32)>>,
}

/// Points at one level, in the order of their cells.
struct Group {
    level: usize,
    wall: bool,
    x: Vec<f64>,
    y: Vec<f64>,
    cell: Vec<u32>,
    /// Where the functions of each point start, and one end more.
    first: Vec<u32>,
    pull: Vec<Pull>,
}

/// A function at a point: its number, both components there and its charge, times the weight.
struct Pull {
    basis: u32,
    f: [f64; 2],
    div: f64,
}

/// Distances to look up together, whatever levels they are between.
#[derive(Default)]
pub struct Batch {
    pub r2: Vec<f64>,
    pub k: Vec<[f64; 4]>,
    /// Entries of `r2`, sorted by pair of levels.
    bins: Vec<(u32, Vec<u32>)>,
    /// The pair that came last.
    last: usize,
    part: Vec<f64>,
    got: Vec<[f64; 4]>,
}

impl Batch {
    pub fn clear(&mut self) {
        self.r2.clear();
        self.bins.clear();
        self.last = 0;
    }

    #[inline(always)]
    pub fn push(&mut self, slot: usize, r2: f64) {
        let key = slot as u32;
        if self.bins.get(self.last).is_none_or(|x| x.0 != key) {
            self.last = self.bins.iter().position(|x| x.0 == key).unwrap_or_else(|| {
                self.bins.push((key, vec![]));
                self.bins.len() - 1
            });
        }
        self.bins[self.last].1.push(self.r2.len() as u32);
        self.r2.push(r2);
    }

    /// Fill in `k`, as `Green::kernels` does.
    pub fn look_up<const IMAGES: bool>(&mut self, g: &Green) {
        let n = self.r2.len();
        self.k.resize(n, [0.0; 4]);
        for (key, list) in &self.bins {
            if list.len() == n {
                g.kernels::<IMAGES>(*key as usize, &self.r2, &mut self.k);
                continue;
            }
            self.part.clear();
            self.part.extend(list.iter().map(|i| self.r2[*i as usize]));
            self.got.resize(list.len(), [0.0; 4]);
            g.kernels::<IMAGES>(*key as usize, &self.part, &mut self.got);
            for (i, k) in list.iter().zip(&self.got) {
                self.k[*i as usize] = *k;
            }
        }
    }
}

/// Room for the pairs of one batch, one for each thread.
#[derive(Default)]
pub struct Room {
    batch: Batch,
    /// Horizontal vector between the points, for walls against sheets.
    d: Vec<[f64; 2]>,
}

/// Which rule a cell needs at a squared distance.
fn rule(s: &Site, d2: f64) -> usize {
    usize::from(d2 <= s.lone[0]) + 2 * usize::from(d2 <= s.lone[1])
}

impl Far {
    /// `points(cell, two)` gives position, weight and level of the points, two along the sides that
    /// `two` says and else one.
    pub fn new(mesh: &Mesh, forms: &[Vec<Form>], points: impl Fn(usize, [bool; 2]) -> Vec<([f64; 3], f64, usize)>, plane: impl Fn(usize, [f64; 3]) -> [f64; 2], near: impl Fn(usize) -> Vec<usize> + Sync) -> Self {
        let mut f = Self::default();
        let mut upto = 0;
        for (c, cell) in mesh.cells.iter().enumerate() {
            let side = |k: usize| (0..3).map(|i| (cell.v[k][i] - cell.v[0][i]).powi(2)).sum::<f64>().sqrt();
            // As in `points`: one point for sides below 0.35 of the distance, two up to all of it.
            let lens = match cell.shape {
                Shape::Tri => [cell.area.sqrt() * 1.5, 0.0],
                Shape::Wall => [side(1), 0.0],
                Shape::Rect => [side(1), side(3)],
            };
            let lone = lens.map(|l| (l / 0.35).powi(2));
            let mut site = Site { x: cell.center[0], y: cell.center[1], wall: cell.shape == Shape::Wall, form: f.div.len() as u32, forms: forms[c].len() as u32, lone, rules: Default::default() };
            for (k, r) in site.rules.iter_mut().enumerate() {
                *r = Rule { first: f.points.len() as u32, points: 0, values: f.values.len() as u32 };
                for (p, w, level) in points(c, [k & 1 == 1, k & 2 == 2]) {
                    f.points.push(Point { x: p[0], y: p[1], w, level: level as u32 });
                    let at = plane(c, p);
                    f.values.extend(forms[c].iter().map(|m| m.at(at)));
                    r.points += 1;
                }
            }
            f.div.extend(forms[c].iter().map(|m| m.div));
            f.basis.extend(forms[c].iter().map(|m| m.basis as u32));
            upto = forms[c].iter().map(|m| m.basis + 1).fold(upto, usize::max);
            f.upto.push(upto);
            f.sites.push(site);
        }
        // Up to two places for each cell, as walls have two points.
        let mut places: Vec<Vec<(u32, u32)>> = vec![];
        let mut groups: Vec<Group> = vec![];
        for (c, s) in f.sites.iter().enumerate() {
            let mut own = vec![];
            for (p, v) in f.at(s, 0).iter().zip(f.values(s, 0).chunks(s.forms.max(1) as usize)) {
                let level = p.level as usize;
                let g = groups.iter().position(|g| g.level == level).unwrap_or_else(|| {
                    groups.push(Group { level, wall: s.wall, x: vec![], y: vec![], cell: vec![], first: vec![0], pull: vec![] });
                    groups.len() - 1
                });
                let form = s.form as usize;
                own.push((g as u32, groups[g].x.len() as u32));
                let g = &mut groups[g];
                g.x.push(p.x);
                g.y.push(p.y);
                g.cell.push(c as u32);
                g.pull.extend(v.iter().enumerate().map(|(k, v)| Pull { basis: f.basis[form + k], f: [v[0] * p.w, v[1] * p.w], div: f.div[form + k] * p.w }));
                g.first.push(g.pull.len() as u32);
            }
            places.push(own);
        }
        f.groups = groups;
        let known: Vec<_> = (0..f.sites.len()).into_par_iter().map(|a| {
            let (sa, mut near) = (&f.sites[a], near(a));
            near.push(a);
            let mut finer = vec![];
            for (b, sb) in f.sites[..a].iter().enumerate() {
                let d2 = (sa.x - sb.x).powi(2) + (sa.y - sb.y).powi(2);
                let (ra, rb) = (rule(sa, d2), rule(sb, d2));
                if ra + rb > 0 && sb.forms > 0 && !near.contains(&b) {
                    finer.push((b as u32, ra as u8, rb as u8));
                }
            }
            let mut skip: Vec<_> = near.into_iter().chain(finer.iter().map(|x| x.0 as usize)).flat_map(|b| places[b].iter().copied()).collect();
            skip.sort_unstable();
            (finer, skip)
        }).collect();
        (f.finer, f.skip) = known.into_iter().unzip();
        f
    }

    /// Rows for cell `a` need this many columns for all cells up to it.
    pub fn upto(&self, a: usize) -> usize {
        self.upto[a]
    }

    /// Add the interactions of `a` with all cells before it that are not near to `sums`. Imaginary
    /// factors `zl` of the vector and `zc` of the scalar potential.
    pub fn add(&self, g: &Green, a: usize, zl: f64, zc: f64, buf: &mut Room, sums: &mut Sums) {
        let sa = &self.sites[a];
        for (p, one) in self.at(sa, 0).iter().zip(&mut sums.one) {
            let mut skip = self.skip[a].iter().peekable();
            for (i, group) in self.groups.iter().enumerate() {
                let count = group.cell.partition_point(|b| (*b as usize) < a);
                for from in (0..count).step_by(BATCH) {
                    let part = from..(from + BATCH).min(count);
                    let (r2, k) = (&mut buf.batch.r2, &mut buf.batch.k);
                    r2.clear();
                    r2.extend(group.x[part.clone()].iter().zip(&group.y[part.clone()]).map(|(x, y)| (p.x - x) * (p.x - x) + (p.y - y) * (p.y - y)));
                    k.resize(part.len(), [0.0; 4]);
                    g.kernels::<true>(g.slot(p.level as usize, group.level), r2, k);
                    while let Some((_, at)) = skip.next_if(|x| (x.0 as usize, x.1 as usize) < (i, part.end)) {
                        k[*at as usize - from] = [0.0; 4];
                    }
                    self.pull(sa, p, group, part, r2, k, one);
                }
                while skip.next_if(|x| x.0 as usize == i).is_some() {}
            }
        }
        for jobs in self.finer[a].chunks(BATCH / 4) {
            buf.batch.clear();
            buf.d.clear();
            for (b, ra, rb) in jobs {
                let sb = &self.sites[*b as usize];
                for p in self.at(sa, *ra as usize) {
                    for q in self.at(sb, *rb as usize) {
                        let (dx, dy) = (p.x - q.x, p.y - q.y);
                        buf.batch.push(g.slot(p.level as usize, q.level as usize), dx * dx + dy * dy);
                        buf.d.push(if sa.wall == sb.wall { [0.0; 2] } else { [dx, dy] });
                    }
                }
            }
            buf.batch.look_up::<true>(g);
            self.spread(sa, jobs, zl, zc, buf, sums);
        }
    }

    fn at(&self, s: &Site, r: usize) -> &[Point] {
        let r = &s.rules[r];
        &self.points[r.first as usize..(r.first + r.points) as usize]
    }

    fn values(&self, s: &Site, r: usize) -> &[[f64; 2]] {
        let r = &s.rules[r];
        &self.values[r.values as usize..(r.values + r.points * s.forms) as usize]
    }

    /// Add up what one point of `sa` sees at some points of a group: for each function both components
    /// of the field, in the direction in which those of `sa` are given, and the potential.
    #[allow(clippy::too_many_arguments)]
    fn pull(&self, sa: &Site, p: &Point, group: &Group, part: std::ops::Range<usize>, r2: &[f64], k: &[[f64; 4]], one: &mut [[f64; 6]]) {
        let ends = &group.first[part.start..=part.end];
        for (i, (r2, k)) in r2.iter().zip(k).enumerate() {
            let of = &group.pull[ends[i] as usize..ends[i + 1] as usize];
            let mut add = |x: &Pull, f: [f64; 2]| {
                let u = &mut one[x.basis as usize];
                *u = [u[0] + f[0] * k[2], u[1] + f[0] * k[3], u[2] + f[1] * k[2], u[3] + f[1] * k[3], u[4] + x.div * k[0], u[5] + x.div * k[1]];
            };
            if sa.wall == group.wall {
                of.iter().for_each(|x| add(x, x.f));
                continue;
            }
            // Zero where the pair is left out, as it may be at the same place.
            let r = if *r2 > 0.0 { 1.0 / r2.sqrt() } else { 0.0 };
            let (dx, dy) = ((p.x - group.x[part.start + i]) * r, (p.y - group.y[part.start + i]) * r);
            if sa.wall {
                of.iter().for_each(|x| add(x, [dx * x.f[0] + dy * x.f[1], 0.0]));
            } else {
                of.iter().for_each(|x| add(x, [-dx * x.f[0], -dy * x.f[0]]));
            }
        }
    }

    /// What the pairs in `buf` add, now that their kernels are known.
    fn spread(&self, sa: &Site, jobs: &[(u32, u8, u8)], zl: f64, zc: f64, buf: &Room, sums: &mut Sums) {
        let mut at = 0;
        for &(b, ra, rb) in jobs {
            let sb = &self.sites[b as usize];
            let (pa, pb) = (self.at(sa, ra as usize), self.at(sb, rb as usize));
            let part = sb.form as usize..(sb.form + sb.forms) as usize;
            let (vb, nb) = (self.values(sb, rb as usize), sb.forms as usize);
            let (db, bb) = (&self.div[part.clone()], &self.basis[part]);
            if ra == 0 {
                // Nearly all of them see `a` from the same few points, so its functions can wait.
                for one in &mut sums.one[..pa.len()] {
                    for (q, vb) in pb.iter().zip(vb.chunks_exact(nb)) {
                        let k = buf.batch.k[at].map(|k| k * q.w);
                        let (d, r) = (buf.d[at], if sa.wall == sb.wall { 1.0 } else { 1.0 / buf.batch.r2[at].sqrt() });
                        for ((f, div), j) in vb.iter().zip(db).zip(bb) {
                            let f = side(sa, sb, *f, d, r);
                            let u = &mut one[*j as usize];
                            *u = [u[0] + f[0] * k[2], u[1] + f[0] * k[3], u[2] + f[1] * k[2], u[3] + f[1] * k[3], u[4] + div * k[0], u[5] + div * k[1]];
                        }
                        at += 1;
                    }
                }
                continue;
            }
            let (va, na) = (self.values(sa, ra as usize), sa.forms as usize);
            let da = &self.div[sa.form as usize..][..na];
            for (p, va) in pa.iter().zip(va.chunks_exact(na)) {
                for (q, vb) in pb.iter().zip(vb.chunks_exact(nb)) {
                    let k = buf.batch.k[at].map(|k| k * p.w * q.w);
                    let (d, r) = (buf.d[at], if sa.wall == sb.wall { 1.0 } else { 1.0 / buf.batch.r2[at].sqrt() });
                    for ((f, div), j) in vb.iter().zip(db).zip(bb) {
                        let f = side(sa, sb, *f, d, r);
                        for (i, (g, e)) in va.iter().zip(da).enumerate() {
                            let (v, c) = (zl * (f[0] * g[0] + f[1] * g[1]), zc * div * e);
                            // Both factors are imaginary.
                            sums.add(i, *j as usize, c64::new(-(v * k[3] + c * k[1]), v * k[2] + c * k[0]));
                        }
                    }
                    at += 1;
                }
            }
        }
    }

    /// Add what has been summed up for cell `a` to the row of its function number `i`.
    pub fn finish(&self, a: usize, i: usize, zl: f64, zc: f64, sums: &Sums, row: &mut [c64]) {
        let sa = &self.sites[a];
        for ((p, f), one) in self.at(sa, 0).iter().zip(self.values(sa, 0).chunks_exact(sa.forms as usize)).zip(&sums.one) {
            let (x, y, c) = (f[i][0] * p.w * zl, f[i][1] * p.w * zl, self.div[sa.form as usize + i] * p.w * zc);
            for (r, u) in row.iter_mut().zip(one) {
                // Both factors are imaginary.
                *r += c64::new(-(x * u[1] + y * u[3] + c * u[5]), x * u[0] + y * u[2] + c * u[4]);
            }
        }
        for (_, j, z) in sums.rest.iter().filter(|e| e.0 == i as u32) {
            row[*j as usize] += *z;
        }
    }
}

/// A function of `b` in the direction in which that of `a` is given.
#[inline(always)]
fn side(a: &Site, b: &Site, f: [f64; 2], d: [f64; 2], r: f64) -> [f64; 2] {
    match (a.wall, b.wall) {
        (true, false) => [(d[0] * f[0] + d[1] * f[1]) * r, 0.0],
        (false, true) => [-d[0] * f[0] * r, -d[1] * f[0] * r],
        _ => f,
    }
}

/// Interactions of one cell with all others, before they are sorted into rows.
#[derive(Default)]
pub struct Sums {
    /// At each point of the cell's coarsest rule, which is one on sheets and two on walls, for each
    /// function of the board: both components of the field and the potential, real and imaginary.
    one: [Vec<[f64; 6]>; 2],
    /// Where that rule is not enough: function of the cell, of the board, and the entry.
    rest: Vec<(u32, u32, c64)>,
}

impl Sums {
    pub fn clear(&mut self, n: usize, points: usize) {
        for one in &mut self.one[..points] {
            one.clear();
            one.resize(n, [0.0; 6]);
        }
        self.rest.clear();
    }

    pub fn add(&mut self, i: usize, j: usize, z: c64) {
        self.rest.push((i as u32, j as u32, z));
    }
}
