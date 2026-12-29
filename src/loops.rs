//! Another basis for the same currents, for low frequencies. There, currents that circulate without
//! piling up charge cost far less voltage than others, and drown in the rounding of single
//! precision. Here they are unknowns of their own: loops around the corners of cells, and some
//! longer ones around holes and through vias. What remains are the currents of a tree of cells,
//! which all move charge.
use crate::mesh::Mesh;
use faer::{Mat, MatMut, c64};
use std::collections::HashMap;

/// Unknown `slot` stands for a sum of old ones, with signs. All others stay what they were.
struct Loop {
    slot: usize,
    sum: Vec<(usize, f64)>,
}

pub struct Loops(Vec<Loop>);

/// Edges between nodes, and for each node the edge towards the root of its tree.
struct Forest<'a> {
    ends: &'a [(usize, usize)],
    up: HashMap<usize, (usize, usize)>,
}

impl Forest<'_> {
    /// Grow trees over `edges`, breadth first, from `roots` on. Returns the edges left out.
    fn grow<'a>(ends: &'a [(usize, usize)], edges: &[usize], first: Option<usize>) -> (Forest<'a>, Vec<usize>) {
        let mut at: HashMap<usize, Vec<usize>> = HashMap::new();
        for e in edges {
            at.entry(ends[*e].0).or_default().push(*e);
            at.entry(ends[*e].1).or_default().push(*e);
        }
        let mut up: HashMap<usize, (usize, usize)> = HashMap::new();
        let mut used = std::collections::HashSet::new();
        for root in first.into_iter().chain(edges.iter().map(|e| ends[*e].0)) {
            if up.contains_key(&root) || !at.contains_key(&root) {
                continue;
            }
            up.insert(root, (root, usize::MAX));
            let mut queue = std::collections::VecDeque::from([root]);
            while let Some(n) = queue.pop_front() {
                for e in &at[&n] {
                    let to = ends[*e].0 + ends[*e].1 - n;
                    if to != n && !up.contains_key(&to) {
                        up.insert(to, (n, *e));
                        used.insert(*e);
                        queue.push_back(to);
                    }
                }
            }
        }
        let rest = edges.iter().copied().filter(|e| !used.contains(e)).collect();
        (Forest { ends, up }, rest)
    }

    /// Edge `e` and the way back through the tree.
    fn cycle(&self, e: usize) -> Vec<(usize, f64)> {
        let mut sum = vec![(e, 1.0)];
        let climb = |mut n: usize| {
            let mut way = vec![];
            while let (next, e) = self.up[&n] && e != usize::MAX {
                way.push((n, e));
                n = next;
            }
            way
        };
        // From the end of e to the root, and back down to its start, without what both share.
        let (mut out, mut back) = (climb(self.ends[e].1), climb(self.ends[e].0));
        while let (Some(a), Some(b)) = (out.last(), back.last()) && a.1 == b.1 {
            out.pop();
            back.pop();
        }
        sum.extend(out.iter().map(|(n, e)| (*e, if self.ends[*e].0 == *n { 1.0 } else { -1.0 })));
        sum.extend(back.iter().map(|(n, e)| (*e, if self.ends[*e].1 == *n { 1.0 } else { -1.0 })));
        sum
    }
}

impl Loops {
    pub fn new(mesh: &Mesh) -> Self {
        let plane = mesh.cells.len();
        let ends: Vec<(usize, usize)> = mesh.bases.iter().map(|b| (b.a.cell, b.b.map_or(plane, |h| h.cell))).collect();
        let all: Vec<usize> = (0..ends.len()).collect();
        let (tree, rest) = Forest::grow(&ends, &all, Some(plane));
        let place: HashMap<usize, usize> = rest.iter().enumerate().map(|(k, e)| (*e, k)).collect();
        // Bases next to each corner.
        let key = |p: &[f64; 3]| p.map(|x| (x * 1e5).round() as i64);
        let corners: Vec<Vec<[i64; 3]>> = mesh.cells.iter().map(|c| {
            let mut k: Vec<_> = c.v.iter().map(key).collect();
            k.sort_unstable();
            k.dedup();
            k
        }).collect();
        let mut near: std::collections::BTreeMap<[i64; 3], Vec<usize>> = Default::default();
        for (e, (a, b)) in ends.iter().enumerate() {
            for k in &corners[*a] {
                if *b == plane || corners[*b].contains(k) {
                    near.entry(*k).or_default().push(e);
                }
            }
        }
        // Take loops as long as they are independent: reduced by the ones before, on the edges
        // outside of the tree, something must remain. Its last edge becomes the loop's slot.
        let mut loops = vec![];
        let mut lead: Vec<Option<Vec<(usize, f64)>>> = vec![None; rest.len()];
        for edges in near.values() {
            let (local, extra) = Forest::grow(&ends, edges, None);
            for e in extra {
                let sum = local.cycle(e);
                let mut row: std::collections::BTreeMap<usize, f64> = sum.iter().filter_map(|(e, s)| Some((*place.get(e)?, *s))).collect();
                while let Some((last, v)) = row.last_key_value().map(|(k, v)| (*k, *v)) {
                    let Some(other) = &lead[last] else {
                        loops.push(Loop { slot: rest[last], sum });
                        lead[last] = Some(row.into_iter().map(|(k, x)| (k, x / v)).collect());
                        break;
                    };
                    for (k, x) in other {
                        let y = row.entry(*k).or_insert(0.0);
                        *y -= v * x;
                        if y.abs() < 1e-9 {
                            row.remove(k);
                        }
                    }
                }
            }
        }
        loops.extend(rest.iter().enumerate().filter(|(k, _)| lead[*k].is_none()).map(|(_, e)| Loop { slot: *e, sum: tree.cycle(*e) }));
        Self(loops)
    }

    /// T^T b, for a matrix or right-hand sides stored by columns.
    pub fn gather(&self, b: MatMut<'_, c64>) {
        crate::solve::par_columns(b, |_, col| {
            let new: Vec<c64> = self.0.iter().map(|l| l.sum.iter().map(|(e, s)| col[*e] * *s).sum()).collect();
            for (l, x) in self.0.iter().zip(new) {
                col[l.slot] = x;
            }
        });
    }

    /// T^T A T of a symmetric matrix, in place.
    pub fn change(&self, mut a: MatMut<'_, c64>) {
        use rayon::prelude::*;
        // Rows of the loops against all old unknowns. Columns of the others are done with that.
        self.gather(a.as_mut());
        let mut of = vec![usize::MAX; a.nrows()];
        self.0.iter().enumerate().for_each(|(k, l)| of[l.slot] = k);
        // Loops against loops.
        let high = 64;
        a.as_mut().par_row_chunks_mut(high).enumerate().for_each(|(k, mut rows)| {
            let at: Vec<usize> = (0..rows.nrows()).filter(|i| of[k * high + i] != usize::MAX).collect();
            if at.is_empty() {
                return;
            }
            let mut new = vec![c64::ZERO; at.len() * self.0.len()];
            for (l, out) in self.0.iter().zip(new.chunks_exact_mut(at.len())) {
                for (e, s) in &l.sum {
                    let col = rows.as_ref().col(*e).try_as_col_major().expect("matrices are stored by columns").as_slice();
                    out.iter_mut().zip(&at).for_each(|(o, i)| *o += col[*i] * *s);
                }
            }
            for (l, x) in self.0.iter().zip(new.chunks_exact(at.len())) {
                at.iter().zip(x).for_each(|(i, x)| rows[(*i, l.slot)] = *x);
            }
        });
        // Others against loops are the same as loops against others.
        let (mut slots, mut others) = (vec![], vec![]);
        for (j, col) in a.try_as_col_major_mut().expect("matrices are stored by columns").col_iter_mut().enumerate() {
            if of[j] == usize::MAX { others.push((j, &*col.as_slice_mut())) } else { slots.push((j, col.as_slice_mut())) }
        }
        slots.par_chunks_mut(8).for_each(|cols| {
            for (i, x) in &others {
                cols.iter_mut().for_each(|(j, col)| col[*i] = x[*j]);
            }
        });
    }

    /// Old unknowns from new ones: T x.
    pub fn spread(&self, x: &Mat<c64>) -> Mat<c64> {
        let mut old = x.clone();
        for c in 0..x.ncols() {
            self.0.iter().for_each(|l| old[(l.slot, c)] = c64::ZERO);
            for l in &self.0 {
                for (e, s) in &l.sum {
                    old[(*e, c)] += x[(l.slot, c)] * *s;
                }
            }
        }
        old
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::design::Design;
    use crate::spare::Spare;
    use crate::mesh::{Settings, build, regions};

    /// As many loops as there are ways around, none of which moves charge, on a board with a hole
    /// in the copper, vias to a plane and a port.
    #[test]
    fn loops_carry_no_charge() {
        let d = Design::parse(&serde_json::json!({
            "stackup": [{"copper":"top"},{"er":4.0,"h":0.5},{"copper":"gnd","plane":true}],
            "copper": [{"layer":"top","net":"GND","rect":[0,-4,20,4]},{"layer":"top","net":"GND","rect":[8,-1,12,1],"cut":true}],
            "vias": [{"at":[3,2],"drill":0.4,"net":"GND"},{"at":[17,-2],"drill":0.4,"net":"GND"}],
            "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"}]})).unwrap();
        let m = build(&d, &regions(&d)[0], &Settings { hmax: 1.5, wave: 40.0, strip: 0.1, barrel: 6, thrift: false }, &[]).unwrap();
        let l = Loops::new(&m);
        let mut slots: Vec<usize> = l.0.iter().map(|l| l.slot).collect();
        slots.sort_unstable();
        slots.dedup();
        assert_eq!(slots.len(), l.0.len());
        // All cells hang together through the plane: edges - nodes + 1.
        assert_eq!(l.0.len(), m.bases.len() - m.cells.len());
        for one in &l.0 {
            let mut charge = vec![0.0; m.cells.len()];
            for (e, s) in &one.sum {
                charge[m.bases[*e].a.cell] -= s;
                if let Some(b) = m.bases[*e].b {
                    charge[b.cell] += s;
                }
            }
            assert!(charge.iter().all(|c| *c == 0.0));
        }
        assert!(l.0.iter().map(|l| l.sum.len()).sum::<usize>() < 9 * l.0.len(), "loops should be short");
    }

    #[test]
    fn change_of_basis_keeps_the_answer() {
        let l = Loops(vec![Loop { slot: 1, sum: vec![(0, 1.0), (1, -1.0), (3, 1.0)] }, Loop { slot: 4, sum: vec![(1, 1.0), (4, 1.0)] }]);
        let a = Mat::from_fn(70, 70, |i, j| c64::new(if i == j { 9.0 } else { ((i * j) as f64).sin() * 0.1 }, 0.1 * (i + j) as f64 / 70.0));
        let b = Mat::from_fn(70, 2, |i, j| c64::new(i as f64, j as f64));
        let (mut a2, mut b2) = (a.clone(), b.clone());
        l.change(a2.as_mut());
        l.gather(b2.as_mut());
        assert!((&a2 - a2.transpose()).norm_l2() < 1e-12);
        let x = l.spread(&crate::solve::double(a2.as_ref(), &b2, &Spare::default()));
        assert!((&a * &x - &b).norm_l2() < 1e-9 * b.norm_l2());
    }
}
