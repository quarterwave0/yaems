//! Finds copper that looks joined but is not. Works on the true outlines, so cuts and clearances
//! count. Everything here is a guess at what was meant, so it only ever warns.
use crate::design::{Design, P2, Return, area, inside};
use crate::stack::Layer;
use std::collections::BTreeMap;

/// Copper closer than this, mm, was probably meant to touch. Coupled lines keep more.
const NEAR: f64 = 0.1;
/// No board has a gap this small on purpose.
const TINY: f64 = 0.05;
/// A via this far off its trace was probably meant to hit it.
const MISS: f64 = 0.3;
/// A lone shape up to this size is a pad that lacks its trace or via, not an antenna or a stub.
const PAD: f64 = 3.0;

/// One closed outline: copper if its area is positive, else a hole.
struct Loop {
    layer: usize,
    pts: Vec<P2>,
    area: f64,
    lo: P2,
    hi: P2,
}

struct Edge<'a> {
    a: P2,
    b: P2,
    piece: usize,
    /// The shape that made it; none for a via pad.
    shape: Option<usize>,
    net: Option<&'a str>,
    pour: bool,
}

struct Groups(Vec<usize>);

impl Groups {
    fn of(&self, mut i: usize) -> usize {
        while self.0[i] != i {
            i = self.0[i];
        }
        i
    }
    fn join(&mut self, a: usize, b: usize) {
        let (a, b) = (self.of(a), self.of(b));
        self.0[a.max(b)] = a.min(b);
    }
}

/// Where a part or the ground side of a port lands.
struct End<'a> {
    what: String,
    at: P2,
    piece: usize,
    net: Option<&'a str>,
    part: bool,
}

#[derive(Clone, Default)]
struct Group {
    ports: Vec<u32>,
    ends: usize,
    /// Holds the ground side of a port, or a plane.
    ground: bool,
    plane: bool,
    /// Which gaps were closed to make it.
    gaps: Vec<usize>,
}

fn bounds(p: &[P2]) -> (P2, P2) {
    p.iter().fold(([f64::MAX; 2], [f64::MIN; 2]), |(l, h), q| ([l[0].min(q[0]), l[1].min(q[1])], [h[0].max(q[0]), h[1].max(q[1])]))
}

fn closest(p: P2, a: P2, b: P2) -> (f64, P2) {
    let d = [b[0] - a[0], b[1] - a[1]];
    let l2 = d[0] * d[0] + d[1] * d[1];
    let t = if l2 > 0.0 { (((p[0] - a[0]) * d[0] + (p[1] - a[1]) * d[1]) / l2).clamp(0.0, 1.0) } else { 0.0 };
    let q = [a[0] + t * d[0], a[1] + t * d[1]];
    ((q[0] - p[0]).hypot(q[1] - p[1]), q)
}

/// What cannot be as drawn, and what is probably not meant.
pub fn look(d: &Design) -> (Vec<String>, Vec<String>) {
    let mut wrong = vec![];
    let out = warnings(d, &mut wrong);
    (wrong, out)
}

fn warnings(d: &Design, wrong: &mut Vec<String>) -> Vec<String> {
    let mut out = vec![];
    let mut nets: Vec<&str> = d.shapes.iter().filter_map(|s| s.net.as_deref()).chain(d.vias.iter().filter_map(|v| v.net.as_deref())).chain((0..d.stack.0.len()).filter_map(|l| d.stack.plane_net(l))).collect();
    nets.sort_unstable();
    nets.dedup();
    for (i, a) in nets.iter().enumerate() {
        for b in nets[i + 1..].iter().filter(|b| b.eq_ignore_ascii_case(a)) {
            out.push(format!("nets \"{a}\" and \"{b}\" differ only in case and are kept apart; use one name if they are the same"));
        }
    }

    // Outlines of the drawn layers.
    let mut loops: Vec<Loop> = vec![];
    for layer in (0..d.stack.0.len()).filter(|l| matches!(d.stack.0[*l], Layer::Copper { plane: false, .. })) {
        // Copper that cannot be meshed is reported by the mesher.
        let Ok(found) = crate::mesh::outline(&d.layer_ops(layer), &[]) else { return out };
        loops.extend(found.into_iter().map(|pts| {
            let (lo, hi) = bounds(&pts);
            Loop { layer, area: area(&pts), lo, hi, pts }
        }));
    }
    // The innermost outline around a point decides.
    let piece = |layer: usize, p: P2| {
        let around = |l: &Loop| l.layer == layer && (0..2).all(|k| l.lo[k] <= p[k] && p[k] <= l.hi[k]) && inside(&l.pts, p);
        loops.iter().enumerate().filter(|l| around(l.1)).min_by(|a, b| a.1.area.abs().total_cmp(&b.1.area.abs())).filter(|l| l.1.area > 0.0).map(|l| l.0)
    };
    let shapes: Vec<(Vec<P2>, P2, P2)> = d.shapes.iter().map(|s| s.outline.polygon()).map(|p| (bounds(&p), p)).map(|((lo, hi), p)| (p, lo, hi)).collect();
    let mut edges: Vec<Edge> = vec![];
    for l in &loops {
        for (a, b) in l.pts.iter().zip(l.pts.iter().cycle().skip(1)) {
            let len = (b[0] - a[0]).hypot(b[1] - a[1]);
            if len == 0.0 {
                continue;
            }
            // Copper lies to the left.
            let p = [0.5 * (a[0] + b[0]) - 1e-3 * (b[1] - a[1]) / len, 0.5 * (a[1] + b[1]) + 1e-3 * (b[0] - a[0]) / len];
            let Some(piece) = piece(l.layer, p) else { continue };
            let made = |pour: bool| (0..shapes.len()).rev().find(|i| {
                let (s, (poly, lo, hi)) = (&d.shapes[*i], &shapes[*i]);
                s.layer == l.layer && !s.cut && s.pour.is_some() == pour && (0..2).all(|k| lo[k] <= p[k] && p[k] <= hi[k]) && inside(poly, p)
            });
            let shape = made(false).or_else(|| made(true));
            let net = match shape {
                Some(i) => d.shapes[i].net.as_deref(),
                None => d.vias.iter().find(|v| (v.at[0] - p[0]).hypot(v.at[1] - p[1]) < 0.51 * v.pad).and_then(|v| v.net.as_deref()),
            };
            edges.push(Edge { a: *a, b: *b, piece, shape, net, pour: shape.is_some_and(|i| d.shapes[i].pour.is_some()) });
        }
    }
    let at = |layer: usize, p: P2| edges.iter().filter(|e| loops[e.piece].layer == layer).min_by(|x, y| closest(p, x.a, x.b).0.total_cmp(&closest(p, y.a, y.b).0)).map(|e| (e.piece, e.net));

    for (what, layer, p) in d.ports.iter().map(|p| (format!("port {}", p.id), p.layer, p.at)).chain(d.parts.iter().flat_map(|p| [(format!("{} from", p.name), p.layer, p.from), (format!("{} to", p.name), p.layer, p.to)])) {
        match corner(&loops, layer, p) {
            Some(Some(m)) => wrong.push(format!("{what} at {} is on a corner of the copper; put it in the middle of the edge it connects to, such as {}", d.unit.at(p), d.unit.at(m))),
            Some(None) => wrong.push(format!("{what} at {} is on a sharp tip of the copper, which has no width to connect to; cut the tip off flat, as wide as what it connects to, and put it in the middle of that edge", d.unit.at(p))),
            None => {}
        }
    }
    for p in d.ports.iter() {
        let Return::Layer(back) = p.back else { continue };
        let h: f64 = d.stack.0[p.layer.min(back)..p.layer.max(back)].iter().map(|l| if let Layer::Diel { h, .. } = l { *h } else { 0.0 }).sum();
        if let Some(long) = side(&loops, p.layer, p.at).filter(|l| *l > 3.0 * h.max(0.25)) {
            out.push(format!("port {} takes all of the edge that it is in the middle of, {} long. To feed only the place where it sits, draw a short stub there and put the port at its end", p.id, d.unit.len(long)));
        }
    }

    // Join pieces and planes by vias, and then also by parts.
    let plane = |l: usize| loops.len() + l;
    let mut wired = Groups((0..loops.len() + d.stack.0.len()).collect());
    let mut met: Vec<Vec<usize>> = vec![];
    for v in &d.vias {
        let mut to: Vec<usize> = vec![];
        for l in (v.span.0..=v.span.1).filter(|l| matches!(d.stack.0[*l], Layer::Copper { .. })) {
            if d.stack.is_plane(l) {
                to.extend((d.stack.plane_net(l) == v.net.as_deref()).then_some(plane(l)));
            } else {
                to.extend(piece(l, v.at));
            }
        }
        to.windows(2).for_each(|w| wired.join(w[0], w[1]));
        met.push(to);
    }
    let mut all = Groups(wired.0.clone());
    // What lies between two ends, off the middle line on both sides, as they may sit on one edge:
    // whether any of it is bare, and the first copper that belongs to neither.
    let between = |l: usize, from: [f64; 2], to: [f64; 2], own: [usize; 2]| {
        let (e, len) = ([to[0] - from[0], to[1] - from[1]], (to[0] - from[0]).hypot(to[1] - from[1]).max(1e-9));
        let steps = (len / 0.02).ceil().clamp(2.0, 2000.0);
        let mut bare = false;
        for k in 1..steps as usize {
            let t = k as f64 / steps;
            let q = [from[0] + t * e[0], from[1] + t * e[1]];
            let beside = [1.0, -1.0].map(|s| piece(l, [q[0] - s * 0.005 * e[1] / len, q[1] + s * 0.005 * e[0] / len]));
            bare |= beside == [None, None];
            if let [Some(i), Some(j)] = beside && i == j && !own.contains(&i) {
                let net = at(l, q).and_then(|x| x.1).map_or(String::new(), |n| format!(" of net {n}"));
                return (bare, Some(format!("{net} at {} on {}", d.unit.at(q), d.stack.name(l))));
            }
        }
        (bare, None)
    };
    // Part ends and the ground points of ports.
    let mut ends: Vec<End> = vec![];
    for p in &d.parts {
        if let (Some(a), Some(b)) = (at(p.layer, p.from), at(p.layer, p.to)) {
            let (bare, over) = between(p.layer, p.from, p.to, [a.0, b.0]);
            if let Some(o) = over {
                wrong.push(format!("{} runs across other copper{o}, and a part cannot bridge copper. End that copper on both sides of it, or lead it around", p.name));
            }
            if a.0 == b.0 && !bare {
                out.push(format!("{} is shorted by the copper it sits on, with no gap between its ends at {} and {}", p.name, d.unit.at(p.from), d.unit.at(p.to)));
            }
            all.join(a.0, b.0);
            ends.push(End { what: format!("{} from", p.name), at: p.from, piece: a.0, net: a.1, part: true });
            ends.push(End { what: format!("{} to", p.name), at: p.to, piece: b.0, net: b.1, part: true });
        }
    }
    let mut ports: Vec<(u32, usize)> = vec![];
    let mut named: Vec<(u32, usize, Option<&str>)> = vec![];
    // Gaps that ports bridge.
    let mut fed: Vec<(usize, usize)> = vec![];
    for p in &d.ports {
        let Some(a) = at(p.layer, p.at) else { continue };
        ports.push((p.id, a.0));
        named.push((p.id, a.0, a.1));
        if let Return::Point(t) = p.back
            && let Some(b) = at(p.layer, t)
        {
            if let Some(o) = between(p.layer, p.at, t, [a.0, b.0]).1 {
                wrong.push(format!("port {} runs across other copper{o} on the way to its ground point, and a port cannot bridge copper. End that copper on both sides of it, or put \"to\" on the nearest edge of the ground beside it", p.id));
            }
            fed.push((a.0, b.0));
            ends.push(End { what: format!("port {} ground point", p.id), at: t, piece: b.0, net: b.1, part: false });
        }
    }
    let sum = |g: &Groups| {
        let mut out = vec![Group::default(); g.0.len()];
        (0..d.stack.0.len()).filter(|l| d.stack.is_plane(*l)).for_each(|l| out[g.of(plane(l))].plane = true);
        for e in &ends {
            let x = &mut out[g.of(e.piece)];
            x.ends += 1;
            x.ground |= !e.part;
        }
        ports.iter().for_each(|p| out[g.of(p.1)].ports.push(p.0));
        out
    };

    let before = out.len();
    gaps(d, &loops, &edges, &all, sum(&all), &fed, &mut out);
    // One net, but nothing that makes it one.
    if out.len() == before {
        for (k, a) in named.iter().enumerate() {
            if let Some(b) = named[..k].iter().find(|b| a.2.is_some() && a.2 == b.2)
                && all.of(a.1) != all.of(b.1)
                && apart(&edges, &loops, &all, a.2, [all.of(a.1), all.of(b.1)])
            {
                out.push(format!("ports {} and {} are both on net {}, but no copper, via or part joins them; add what is missing, or give them nets of their own if they are meant to be apart", b.0, a.0, a.2.unwrap()));
            }
        }
    }

    let groups = sum(&wired);
    let mut used = vec![false; loops.len()];
    edges.iter().filter(|e| e.shape.is_some()).map(|e| e.piece).chain(ends.iter().map(|e| e.piece)).chain(ports.iter().map(|p| p.1)).for_each(|p| used[p] = true);
    let mut lost = vec![];
    for (v, to) in d.vias.iter().zip(&met) {
        let home = to.first().map(|p| wired.of(*p));
        if home.is_some_and(|h| groups[h].plane) {
            continue;
        }
        let on: Vec<usize> = to.iter().copied().filter(|p| used[*p]).collect();
        if on.len() > 1 {
            continue;
        }
        let missed = edges.iter().filter(|e| !e.pour && e.shape.is_some() && (v.net.is_none() || e.net == v.net.as_deref()) && Some(wired.of(e.piece)) != home && (v.span.0..=v.span.1).contains(&loops[e.piece].layer))
            .map(|e| (closest(v.at, e.a, e.b).0 - v.pad / 2.0, e)).min_by(|a, b| a.0.total_cmp(&b.0)).filter(|m| m.0 < MISS);
        let what = format!("via at {}{}", d.unit.at(v.at), v.net.as_ref().map_or(String::new(), |n| format!(" ({n})")));
        lost.push(if let Some((gap, e)) = missed {
            format!("{what} misses the {}copper on {} by {}; move it onto that copper", e.net.map_or(String::new(), |n| format!("{n} ")), d.stack.name(loops[e.piece].layer), d.unit.len(gap.max(0.0)))
        } else if let Some(p) = on.first() {
            format!("{what} joins the copper on {} to nothing else; continue its net on another layer, or remove it", d.stack.name(loops[*p].layer))
        } else {
            format!("{what} touches no copper; bring a trace or pour of its net to it, or remove it")
        });
    }
    let more = lost.len().saturating_sub(4);
    out.extend(lost.into_iter().take(4));
    if more > 0 {
        out.push(format!("{more} more vias join nothing either"));
    }

    // Ground that is not grounded.
    let plane_of = |net: Option<&str>| (0..d.stack.0.len()).find_map(|l| d.stack.plane_net(l).filter(|n| Some(*n) == net).map(|n| (n, d.stack.name(l))));
    let mut told = vec![];
    for (k, s) in d.shapes.iter().enumerate().filter(|(_, s)| s.pour.is_some()) {
        let Some((net, plane)) = plane_of(s.net.as_deref()) else { continue };
        let mine: Vec<usize> = edges.iter().filter(|e| e.shape == Some(k)).map(|e| wired.of(e.piece)).collect();
        if !mine.is_empty() && !mine.iter().any(|r| groups[*r].plane) {
            out.push(format!("the {net} pour on {} is not joined to plane \"{plane}\"; add vias on net {net}", d.stack.name(s.layer)));
            told.extend(mine);
        }
    }
    for e in &ends {
        let r = wired.of(e.piece);
        if groups[r].plane || told.contains(&r) {
            continue;
        }
        if let Some((net, plane)) = plane_of(e.net) {
            out.push(format!("{} lands on {net} copper that is not joined to plane \"{plane}\"; add a via on net {net}", e.what));
            told.push(r);
        } else if e.part && groups[r].ends == 1 && groups[r].ports.is_empty() {
            let (lo, hi) = bounds(&loops.iter().enumerate().filter(|(i, l)| l.area > 0.0 && wired.of(*i) == r).flat_map(|(_, l)| [l.lo, l.hi]).collect::<Vec<_>>());
            // A pad with a trace to it is wired to something that was not drawn, such as a chip.
            let mut made: Vec<usize> = edges.iter().filter(|x| wired.of(x.piece) == r).filter_map(|x| x.shape).collect();
            made.sort_unstable();
            made.dedup();
            if made.len() < 2 && (hi[0] - lo[0]).max(hi[1] - lo[1]) < PAD {
                out.push(format!("{} at {} lands on copper that leads nowhere else; add the missing trace, or a via to ground", e.what, d.unit.at(e.at)));
            }
        }
    }
    out
}

/// Whether two groups of copper on one net are too far apart to be coupled on purpose, with nothing
/// else of that net that could couple them.
fn apart(edges: &[Edge], loops: &[Loop], all: &Groups, net: Option<&str>, groups: [usize; 2]) -> bool {
    let of = |g: usize| edges.iter().filter(move |e| all.of(e.piece) == g);
    edges.iter().all(|e| e.pour || e.net != net || groups.contains(&all.of(e.piece)))
        && of(groups[0]).all(|a| of(groups[1]).filter(|b| loops[a.piece].layer == loops[b.piece].layer).all(|b| {
            [(a.a, b), (a.b, b), (b.a, a), (b.b, a)].into_iter().all(|(p, e)| closest(p, e.a, e.b).0 > 0.5)
        }))
}

/// Whether a point is on a corner, and then the middle of the shorter edge there, if it is one where an
/// edge ends and not a tip. A connection fits well on blunt ones, as of a pad with six or eight sides.
fn corner(loops: &[Loop], layer: usize, p: P2) -> Option<Option<P2>> {
    loops.iter().filter(|l| l.layer == layer).find_map(|l| {
        let n = l.pts.len();
        let i = (0..n).find(|i| (l.pts[*i][0] - p[0]).hypot(l.pts[*i][1] - p[1]) < 1e-3)?;
        let (a, b) = (l.pts[(i + n - 1) % n], l.pts[(i + 1) % n]);
        let (u, v) = ([p[0] - a[0], p[1] - a[1]], [b[0] - p[0], b[1] - p[1]]);
        let along = (u[0] * v[0] + u[1] * v[1]) / (u[0].hypot(u[1]) * v[0].hypot(v[1]));
        let q = if u[0].hypot(u[1]) < v[0].hypot(v[1]) { a } else { b };
        (along < 0.2).then_some((along > -0.2).then_some([0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])]))
    })
}

/// The length of the edge around a point in its middle, if both edges next to it are shorter: the side
/// of a trace, and not its end.
fn side(loops: &[Loop], layer: usize, p: P2) -> Option<f64> {
    loops.iter().filter(|l| l.layer == layer).find_map(|l| {
        let n = l.pts.len();
        let len = |i: usize| { let (a, b) = (l.pts[i % n], l.pts[(i + 1) % n]); (b[0] - a[0]).hypot(b[1] - a[1]) };
        let i = (0..n).find(|i| closest(p, l.pts[*i], l.pts[(i + 1) % n]).0 < 0.01)?;
        let (a, b) = (l.pts[i], l.pts[(i + 1) % n]);
        let off = (0.5 * (a[0] + b[0]) - p[0]).hypot(0.5 * (a[1] + b[1]) - p[1]);
        (off < 0.02 * len(i) + 0.02 && len(i) > len(i + n - 1) && len(i) > len(i + 1)).then(|| len(i))
    })
}

/// Small gaps in copper that ports or parts use.
fn gaps(d: &Design, loops: &[Loop], edges: &[Edge], g: &Groups, mut groups: Vec<Group>, fed: &[(usize, usize)], out: &mut Vec<String>) {
    // Traces run close to ground everywhere, so ground is no way from one port to another.
    let mut e: Vec<(&Edge, usize)> = edges.iter().map(|e| (e, g.of(e.piece))).filter(|(_, r)| !(groups[*r].ports.is_empty() && (groups[*r].plane || groups[*r].ground))).collect();
    let span = |e: &Edge, k: usize| (e.a[k].min(e.b[k]), e.a[k].max(e.b[k]));
    e.sort_by(|a, b| span(a.0, 0).0.total_cmp(&span(b.0, 0).0));
    let mut found: BTreeMap<(usize, usize), (f64, P2, usize)> = BTreeMap::new();
    for (i, (a, ra)) in e.iter().enumerate() {
        for (b, rb) in e[i + 1..].iter().take_while(|b| span(b.0, 0).0 <= span(a, 0).1 + NEAR) {
            let same = a.net == b.net || !a.pour && !b.pour && (a.net.is_none() || b.net.is_none());
            // Pours keep clear on purpose, and leave crumbs of themselves.
            if ra == rb || !same || a.pour && (b.pour || a.net.is_none()) || b.pour && b.net.is_none() || loops[a.piece].layer != loops[b.piece].layer {
                continue;
            }
            let ((l, h), (m, n)) = (span(a, 1), span(b, 1));
            if m > h + NEAR || l > n + NEAR {
                continue;
            }
            let best = [(a.a, b), (a.b, b), (b.a, a), (b.b, a)].map(|(p, e)| (closest(p, e.a, e.b), p)).into_iter().min_by(|x, y| x.0.0.total_cmp(&y.0.0)).unwrap();
            let ((gap, q), p) = best;
            let key = (*ra.min(rb), *ra.max(rb));
            if gap < NEAR - 1e-6 && !fed.iter().any(|f| (g.of(f.0).min(g.of(f.1)), g.of(f.0).max(g.of(f.1))) == key) && found.get(&key).is_none_or(|f| gap < f.0) {
                found.insert(key, (gap, [0.5 * (p[0] + q[0]), 0.5 * (p[1] + q[1])], loops[a.piece].layer));
            }
        }
    }
    // Close them from the smallest up, and see which first brings two lone ports together. A trace
    // that has both its ports only runs beside its neighbour.
    let mut found: Vec<_> = found.into_iter().collect();
    found.sort_by(|a, b| a.1.0.total_cmp(&b.1.0));
    let tell = |k: usize| {
        let (gap, p, l) = found[k].1;
        if gap < 1e-3 { format!("copper that only meets at a point at {} on {}", d.unit.at(p), d.stack.name(l)) } else { format!("gap of {} at {} on {}", d.unit.len(gap), d.unit.at(p), d.stack.name(l)) }
    };
    let mut near = Groups((0..groups.len()).collect());
    let mut told = vec![];
    for (k, ((a, b), _)) in found.iter().enumerate() {
        let (a, b) = (near.of(*a), near.of(*b));
        if a == b || groups[a].ports.len() + groups[b].ports.len() > 2 || groups[a].ports.len() > 1 || groups[b].ports.len() > 1 {
            continue;
        }
        let mut sum = groups[a].clone();
        sum.ports.extend(&groups[b].ports);
        sum.gaps.extend(groups[b].gaps.iter().copied().chain([k]));
        sum.ends += groups[b].ends;
        if sum.ports.len() == 2 {
            sum.ports.sort_unstable();
            out.push(format!("ports {} and {} are not joined: {}; make the copper overlap if they should be", sum.ports[0], sum.ports[1], sum.gaps.iter().take(3).map(|k| tell(*k)).collect::<Vec<_>>().join(", ")));
            told.extend(&sum.gaps);
        }
        near.join(a, b);
        groups[near.of(a)] = sum;
    }
    let live = |r: usize| groups[near.of(r)].ports.len() + groups[near.of(r)].ends > 0;
    out.extend((0..found.len()).filter(|k| !told.contains(k) && found[*k].1.0 < TINY && (live(found[*k].0.0) || live(found[*k].0.1))).take(4).map(|k| format!("copper is not joined: {}; make it overlap, or widen the gap if it is meant", tell(k))));
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::{Value, json};

    fn check(copper: Value, vias: Value, parts: Value) -> String {
        let v = json!({"stackup": [{"copper":"top"},{"er":4.3,"h":0.8},{"copper":"gnd","plane":true}], "copper": copper, "vias": vias, "parts": parts,
            "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[20,0],"layer":"top","ref":"gnd"}]});
        let (errors, warnings) = Design::parse(&v).unwrap().problems();
        assert!(errors.is_empty(), "{errors:?}");
        warnings.join("; ")
    }

    #[test]
    fn copper_that_is_not_joined() {
        let line = |x0: f64, x1: f64| json!({"layer":"top","net":"RF","path":[[x0,0],[x1,0]],"width":1.5});
        let has = |w: String, want: &str| assert!(if want.is_empty() { w.is_empty() } else { w.contains(want) }, "{want}: {w}");
        let (no, whole) = (|| json!([]), line(0.0, 20.0));
        has(check(json!([line(0.0, 9.98), line(10.0, 20.0)]), no(), no()), "ports 1 and 2 are not joined: gap of 0.02 mm at (9.99, ");
        // Through a piece between them, both gaps count.
        has(check(json!([line(0.0, 4.98), line(5.0, 9.97), line(10.0, 20.0)]), no(), no()), "gap of 0.02 mm at (4.99, -0.75) on top, gap of 0.03 mm at (9.985, -0.75) on top");
        // Coupled on purpose, bridged by a part, or whole.
        has(check(json!([line(0.0, 9.9), line(10.0, 20.0)]), no(), no()), "");
        has(check(json!([line(0.0, 9.95), line(10.0, 20.0)]), no(), json!([{"layer":"top","from":[9.95,0],"to":[10,0],"r":0}])), "");
        has(check(json!([whole]), no(), no()), "");
        // Two lines of a tight pair without net names have both their ends.
        let v = json!({"stackup": [{"copper":"top"},{"er":4.3,"h":0.1},{"copper":"gnd","plane":true}],
            "copper": [{"layer":"top","path":[[0,0],[9,0]],"width":0.1},{"layer":"top","path":[[0,0.18],[9,0.18]],"width":0.1}],
            "ports": [{"id":1,"at":[0,0],"layer":"top","ref":"gnd"},{"id":2,"at":[0,0.18],"layer":"top","ref":"gnd"},{"id":3,"at":[9,0],"layer":"top","ref":"gnd"},{"id":4,"at":[9,0.18],"layer":"top","ref":"gnd"}]});
        has(Design::parse(&v).unwrap().problems().1.join("; "), "");

        let via = |y: f64, net: &str| json!([{"at":[10,y],"drill":0.3,"pad":0.6,"net":net}]);
        let more = |x: Value| json!([whole, x]);
        has(check(json!([whole]), via(5.0, "RF"), no()), "via at (10, 5) (RF) touches no copper");
        has(check(json!([whole]), via(1.1, "RF"), no()), "misses the RF copper on top by 0.05 mm");
        let pour = json!({"layer":"top","net":"GND","pour":true,"rect":[-5,-10,25,10]});
        has(check(more(pour.clone()), no(), no()), "the GND pour on top is not joined to plane \"gnd\"");
        has(check(more(pour.clone()), via(5.0, "GND"), no()), "");
        has(check(more(pour), via(5.0, "gnd"), no()), "nets \"GND\" and \"gnd\" differ only in case");
        let shunt = json!([{"name":"C1","layer":"top","from":[10,0.75],"to":[10,1.5],"c_pf":1}]);
        let pad = |net: &str| json!({"layer":"top","net":net,"rect":[9,1.5,11,3]});
        has(check(more(pad("X")), no(), shunt.clone()), "C1 to at (10, 1.5) lands on copper that leads nowhere else");
        has(check(more(pad("GND")), no(), shunt.clone()), "C1 to lands on GND copper that is not joined to plane \"gnd\"");
        has(check(more(pad("GND")), via(2.2, "GND"), shunt), "");
    }

    /// Layouts that are no fault of the mesh, or do nothing, or are not what they seem.
    #[test]
    fn what_cannot_be_meant_is_said() {
        let look = |copper: Value, ports: Value, parts: Value| {
            let v = json!({"stackup": [{"copper":"top"},{"er":4.3,"h":0.8},{"copper":"gnd","plane":true},{"er":4.3,"h":0.8},{"copper":"bot"}], "copper": copper, "parts": parts, "ports": ports});
            let (e, w) = Design::parse(&v).unwrap().problems();
            format!("{} | {}", e.join("; "), w.join("; "))
        };
        let line = |l: &str, x0: f64, x1: f64, net: &str| json!({"layer":l,"net":net,"path":[[x0,0],[x1,0]],"width":1.5});
        let port = |id: u32, l: &str, x: f64, y: f64| json!({"id":id,"at":[x,y],"layer":l,"ref":"gnd"});
        let ends = json!([port(1, "top", 0.0, 0.0), port(2, "top", 20.0, 0.0)]);
        let part = |a: [f64; 2], b: [f64; 2]| json!([{"name":"R1","layer":"top","from":a,"to":b,"r":0}]);
        // A jumper over a trace, and over nothing.
        let halves = [line("top", 0.0, 9.0, "A"), line("top", 11.0, 20.0, "B")];
        let over = json!([halves[0], halves[1], {"layer":"top","net":"M","path":[[10,-5],[10,5]],"width":0.3}]);
        assert!(look(over, ends.clone(), part([9.0, 0.0], [11.0, 0.0])).starts_with("R1 runs across other copper of net M at (9.8"));
        assert_eq!(look(json!(halves), ends.clone(), part([9.0, 0.0], [11.0, 0.0])), " | ");
        // A port over a trace, and over nothing.
        let across = json!([port(1, "top", 0.0, 0.0), {"id":2,"at":[9,0],"layer":"top","to":[11,0]}]);
        let pad = json!({"layer":"top","net":"GND","path":[[11,0],[20,0]],"width":1.5});
        let mid = json!({"layer":"top","net":"M","path":[[10,-5],[10,5]],"width":0.3});
        assert!(look(json!([halves[0], pad, mid]), across.clone(), json!([])).starts_with("port 2 runs across other copper of net M at (9.8"));
        assert!(!look(json!([halves[0], pad]), across, json!([])).contains("runs across"));
        // A part along the side of one trace, and across a slot in it.
        let whole = line("top", 0.0, 20.0, "A");
        assert!(look(json!([whole]), ends.clone(), part([10.0, 0.75], [12.0, 0.75])).starts_with(" | R1 is shorted by the copper"));
        let slot = json!([whole, {"layer":"top","cut":true,"rect":[10,-0.2,11,2]}]);
        assert_eq!(look(slot, ends.clone(), part([10.0, 0.5], [11.0, 0.5])), " | ");
        // One net in two pieces, on two layers or far apart.
        for (l, x) in [("bot", 10.0), ("top", 11.0)] {
            let t = look(json!([line("top", 0.0, 10.0, "A"), line(l, x, 20.0, "A")]), json!([port(1, "top", 0.0, 0.0), port(2, l, 20.0, 0.0)]), json!([]));
            assert!(t.starts_with(" | ports 1 and 2 are both on net A, but"), "{t}");
        }
        // Ports on a corner and on a side.
        assert!(look(json!([whole]), json!([port(1, "top", 0.0, 0.0), port(2, "top", 20.0, 0.75)]), json!([])).starts_with("port 2 at (20, 0.75) is on a corner of the copper; put it in the middle of the edge it connects to, such as (20, 0)"));
        assert!(look(json!([whole]), json!([port(1, "top", 0.0, 0.0), port(2, "top", 10.0, 0.75)]), json!([])).starts_with(" | port 2 takes all of the edge that it is in the middle of, 20 mm long"));
    }

    /// A part fits on the blunt corner of a pad, not on a sharp tip; and copper without a net joins
    /// others through vias too.
    #[test]
    fn corners_blunt_and_sharp() {
        let mut v = json!({"stackup": [{"copper": "top"}, {"er": 4.3, "h": 0.5}, {"copper": "gnd", "plane": true}, {"er": 4.3, "h": 0.5}, {"copper": "bot"}], "copper": [{"layer": "top", "path": [[0, 0], [9, 0]], "width": 0.3, "net": "A"}, {"layer": "top", "net": "A", "poly": [[8.7, 0], [8.85, 0.26], [9.15, 0.26], [9.3, 0], [9.15, -0.26], [8.85, -0.26]]}, {"layer": "top", "net": "B", "poly": [[9.7, 0], [9.85, 0.26], [10.15, 0.26], [10.3, 0], [10.15, -0.26], [9.85, -0.26]]}, {"layer": "top", "path": [[10, 0], [20, 0]], "width": 0.3, "net": "B"}], "ports": [{"id": 1, "at": [0, 0], "layer": "top", "ref": "gnd"}, {"id": 2, "at": [20, 0], "layer": "top", "ref": "gnd"}], "parts": [{"name": "C1", "layer": "top", "from": [9.3, 0], "to": [9.7, 0], "c_pf": 1}], "vias": [], "sweep": {"from_ghz": 1, "to_ghz": 3}});
        let look = |v: &Value| Design::parse(v).unwrap().problems().0.join(" | ");
        assert_eq!(look(&v), "");
        v["copper"][1]["poly"] = json!([[8.7, 0.3], [9.3, 0], [8.7, -0.3]]);
        assert!(look(&v).contains("C1 from at (9.3, 0) is on a sharp tip"), "{}", look(&v));
        let short = json!({"stackup": [{"copper": "top"}, {"er": 4.3, "h": 0.5}, {"copper": "gnd", "plane": true}, {"er": 4.3, "h": 0.5}, {"copper": "bot"}], "copper": [{"layer": "top", "path": [[0, 0], [10, 0]], "width": 1, "net": "A"}, {"layer": "top", "rect": [9.5, -0.5, 12, 0.5]}, {"layer": "bot", "rect": [11, -0.5, 14, 0.5]}, {"layer": "bot", "path": [[13.5, 0], [20, 0]], "width": 1, "net": "B"}], "ports": [{"id": 1, "at": [0, 0], "layer": "top", "ref": "gnd"}, {"id": 2, "at": [20, 0], "layer": "bot", "ref": "gnd"}], "parts": [], "vias": [{"at": [11.5, 0], "drill": 0.3}], "sweep": {"from_ghz": 1, "to_ghz": 3}});
        assert!(look(&short).contains("which has no net, joins A and B"), "{}", look(&short));
    }

    /// Working boards, all without a word.
    #[test]
    fn test_boards_are_quiet() {
        for dir in ["tests/boards", "tests/measured"] {
            for b in std::fs::read_dir(dir).unwrap().map(|b| b.unwrap().path().join("design.json")).filter(|p| p.exists()) {
                let mut v = crate::design::read(b.to_str().unwrap()).unwrap();
                ["goals", "pairs"].iter().for_each(|k| drop(v.as_object_mut().unwrap().remove(*k)));
                let (errors, warnings) = Design::parse(&v).unwrap().problems();
                assert!(errors.is_empty() && warnings.is_empty(), "{b:?}: {errors:?} {warnings:?}");
            }
        }
    }
}
