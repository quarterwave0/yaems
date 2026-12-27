# How copper becomes a mesh, and why this way

The code is in `src/mesh.rs`. The one rule: **a mesh never silently joins or parts copper.** What
cannot be meshed as drawn is an error that names the place, and if possible the mistake.

## Stages

1. **Outline.** Shapes, pours, clearances and holes are added and taken away in order. All corners go
   on a grid of 0.1 um, crossing edges are cut there, a constrained Delaunay triangulation holds them,
   and each area between edges is copper or not.
2. **Ease.** Jogs and round pads far finer than the cells get fewer corners.
3. **Spread.** Corners and edges closer than 3 um are moved apart until none are.
4. **Move edges.** Edges move outwards a little, for the thickness of the copper and for the charge
   that crowds at them.
5. **Triangulate.** Outline, strips along edges, tiles under traces, then a graded lattice of points.
   Points within 1 um count as one.
6. **Join.** Walls of vias and ports, and the gaps of parts, look up the edges they stand on.

## What went wrong

From random layouts and from nets of public KiCad boards:

| cause | stage | seen as |
|---|---|---|
| Necks and gaps under 1 um closed when points merged | 5, from what 1 and 2 left | came apart; two nets joined without a word |
| Copper that meets in one point | 5, from 1 | outlines cross |
| Flat triangles judged by their middle, which lies within rounding of an edge | 1 and 5 | a closed gap |
| Edges on both sides of a narrow gap, a spike or a notch moved past each other | 4 | outlines cross; a part shorted by its own pads |
| Clearances around round pads had teeth, and short legs of a trace stuck out | 1 | outlines cross |
| A node of the ground's edge in the middle of a port's cell | 6 | could not join the copper |
| The end of a part's line a hair outside the outline | 6 | an open port without a word; could not connect |
| A port's wall through copper of a layer between | 6 | could not join, or nothing, as luck had it |

Hardly any of it comes from the booleans or from the triangulation as such. Most comes from
later stages meeting features finer than they can tell apart.

## What others do

- **Snap rounding** puts all corners on a grid, but may leave a corner next to an edge at far less than
  the size of a grid cell. *Iterated* snap rounding goes on until every corner is at least half a cell from
  every edge that is not its own ([Halperin and Packer](https://www.cgl.cs.tau.ac.il/projects/iterated-snap-rounding/)).
  It does so by merging, so a narrow gap or neck closes.
- **Feature separation**: [Milenkovic and Sacks, 2019](https://arxiv.org/abs/1805.03252) move close features
  apart first and round after, so that rounding keeps the topology. They name minimum feature sizes in
  CAD models as a use of its own.
- **Snapping inside a triangulation**: [Zhang, 2023](https://repository.tudelft.nl/record/uuid:295f89f6-445b-4f3c-a764-cb78d7e9b825)
  finds close corners and edges of polygons with a constrained triangulation, and merges them.
- **Layout tools** simplify before they mesh: Cadence's EM assistant
  [removes dangling shapes, merges close ones and smooths steps](https://wyz569.github.io/virtuoso/doc/emAssistant/chap1a_tk_Specifying_Shape_Simplification_Options_for_IC_Layouts.html).
  Merging is a choice of the user there.

## What was chosen

**Clean the geometry once, to one tolerance, by moving apart.** `spread` is a feature separation in the
plane. It pushes each corner and edge that are too close away from each other, a few um at most, and
repeats until none are. Nothing is merged, so what is apart stays apart and what is one piece stays one,
and no later stage meets anything finer than it can tell apart. Merging, as in snap rounding, was turned
down because here a closed gap is a short.

Stage 4 may undo this, so it checks its own work: edges that come together take back their step until
none do. That must end, since nothing met before the step.

**The boolean stage stays.** It was compared with [`i_overlay`](https://github.com/iShape-Rust/iOverlay)
9.3 (MIT or Apache-2.0, pure Rust) on 1205 outlines of random layouts and 168 of real boards. The
edges lay within 0.4 um of each other on average for the worst outline, and 0.02 um on the real boards.
Where the count of pieces differed, ours had joined pieces that touch in the drawing, to
within 0.0004 um. So a library here would cure none of the faults above. It would also need one set of polygons for each pour,
since clearances take from one pour only. It remains the first choice should this stage ever be too slow.

**The triangulation stays.** [`spade`](https://docs.rs/crate/spade/latest) (MIT or Apache-2.0) has exact
predicates and has not been the cause of any fault. Its own refinement is not used, because strips along
edges and tiles under traces matter more to the result than the shape of triangles.

Not suitable: [Triangle](https://www.cs.cmu.edu/~quake/triangle.html) may not be part of commercial
products without a licence, and [Gmsh](https://gmsh.info/) is GPL.
[`clipper2-rust`](https://docs.rs/crate/clipper2-rust/latest) (BSL) would do what `i_overlay` does.

## How it is tested

- `copper_joins_as_drawn` meshes the smallest layout for each fault at every fidelity, and compares which copper
  is joined with the drawing.
