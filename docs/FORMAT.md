# YAEMS design format

A design is one JSON object. Lengths are mm unless `"units"` is `"mil"`, `"um"` or `"in"`. x is right, y is up, origin anywhere.
Coordinates and sizes of copper, vias, parts and ports, part values and `widen` may be numbers or string expressions over `params`, e.g. `"w/2 + 0.1"` (`+ - * / ( )`). The stackup, `z0`, the sweep and goals take plain numbers.

```json
{
  "params": {"w": 0.34, "L": 20, "half": "L/2"},
  "stackup": [
    {"er": 3.5, "tand": 0.02, "h": 0.02, "mask": true},
    {"copper": "top", "t": 0.035},
    {"er": 4.3, "tand": 0.02, "at_ghz": 1, "h": 0.2},
    {"copper": "gnd", "t": 0.035, "plane": true}
  ],
  "copper": [
    {"layer": "top", "net": "RF", "path": [[0, 0], ["half", 0], ["half", 8]], "width": "w"},
    {"layer": "top", "net": "GND", "pour": true, "clear": 0.3, "rect": [-3, -5, 25, 12]}
  ],
  "vias": [{"along": [[0, 2], [8, 2]], "pitch": 1.5, "drill": 0.3, "pad": 0.6, "net": "GND"}],
  "parts": [{"name": "L1", "layer": "top", "from": [3, 0.5], "to": [3, 1.5], "l_nh": 2.7, "q": 40}],
  "ports": [{"id": 1, "at": [0, 0], "layer": "top", "ref": "gnd", "z0": 50}],
  "sweep": {"from_ghz": 1, "to_ghz": 6}
}
```

**stackup**: the layers from top to bottom, or `"fab.json"`, a file that holds this list or a design with it, or a handle `s_...`. A file saves repeating the stackup of your fab in every design; it is looked for beside the file that names it, then in the current folder, and results say which was used. Copper: `copper` (name), `t` (default 0.035 mm), `plane` (true = solid infinite ground, costs nothing to simulate; do not also draw it), `net` of a plane (default GND), `rough_um` (RMS). Dielectric: `er`, `h`, optional `tand`, `at_ghz`, `mask`. A mask layer goes outside the copper (first or last in the list) and coats it conformally: `h` over both laminate and copper.

**copper**: each entry has `layer` (a name or a list of names), usually a `net`, and exactly one of
- `path` (points) with `width`: square ends exactly at the end points, sharp mitred corners (chamfer a bend with an extra point)
- `rect` `[x0, y0, x1, y1]`
- `circle` `[x, y, radius]`
- `poly` (points)

`"cut": true` removes copper drawn earlier on that layer, pads and pours included, so cut first and draw pads after. `"pour": true` fills the outline but keeps `clear` (default 0.2) from copper and vias on other nets, and never fills the gap under a part. Where pours on different nets overlap, the later one wins.
Touching shapes on one layer connect. Different nets touching is an error, except through copper or a via marked `"tie": true`: use that where an antenna or stub is shorted to ground on purpose. Copper without a net counts as foreign to every pour.

**vias**: `drill` plus `at` for one, or `along` (points) and `pitch` for a row: it puts vias at both ends and every corner, and evenly between at no more than `pitch`. Optional `from`, `to` (default: outermost copper layers), `pad` (default 2 x drill), `net` (default: the net it lands on), `clear` (from the pad to other nets; default: the pour's, or 0.2 for a solid plane). Pads are drawn on the end layers and wherever the via meets copper of its net. A trace that ends inside a pad connects. A via joins every plane or pour it passes that has its net. A via on another net passes through a `plane` in a round hole of radius pad/2 + `clear`; the overlapping holes of a pair merge. So give a solid inner ground as `plane`: it is far faster to simulate than a drawn pour. Planes are endless and are joined only by the vias you draw, even on one net, so put ground vias beside a signal via that crosses two planes. Shapes and cuts drawn on a `plane` have no effect; for a special opening draw a pour. Ports may refer to different planes.

**parts**: ideal two-terminal parts bridging a gap between copper. `from` and `to` lie on facing copper edges. One of `r` (ohm), `l_nh`, `c_pf`; optional `q`. 0 pF is a capacitor that is not fitted, 0 ohm a link. To ground a part, draw a pad with a via.

**ports**: `at` lies on a copper edge, normally the end of a trace. Return is `ref` (the ground layer) or `to` (a point on a ground copper edge, same layer). In the middle of an edge a port uses the whole trace end; elsewhere it gets a stretch about as wide as the board is thick. `z0` (default 50) is its reference. Its own parasitics are calibrated out when it uses `ref`.

**sweep**: default band for `simulate`. The mesh follows `to_ghz`, so keep it close to what you need.

**goals**, **pairs**: optional; what `simulate` would otherwise take as arguments. A goal names a trace and a limit, with `from_ghz` and `to_ghz` (default: the ends of the band simulated):
- S-parameters, `max_db` or `min_db`: `{"s": "S21", "min_db": -1}`; with `pairs` `[[1, 2], [3, 4]]` (plus port, minus port) also `Sdd21`, `Scd21`
- `Eff1`, `Total1` with `min_pct`: radiated share of the power port 1 takes in, or of the power sent to it (mismatch and coupling included)
- `Gain1`, `Realized1` with `min_db` or `max_db`: gain in dBi, over the same two powers; at its peak, or `"toward": [theta, phi]`

**widen**: optional; how much wider all copper comes out than drawn, or narrower if negative. Every edge on the drawn layers moves by half of it: traces and pads get wider, gaps, slots and the holes in planes narrower. Drills stay. Ports and part ends go with the edge they sit on. A gap that closes is an error. `vary_fab` uses it; leave it out of a design you send to a factory.

**Antennas**: theta is the angle from straight up, phi runs from x towards y. The board is taken as endless sideways, and so is a layer marked `plane`: with one under the antenna nothing radiates below it. Draw the ground as copper when its size matters, as for an inverted-F antenna on a small board. Because of that, gain falls to nothing at the horizon: do not set gain goals at theta 90 or close to it. Power in surface waves is counted as lost. A real board has edges, and on a small one most of that power radiates or reflects there, so when the surface-wave share is large the real efficiency tends to be higher than shown and the pattern less even. Antennas at the edge of a board resonate higher than shown, as the laminate ends there: by 2 to 3% on two inverted-F boards, where a time-domain program compared the same board with and without its edges. So tune such an antenna 2 to 3% below the frequency you want, and still plan to trim the first board: on a ground this small the measuring cable alone can shift it by more.

**Warnings** point out copper that looks joined but is not: small gaps, vias and part ends that lead nowhere, ground pours without vias. They never stop a simulation; read them before trusting a result that looks wrong.

**dc**: optional; what the `dc` tool would otherwise take as arguments, all but `design` and `set`. The other tools ignore it.

**What gets simulated**: copper wired to ports or parts, everything near it, and anything long enough to resonate next to it, with fine cells near the signals and coarse ones elsewhere. On a board too large for that, whatever is a tenth of a wavelength or more from the signals is simplified: small empty holes are filled in and ground vias thinned out. The result says so, and is then less exact. Small unconnected copper further away is left out, and the result says so.

## Tool arguments

**simulate**
- `design`: a design, a path to one, or a handle `d_...`. Relative paths, also of exports, start where the server was started; use full ones over MCP. `set`: new param values, or a list of such sets to compare.
- `from_ghz`, `to_ghz`: the band, over the design's `sweep`. In GHz, 0.001 to 200. A design without a sweep keeps the first band given, or takes that of its goals with 10% around. Goals outside the band are not checked, and the result says so.
- `fidelity`: `sketch` (about 10 cells per wavelength), `design` (default, 18 or more), `signoff` (28 and up). Tune with the first, confirm with the last. `signoff` solves again on finer meshes until S moves by less than 0.005, or by less than 0.01 apart from a shift of up to 0.1% in frequency. It says how far off S may still be, and shows goals on the last two meshes. It takes 3 to 30 times as long as `design`. With a list of sets, and in `optimize`, it solves each version once, without this check, and says so.
- `vary_fab`: `true` to check whether the goals survive a factory that does not make the board exactly as drawn. It solves the board with copper wider and narrower, `er` high and low, laminate thick and thin, one at a time, then all three at once in all eight combinations. Between those it looks only where a resonance would pass a goal on its way, and solves the board there: `er high, 40% of the way`. All dielectrics but solder mask move together.
  - Needs goals that are met as drawn. Use it on the final design with `signoff`: the usual mesh only finds out what hurts which goal, and gives no verdict. At `signoff` whatever comes close is solved there, and each goal `holds`, `MISSES` or is `TOO CLOSE TO CALL`, when it is nearer to its limit than the mesh can tell. A goal that no change brings within reach of its limit, by what the usual mesh may be off for each, is judged on those `design` level values alone, and its line says so. Where `signoff` does not converge within the band of a goal, that goal gets no verdict. Five small boards took 4 to 8 times as long as `signoff` alone, so raise `max_s`.
  - A miss with one change at a time is a FAIL. One with several at once is reported beside it, as that is rarer: leave more margin if you build many.
  - Defaults, none of them your fab's figures: trace width +-0.025 mm, that is +-0.0125 mm for each edge (1 mil on 1 oz copper); with `tand` up to 0.005 `er` +-2% and thickness +-7.5%, as for RF laminates; else +-5% and +-10%. For FR-4 the 5% is our assumption and needs a laminate of known make: across all FR-4 it is 10% or more. Give your own as `{"width": 0.02, "er_pct": 3, "h_pct": 5}`, width in the units of the design; 0 leaves one out.
  - It is a range check. It does not say how many boards will pass.
  - Sweep a few percent beyond the goals, as a design without a `sweep` does by itself. A sweep that ends with them may settle on a coarser mesh, and then the margins are less certain.
  - To see one version in detail, query the `r_...` beside it.
- The error `signoff` states is about the mesh alone: it does not cover tolerances of the board (see `vary_fab`), nor the limits of the model listed here, such as laminates without edges.
- `max_s`: time allowed for the whole call, all sets of a list together; default 120. What is estimated to take longer is refused, and a sweep that runs out of time stops early and says so.
- `threads`, `gpu`: how much of the machine to use. By default all threads, and the GPU where it helps. On a 12-core laptop 4 threads gave about 3/4 of the speed and 8 nearly all of it, so give several calls at once a few each. S does not depend on it. Whoever runs the server can set a ceiling with the variables `YAEMS_THREADS`, `YAEMS_GPU=0` and `YAEMS_MEMORY` (GB for all solves of the server together, 0.5 at the least). Calls that do not fit beside each other take turns. A solve that needs more than 70% of the free memory by itself is refused.
- `dry_run`: only validate, with warnings, unknowns, and time and memory estimated for these threads.
- `goals`, `pairs`: as above; they replace those in the design and stay with the handle.
- A goal is a PASS or a FAIL by its worst point. The mesh may be off by more than a goal has to spare: at `signoff` that is `TOO CLOSE TO CALL` and no pass, at `sketch` and `design` the line says by how much.

**optimize**, to meet goals by changing params
- `design`, `goals`, `pairs`, `from_ghz`, `to_ghz`, `fidelity`, `max_s`, `threads`, `gpu`: as for simulate.
- `vary`: names of params that hold numbers, `["L", "inset"]`, within 30% of their present values, or `{"L": [18, 22]}` with bounds; one without any effect is left as it is and named; a value outside them starts at the nearest. Two to four that matter work best; do not include the width of a 50 ohm trace.
- Goals are worked on over bands widened by the frequency error of the mesh, so that a pass is a safe one. It stops at some 3 dB to spare, or when nothing improves. When one simulation takes over 3 s it settles for 0.5 dB, so set tighter goals if you need more. An S goal with `min_db` near 0 and an efficiency count in smaller steps.
- If no solution is near, it returns the point that meets most goals and says how far off the rest are. It moves the copper that is there; a filter with too few resonators needs another layout, not `optimize`.
- Reports how each goal's margin changes with +1% of each param, and with -1% where that is not simply the opposite, as at an optimum where both lose. That also serves as a tolerance check. Boards that are slow to simulate take one run per param first; tune those with `sketch`, then confirm.

**line**
- `stackup` (as in a design), `f_ghz`, and `units`, which holds for all lengths of the call.
- `lines`: each has `layer` (not a plane), `w` and an optional `name`; `s` makes it a pair, `gap` adds coplanar ground on both sides, `ref` names other planes than the nearest, `len` adds total loss, delay and crosstalk.
- To design, give `z0`, or `zdiff` for a pair, and set one of `w`, `s`, `gap` to `"?"`. With all dimensions given the target is ignored. `min`: smallest dimension to consider, default 0.05 mm.

**query**, on a result handle `r_...`
- `s`: traces by the names goals use. `at_ghz`: list of frequencies; or `from_ghz`, `to_ghz`, `points`. `format`: `db`, `db_deg`, or `z` for input impedance.
- `goals`, `pairs`: checked against the stored result.
- `export`: path of a Touchstone file, columns in order of port id, `points` frequencies (default 401) from `from_ghz` to `to_ghz` (default the whole band). A file of that name is replaced, and the answer says so. Where ports differ in `z0`, S in the file is referred to 50 ohm, as the format has one impedance for all, and the answer says so. A path ending in `.json` gets the design instead, with its present params; `result` may then also be a design handle `d_...`, which adds goals and pairs; a result does not know them.
- `pattern`: `at_ghz` with `port`, or with `drive` `[[port, amplitude, degrees], ...]`, each port once; `phi` planes (default 0 and 90), `step` in degrees, `export` to a CSV file.

**dc**, voltage drop with steady current. Needs no ports and no sweep. `set` is one object here, not a list.
- `terminals`: where current enters and leaves, each with `name`, `at`, `layer` and either `v` (held at this voltage) or `a` (amps drawn out of the copper; negative feeds in). `return` is the ground side of the same part on the same layer: 0 V for a source, the same current back for a load, which then reports the voltage it sees between the two. `at` and `return` may be lists of points: pins that the part joins inside, all on one net. Each piece of joined copper needs one terminal with `v`.
- `size` of a terminal: the soldered area, a diameter or `[w, h]`; all of it is at one voltage. Default: the smallest `rect`, `circle` or `poly` drawn there if it is at most 5 mm long and wide, else the via pad there, else a disc of 1 mm (or of the width of the trace, if less). Draw large copper areas as pours, or give `size`, or they count as pads. The ends of parts follow the same rule.
- `board` `[x0, y0, x1, y1]`: where layers marked `plane` end; default all copper and terminals plus 1 mm. They have a hole of radius pad/2 + `clear` for each via on another net, as in `simulate`. For a plane of another shape draw a pour.
- `temp_c`: of all copper, default 20; resistance rises 0.393% per degree. `plating_um`: copper in via holes, default 25, inside the `drill` diameter. `max_drop_mv`: checked at every load, on both ways together where `return` is given.
- Parts with `r` conduct, inductors are shorts (make one a part with `r` to count its resistance), capacitors are open.
- The mesh error is a bound, not a guess: the true value for this copper and these contacts lies within it. It does not cover the tolerance of copper thickness, often 10% or more.
- Heating is an estimate. For copper it is the lower of the IPC-2221 formula for a long trace and the most a short neck can reach when the copper at its ends cools it. For vias it is IPC-2221 for inner layers and the section of the barrel, the usual rule and a strict one. Heat from neighbours and parts is not counted, nor does heating raise the resistance: set `temp_c` for that.
