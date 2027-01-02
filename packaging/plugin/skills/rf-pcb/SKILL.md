---
name: rf-pcb
description: Design and check RF copper on a PCB with the yaems tools, on KiCad and tscircuit boards or from scratch. Use for trace impedance, differential pairs, printed filters and couplers, matching networks, planar antennas, vias in a signal path, and voltage drop in power copper, and whenever someone names yaems.
---

`yaems` below is `npx -y @remdemango/yaems@0.3.1` in a shell. The tools `line`, `simulate`, `optimize`, `query` and `dc` are there over MCP.

**A board that exists**: do not copy its layout by hand, import it.

1. tscircuit first: `tsci export board.tsx -o board.circuit.json`, and import that file. KiCad: the `.kicad_pcb` itself.
2. `yaems import board.kicad_pcb` lists the nets. `yaems import board.kicad_pcb RF_IN ANT --band 2,3 -o rf.json` writes the copper, ports, R, L and C of two of them as a design. Name the nets on both sides of a series part. For an antenna add `--plane none --margin 200`, for `dc` add `--pads`, which prints where the pads are. `yaems import board.kicad_pcb --help` has the rest. It needs Python.
3. Read the guesses it prints, above all ports and stackup.
4. `simulate` the file with goals. The value of each part is a param with the name of the part, so `optimize` can take `"vary": ["L1", "C1"]` at once.
5. The board stays as it is. Put what you find into its source, and import again to check.

**A new layout**: read `yaems format`, the guide to designs, once. Start with `line` for the width of a 50 ohm trace or a pair. Write the layout as JSON with named `params` for every size that may need tuning, ports where signals enter, and `goals` with a band and a limit.

**Stackup**: results depend on it, so ask for that of the fab, and say so if you had to guess. Keep it in one file for all boards: `--stackup fab.json` in an import, `"stackup": "/full/path/fab.json"` in designs and `line`.

**Tuning**: send handles (`d_...`, `r_...`, `s_...`) with `set` instead of repeating a design. `fidelity: "sketch"` while the shape is still open. If a goal fails, `optimize` the few params that matter rather than guessing; a list in `set` compares versions side by side, such as values that are sold. Confirm with `design`, and before anyone orders boards with `signoff` and `vary_fab`: a filter that only passes with exact sizes fails in production.

**Limits**: read every warning in an answer, and pass on what it means. Laminate goes on forever in the model: antennas near a board edge really resonate 2 to 3% higher than shown. R, L and C are ideal. Connectors, enclosures, bond wires, chip antennas and active parts are outside what it can do; say so instead of forcing it. Use full paths to files.
