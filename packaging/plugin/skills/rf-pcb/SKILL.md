---
name: rf-pcb
description: Design and check RF copper on a PCB with the yaems tools. Use for trace impedance, differential pairs, printed filters and couplers, matching networks, planar antennas, vias in a signal path, and voltage drop in power copper.
---

1. Start with `line` for the width of a 50 ohm trace or a pair on the stackup of the fab. Its `s_...` handle replaces the stackup from then on.
2. Write the layout as JSON with named `params` for every size that may need tuning, ports where signals enter, and `goals` with a band and a limit. For all fields read `npx -y @remdemango/yaems@0.2.1 format` once before the first design.
3. `simulate` at `fidelity: "sketch"` while the shape is still open. If it misses, `optimize` the few params that matter rather than guessing; a list in `set` compares versions side by side.
4. Confirm with `design`, and before anyone orders boards with `signoff` and `vary_fab`: a filter that only passes with exact sizes fails in production.
5. Use full paths to files. Send handles (`d_...`, `r_...`) instead of repeating a design.

Read every warning in an answer, and pass on what it means. Laminate goes on forever in the model: antennas near a board edge resonate 2 to 3% higher than shown. Connectors, enclosures, bond wires and chip antennas are outside what it can do; say so instead of forcing it.

For a KiCad or tscircuit board, `npx -y @remdemango/yaems@0.2.1 import board.kicad_pcb RF_IN ANT -o rf.json` cuts nets out of it into a design. For tscircuit, give it the Circuit JSON that `tsci export board.tsx -o board.circuit.json` writes. Without nets it lists them, and `import board.kicad_pcb --help` shows all options. It needs Python.
