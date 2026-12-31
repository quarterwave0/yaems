# Using YAEMS

Installing without npm, the tools, the limits, KiCad boards, bug reports, and how far off the results are.

## Quick start

Download the archive for your system from the [releases](https://github.com/quarterwave0/yaems/releases) and unpack it where it can stay: `macos-arm64` (Apple silicon), `linux-x64` (glibc 2.35 or newer, such as Ubuntu 22.04 or Debian 12) or `windows-x64`. Then, in a terminal:

```
cd yaems-macos-arm64
./yaems simulate examples/patch.json
```

That is an antenna tuned too high (shortened here):

```
result r_db811f82, design d_2476d7ad | 5.2 to 6.4 GHz, design, 920 unknowns, 9 points
goals: 1/2 pass, 1 of these by less than this mesh may be off: confirm with fidelity signoff
S11 5.76-5.84 GHz <= -10 dB: FAIL worst -3.27 at 5.76
Eff1 5.76-5.84 GHz >= 65 %: PASS worst 65.9 at 5.76, but this mesh may be off by 1.4
to fix: optimize {"design": "d_2476d7ad", "vary": [params that matter]}
```

Fix it:

```
echo '{"design": "examples/patch.json", "vary": ["L", "inset"]}' | ./yaems optimize
```
```
L 12.5 -> 12.98, inset 4.2 -> 4.458 after 10 simulations
goals: 2/2 pass
S11 5.76-5.84 GHz <= -10 dB: PASS worst -14.92 at 5.84
Eff1 5.76-5.84 GHz >= 65 %: PASS worst 68.7 at 5.76
```

[docs/GUIDE.md](GUIDE.md) goes on from here with trace widths, a filter and a 5 V rail.

**If the system blocks it**: the programs are not signed. On a Mac, run `xattr -dr com.apple.quarantine .` in the unpacked folder. On Windows, run `Unblock-File yaems-windows-x64.zip` in PowerShell before unpacking; if SmartScreen still steps in, choose *More info*, then *Run anyway*. There the command is `.\yaems`, and the `echo` line needs PowerShell, not cmd.

Any other system: get [Rust](https://rustup.rs), run `cargo build --release`, and use `target/release/yaems`.

## Connect your agent

Claude Code, from the unpacked folder:

```
claude mcp add --scope user yaems -- "$PWD/yaems" mcp
```

Other MCP clients, in their JSON settings, with the full path:

```json
{"mcpServers": {"yaems": {"command": "/full/path/to/yaems", "args": ["mcp"]}}}
```

Start a new session and ask for something:

> Design a 50 ohm inset-fed patch for 5.8 GHz on 1.524 mm RO4350B, S11 below -10 dB from 5.76 to 5.84 GHz.

Two things help an agent along: full paths to design files, as relative ones start wherever the client started YAEMS, and the design guide, [docs/FORMAT.md](FORMAT.md), which `yaems format` also prints. Point it there if it gets stuck.

**Threads, GPU and memory.** By default a simulation takes all processor threads and, for large boards, the GPU: that of Apple silicon, or an NVIDIA card through its driver, with nothing else to install. A solve that needs more memory than is free is refused with a message, rather than slowing the whole machine down. To cap them further:

```
claude mcp add --scope user yaems -e YAEMS_THREADS=4 -e YAEMS_GPU=0 -e YAEMS_MEMORY=4 -- "$PWD/yaems" mcp
```

or `"env": {"YAEMS_THREADS": "4"}` in JSON settings. `YAEMS_MEMORY` is in GB for what one server solves at a time; calls that do not fit beside each other take turns. It goes by estimates, so allow some 0.3 GB more. Within the cap, each call can ask for less with `threads` and `gpu`.

## Tools

| Tool | What it answers |
|---|---|
| `line` | Impedance, loss, delay and crosstalk of microstrip, stripline, coplanar and differential lines, and the dimensions for a target impedance |
| `simulate` | S-parameters of traces, filters, couplers, vias, pours and planar antennas, with goals checked and variants compared. For antennas also efficiency, gain, beam and polarization |
| `optimize` | Values for the params you name, so that the goals are met with room to spare |
| `query` | Details of a stored result: values, input impedance, patterns, Touchstone files |
| `dc` | Voltage at each load of a supply rail, current per via, copper that is too narrow |

Three levels of `fidelity`: `sketch` to explore, `design` by default, and `signoff`, which refines the mesh until the result settles and states the error that is left.

Designs are plain JSON with named params. `yaems <tool> --help` lists the arguments, `yaems check board.json` finds mistakes and says what a simulation would take, or lacks. In scripts, the exit code tells whether there was an answer, not whether goals were met. A filter or an antenna takes seconds, a dense board minutes. `"dry_run": true` estimates time and memory first, and `max_s` (default 120) refuses what would take longer.

## What it is for, and what not

It is a 2.5D solver: flat copper on stacked layers, joined by vias. That covers traces, pairs, printed filters and couplers, matching networks of ideal R, L and C, pours, planar antennas, and voltage drop in power copper.

It does not do:

- **3D structures**: connectors, bond wires, cable, enclosures, chip antennas
- **Laminate that ends**: dielectric layers, and copper layers marked `plane`, go on forever sideways. So antennas at a board edge really resonate about 2 to 3% higher than shown, and up to 5% on boards we compared; tune them 2 to 3% low, and plan to trim the first board
- **Real parts**: R, L and C are ideal apart from `q`; no Touchstone models, transistors or time domain
- **Very large layouts**: up to 18,000 unknowns. Dense boards are simplified away from the signals, and the result says so

## From a KiCad board

`importers/kicad.py` cuts some nets out of a board file and writes them as a design: tracks, pads, pours, vias, stackup, ports at the pads, and R, L and C as parts. It needs only Python, not KiCad, and never changes the board.

The first line lists the nets, the second takes two of them:

```
python3 importers/kicad.py board.kicad_pcb
python3 importers/kicad.py board.kicad_pcb RF_IN ANT --band 2,3 -o rf.json
./yaems simulate rf.json
```

It prints every guess it made, such as which pads became ports. `--band` is the sweep in GHz; without it, `simulate` has to be given one. For an antenna near the board edge add `--plane none`.

It is a separate script on purpose: YAEMS itself knows no EDA suite, and any other tool can write the same JSON.

## Tell us what went wrong

```
./yaems report r_db811f82 "resonance is 200 MHz below what I measured"
```

This writes one file into the current folder with the design, the result, your note and the version. It sends nothing. **It holds your layout**, so look it over, then attach it to an [issue](https://github.com/quarterwave0/yaems/issues). The handle `r_...` is on the first line of a result; a design file works too, but then no result goes with it.

Most useful: a board you have measured, a wrong answer without a warning, an error that did not say what to do, and the point where your agent got stuck.

## How far to trust it

Compared with eleven published, measured boards at `design` fidelity. Sources and uncertainties are next to each case in [tests/measured](https://github.com/quarterwave0/yaems/tree/main/tests/measured).

| Measured | YAEMS is off by |
|---|---|
| Resonance of three 10 GHz patches | +0.1 to +2.2% |
| Corner frequencies of a stub low-pass filter | -1.0 to +1.4% |
| FR-4 ring resonator | +1.6% |
| Band-pass filter with four grounded resonators | +3.7% in centre, +5% in width |
| Crosstalk of coupled lines, 50 MHz to 5 GHz | -0.2 to -1.0 dB |
| Stepped low-pass filter | +5.0% crossover, -6.6% S11 dip |
| Patch on 75 um film, two versions | -1.1 and -2.3% |
| Inverted-F antennas at the edge of small boards | -1.2 to -5.1% |
| Bandwidth of antennas (three boards) | -42 to +28% |

Board material alone often varies by 1 to 2% in frequency. The error that `signoff` states covers the mesh only: it held on all 8 test boards that settled and that we could check against a much finer mesh with the current solver, and on 16 of 17 with an earlier one.

## Speed

Whole sweeps at `design`, first time, on an M4 Pro with other programs running:

| Board | Unknowns | Time |
|---|---|---|
| Patch antenna | 900 | 0.3 s |
| Five-pole filter | 1,000 | 0.5 s |
| USB pair, 0.1 to 7.5 GHz | 3,000 | 3 s |
| 2x2 patch array | 6,800 | 13 s |
| Wi-Fi module with ground pours and antenna | 10,700 | about 30 s, needs 3.7 GB |
| 4-layer digital board, two pairs | 15,800 | about 80 s, needs 8 GB |

The last two are what `dry_run` says beforehand; it was within a third of the time on the others. `line` and `dc` answer in under a second. `signoff` takes 3 to 30 times as long as `design`.

## Files it keeps

Results are cached in `~/.cache/yaems` (`%LOCALAPPDATA%\yaems` on Windows, or wherever `YAEMS_CACHE` points) and kept under 1 GB, or `YAEMS_CACHE_MB`. The oldest results go first; designs stay. YAEMS itself sends nothing anywhere. To remove it, delete that folder and the program, and run `claude mcp remove --scope user yaems`.

## Development

In the [repository](https://github.com/quarterwave0/yaems), `cargo test --release` runs the tests. How the mesh is made is in [MESHING.md](MESHING.md).

## License

[MIT](../LICENSE).
