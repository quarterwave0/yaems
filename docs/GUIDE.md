# Three worked examples

Run them from the unpacked folder. Outputs are real, shortened where it says `...`. The full format is in [FORMAT.md](FORMAT.md).

## 1. Trace widths on a 4-layer board

[examples/lines.json](../examples/lines.json) holds a stackup, a frequency and three lines. Give the target and put `"?"` where you want the answer:

```json
"lines": [
  {"name": "single", "layer": "top", "w": "?", "z0": 50},
  {"name": "pair", "layer": "top", "w": "?", "s": 0.15, "zdiff": 100},
  {"name": "with ground beside it", "layer": "top", "w": "?", "gap": 0.15, "z0": 50}
]
```
```
./yaems line examples/lines.json
```
```
stackup s_e576a823, 2.5 GHz, mm
single: w 0.1833 -> Z0 50.0 ohm +-0.1% | eeff 3.149, quarter-wave 16.89 mm | loss 0.01147 dB/mm (41% copper) | ohm/mm: dw -135 | ref gnd
pair: w 0.124, s 0.15 -> Zdiff 100.0, ... | ohm/mm: dw -305, ds +145 | ref gnd
with ground beside it: w 0.1607, gap 0.15 -> Z0 50.0 ohm +-0.1% | ...
```

`ohm/mm` is the tolerance check: etch the single trace 0.02 mm too narrow and it gains 0.02 x 135 = 2.7 ohm. `s_e576a823` stands for the stackup in later calls.

## 2. A low-pass filter with real part values

[examples/lowpass.json](../examples/lowpass.json) is a five-part filter with its pads, traces and ground vias. The part values are params, and the goals are in the file: pass up to 2 GHz, stop from 4.8 GHz.

```
./yaems simulate examples/lowpass.json
```
```
goals: 2/3 pass
S21 0.1-2 GHz >= -1.5 dB: PASS worst -0.62 at 1.009
S11 0.1-2 GHz <= -12 dB: FAIL worst -10.39 at 0.8937
S21 4.8-6 GHz <= -30 dB: PASS worst -59.39 at 6
```

Let it look for better values, here within bounds:

```
echo '{"design": "examples/lowpass.json", "vary": {"c1": [0.5, 3], "l1": [1.5, 6], "c2": [1, 5]}}' | ./yaems optimize
```
```
c1 1.5 -> 1.11, c2 2.7 -> 1.998, l1 3.3 -> 3.892 after 6 simulations
margin per +1%: c1 S21[to 2] +0.01 S11 -0.11 S21[from 4.8] +0.35; c2 ... S11 -0.18 ...; l1 ... S11 +0.24 ...
goals: 3/3 pass
```

Nobody sells 1.998 pF, so compare values that exist, all in one call:

```
echo '{"design": "examples/lowpass.json", "set": [{"c1": 1.1, "l1": 3.9, "c2": 2.0}, {"c1": 1.2, "l1": 3.9, "c2": 2.0}, {"c1": 1.2, "l1": 3.9, "c2": 2.2}]}' | ./yaems simulate
```
```
c1=1.1 c2=2 l1=3.9 d_2fecc66a r_a19222a2: 3/3 pass: S21[to 2] -0.5 at 2 ok, S11 -18.1 at 0.8154 ok, S21[from 4.8] -46.3 at 4.8 ok; ...
c1=1.2 c2=2 l1=3.9 d_03070d58 r_0e748c7c: 3/3 pass: S21[to 2] -0.6 at 2 ok, S11 -17.3 at 0.7831 ok, S21[from 4.8] -48.9 at 4.8 ok; ...
c1=1.2 c2=2.2 l1=3.9 d_42c3f3f0 r_9f405ff2: 3/3 pass: S21[to 2] -0.6 at 2 ok, S11 -16.0 at 0.8256 ok, S21[from 4.8] -50.9 at 4.8 ok; ...
```

All three pass. The parts are ideal here apart from the `q` of the coils, so real ones will stop less at high frequency.

## 3. Voltage drop on a 5 V rail

[examples/usb_rail.json](../examples/usb_rail.json) feeds an LED driver (2 A) and a controller (0.5 A) from a USB socket through a 1 mm trace, back through a ground plane. Terminals say where current enters and leaves:

```json
"dc": {"max_drop_mv": 50, "terminals": [
  {"name": "USB", "at": [0, 0], "return": [0, -4], "layer": "top", "v": 5},
  {"name": "LED", "at": [50, 15], "return": [50, 19], "layer": "top", "a": 2},
  {"name": "MCU", "at": [30, -15], "return": [34, -15], "layer": "top", "a": 0.5}]}
```
```
./yaems dc examples/usb_rail.json
```
```
LED 2 A: sees 4.9335 V, drop 60.5 mV + 6.04 mV in return = 66.5 mV
MCU 0.5 A: sees 4.9526 V, drop 43.4 mV + 4.05 mV in return = 47.4 mV
at most 50 mV: FAIL, over at LED by 16.5 mV
...
warning: 2 of the vias over +20 C; add more next to the busiest, or enlarge them
```

Widen the trace, which is the param `w`:

```
echo '{"design": "examples/usb_rail.json", "set": {"w": 2}}' | ./yaems dc
```
```
LED 2 A: sees 4.9636 V, drop 30.4 mV + 6.04 mV in return = 36.4 mV
MCU 0.5 A: sees 4.9709 V, drop 25.1 mV + 4.05 mV in return = 29.1 mV
at most 50 mV: PASS
```

The via warning stays: the ground vias at the socket still carry over 1.2 A each.

## Save what you found

Any result can be written out as Touchstone, and any design as a file with the params filled in. Here the first row of the comparison above; put in the `r_...` and `d_...` handles you got:

```
echo '{"result": "r_a19222a2", "export": "lowpass.s2p"}' | ./yaems query
echo '{"result": "d_2fecc66a", "export": "tuned.json"}' | ./yaems query
```
