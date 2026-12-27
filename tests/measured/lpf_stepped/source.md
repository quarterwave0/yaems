# Three-pole stepped-impedance low-pass filter, 2.5 GHz

**Source.** Z. Ma, K. Nomiyama, Y. Kobayashi, "Microstrip Lowpass Filters with Reduced Size and Improved Stopband Characteristics", IEICE Trans. Electron. E88-C, no. 1, Jan. 2005, pp. 62-67, open copy at https://sucra.repo.nii.ac.jp/record/12934/files/A1003111.pdf

**Substrate** (page 62): MCL-E-67, er = 4.23, tan d = 0.025 at 2 GHz, h = 1.20 mm. Feed lines 2.2 mm wide.

**Dimensions**: Fig. 2 (page 63), complete: 20.0 mm of 2.2 mm line, 8.0 mm of 0.8 mm, 7.9 mm of 3.0 mm, 8.0 mm of 0.8 mm, 20.0 mm of 2.2 mm.

**Measured**, read off Fig. 3 (page 63) by pixel position: +-0.03 GHz, +-0.4 dB.

| | |
|---|---|
| S11, passband maximum | -15.0 dB near 1.2 GHz |
| S11, minimum | 2.18 GHz (-31 dB) |
| S11 and S21 cross | 3.65 GHz at -3.3 dB |
| S11 at 2.9 GHz | -9.6 dB |
| S21 at 4 GHz | -4.6 dB |

**Authors' Sonnet simulation (not measured)**: S11 maximum -13.1 dB, minimum at 2.13 GHz.

**Assumed**: copper 35 um (not given), endless ground (board 40 mm wide), connectors not modelled. The authors say dents in the measured curves come from mismatch at the SMA connectors.

**Where the difference may come from.** Published formulas for the lines and steps, without YAEMS, put the crossing at 3.76 to 3.82 GHz and the dip at 1.96 to 2.01, close to YAEMS (3.83 and 2.04). Leaving out the 20 mm feed lines, as a calibration at the filter would, moves the dip to 2.18 and the crossing to 3.72 (with flat copper). A board of 1.1 instead of 1.2 mm gives 2.15 and 3.75. So the board or the reference plane is the likely cause, not the solver.

**Uncertainty of the reference.** er of an FR-4 type laminate is good to 2-3%, so frequencies to 1-1.5%. Connector mismatch spoils S11 below about -15 dB and the stopband above 4.5 GHz.
