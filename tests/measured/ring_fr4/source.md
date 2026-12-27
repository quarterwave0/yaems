# Ring resonator on FR-4, 2.5 GHz

**Source.** "A Simplified Measurement Configuration for Evaluation of Relative Permittivity Using a Microstrip Ring Resonator with a Variational Method-Based Algorithm", Sensors 2022, 22(3), 928, https://pmc.ncbi.nlm.nih.gov/articles/PMC8839084/ (open access).

**Geometry** (Table 1, Fig. 1): FR4, h = 1.55 mm, er = 4.6; ring r1 = 8.6 mm, r2 = 11.5 mm; feed lines w = 2.9 mm, Lf = 16.5 mm; gap g = 0.3 mm; board 56.6 x 46.0 mm.

**Measured** resonance of the bare ring: 2506 MHz (Table 7 note) and 2507 MHz (Table 8 note). Table 6 gives 2560 MHz under its own measurement series; the paper does not explain the difference. The designers' Feko simulation gave 2503 MHz (Section 5.1, not measured).

**Assumed**
- tan d = 0.02; the paper gives none. It sets the depth of the peak, hardly its frequency.
- Copper 35 um, no solder mask on ring and lines (photo, Fig. 3), endless ground.

**Uncertainty of the reference.** er = 4.6 is a nominal value for ordinary FR-4: +-5%, so +-2.3% in frequency. That the measurement matches the authors' simulation to 0.1% is partly luck.
