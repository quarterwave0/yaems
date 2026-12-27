# Three nested inset-fed patches at 10 GHz ("MPA3")

**Source.** "Electronics" (MDPI) 2021, 10(1), 37, https://www.mdpi.com/2079-9292/10/1/37 (open access). Inset-fed patch antennas on RT5880, made and measured by the authors.

**Substrate** (Section 2): Rogers RT5880, h = 0.508 mm, er = 2.2, tan d = 9e-4 at 10 GHz, copper t = 35 um. Feed: 50 ohm line, w = 1.51 mm. All inset gaps g = 0.50 mm.

**Dimensions**: Table 2, Fig. 7: L1..L3 = 8.411, 9.870, 10.990; W1..W3 = 18.554, 11.329, 3.973; x1..x3 = 3.760, 4.489, 4.375 mm. Slots as for the two-patch version, 0.50 mm wide, outside W2 and W3.

**Measured** (Section 3, text): 10 dB band 9.702-10.314 GHz (6.12%, 612 MHz). Measured with an Agilent N5230A after a one-port SOL calibration.
Read off Fig. 16c by pixel position (axes calibrated on the frame; the -10 dB crossings found this way agree with the quoted band edges to 0.002 GHz): minima -21.8 dB at 9.785 GHz and -22.3 dB at 10.193 GHz, with -10.3 dB between them (+-0.01 GHz, +-0.3 dB).

**The authors' own CST simulation (not measured)**: resonances 9.808 and 10.180 GHz, 10 dB band 9.736-10.268 GHz (text). In Fig. 16c the simulated dips are nearer 9.79 and 10.16 GHz.

**Assumed**
- Feed length 15 mm from the lowest patch edge to the port. The paper does not give it. It has no effect on |S11| beyond line loss (about 0.1-0.2 dB) as long as the line is 50 ohm.
- Endless ground and substrate. The boards are finite (photo, Fig. 15); size not given.
- Port at the line end; the SMA connector is not modelled. The reference plane used by the authors is not stated.

**Uncertainty of the reference.** Boards were milled and etched in-house; the authors blame small shifts on tolerances. er 2.20 +-0.02 gives +-0.45% in frequency, 0.05 mm in length 0.5%. Together about +-0.7% (70 MHz). Match depth is far more sensitive than frequency.
