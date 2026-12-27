# Inset-fed patch at 10 GHz ("MPA1")

**Source.** "Electronics" (MDPI) 2021, 10(1), 37, https://www.mdpi.com/2079-9292/10/1/37 (open access). Inset-fed patch antennas on RT5880, made and measured by the authors.

**Substrate** (Section 2): Rogers RT5880, h = 0.508 mm, er = 2.2, tan d = 9e-4 at 10 GHz, copper t = 35 um. Feed: 50 ohm line, w = 1.51 mm. All inset gaps g = 0.50 mm.

**Dimensions**: Table 1, Fig. 1a: L1 = 9.850, W1 = 9.850, x1 = 3.500 mm.

**Measured** (Section 3, text): 10 dB band 9.867-10.050 GHz (1.84%, 183 MHz). Measured with an Agilent N5230A after a one-port SOL calibration.
Read off Fig. 16a by pixel position (axes calibrated on the frame; the -10 dB crossings found this way agree with the quoted band edges to 0.002 GHz): minimum -22.6 dB at 9.958 GHz (+-0.003 GHz).

**The authors' own CST simulation (not measured)**: 10 dB band 9.926-10.085 GHz (text); minimum near 10.015 GHz (read off Fig. 16a, +-0.005).

**Assumed**
- Feed length 15 mm from the lowest patch edge to the port. The paper does not give it. It has no effect on |S11| beyond line loss (about 0.1-0.2 dB) as long as the line is 50 ohm.
- Endless ground and substrate. The boards are finite (photo, Fig. 15); size not given.
- Port at the line end; the SMA connector is not modelled. The reference plane used by the authors is not stated.

**Uncertainty of the reference.** Boards were milled and etched in-house; the authors blame small shifts on tolerances. er 2.20 +-0.02 gives +-0.45% in frequency, 0.05 mm in length 0.5%. Together about +-0.7% (70 MHz). Match depth is far more sensitive than frequency.
