# Two nested inset-fed patches at 10 GHz ("MPA2")

**Source.** "Electronics" (MDPI) 2021, 10(1), 37, https://www.mdpi.com/2079-9292/10/1/37 (open access). Inset-fed patch antennas on RT5880, made and measured by the authors.

**Substrate** (Section 2): Rogers RT5880, h = 0.508 mm, er = 2.2, tan d = 9e-4 at 10 GHz, copper t = 35 um. Feed: 50 ohm line, w = 1.51 mm. All inset gaps g = 0.50 mm.

**Dimensions**: Table 1, Fig. 1b: L1 = 9.403, L2 = 9.614, W1 = 11.593, W2 = 4.801, x1 = 4.461, x2 = 4.935 mm. L1/W1/x1 belong to the outer patch, L2/W2/x2 to the inner one. The outer slots lie just outside W2 and are taken 0.50 mm wide like the inner ones ("all inset gap widths are fixed and equal to g = 0.50 mm").

**Measured** (Section 3, text): 10 dB band 9.844-10.216 GHz (3.71%, 372 MHz). Measured with an Agilent N5230A after a one-port SOL calibration.
Read off Fig. 16b by pixel position (axes calibrated on the frame; the -10 dB crossings found this way agree with the quoted band edges to 0.002 GHz): two minima, about -13.1 dB at 9.92 GHz and -13.2 dB at 10.15 GHz, with -10.8 dB between them (+-0.01 GHz, +-0.3 dB).

**The authors' own CST simulation (not measured)**: resonances 9.880 and 10.120 GHz, 10 dB band 9.821-10.162 GHz (text). Fig. 16b does not match this text: its simulated curve has dips near 9.875 and 10.07 GHz.

**Assumed**
- Feed length 15 mm from the lowest patch edge to the port. The paper does not give it. It has no effect on |S11| beyond line loss (about 0.1-0.2 dB) as long as the line is 50 ohm.
- Endless ground and substrate. The boards are finite (photo, Fig. 15); size not given.
- Port at the line end; the SMA connector is not modelled. The reference plane used by the authors is not stated.

**Open.** YAEMS puts the upper dip at 10.36 to 10.38 GHz, 2% high, and no tolerance of er, thickness or copper brings it down by more than 0.5%. The authors' CST has it at 10.07 to 10.12. The lower dip is right within 0.1%. The drawing agrees with Fig. 1b. Not yet checked with another solver on a fine enough grid.

**Uncertainty of the reference.** Boards were milled and etched in-house; the authors blame small shifts on tolerances. er 2.20 +-0.02 gives +-0.45% in frequency, 0.05 mm in length 0.5%. Together about +-0.7% (70 MHz). Match depth is far more sensitive than frequency.
