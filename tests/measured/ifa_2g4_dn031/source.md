# Inverted-F antenna on a 28 x 63 mm ground, 2.44 GHz

**Source.** Texas Instruments DN031 (SWRA328), "CC-Antenna-DK and Antenna Measurements Summary", https://www.ti.com/lit/pdf/swra328, board 7: pages 18-19 and Table 29 (page 49). Layout files: https://www.ti.com/lit/zip/swrr070 (Gerber, drill, stack-up in Readme.txt).

**Geometry**: taken from the Gerbers EtchLayer1Top and EtchLayer2, 0.01 mm resolution. The drawn arm is shorter than in the antenna's own application note (SWRU120, Table 1-1: L1 = 25.58 mm; here 24.63 mm). Readme: core 57.68 mil (1.465 mm), er = 4.2, 0.5 oz copper plus plating, solder mask on both sides. PCB 30 x 95 mm, ground 28 x 63 mm (Table 7). Matching: Z72 = 0 ohm, Z71 and Z73 not fitted (Table 7).

**Measured, stand-alone board**
- Fig. 20 (markers of the network analyzer): SWR 1.9836 at 2.3423356 GHz, 1.4333 at 2.44 GHz, 1.9914 at 2.6229718 GHz. Caption: 280 MHz bandwidth at SWR 2.0. As S11: -9.64, -14.99 and -9.59 dB. Lowest SWR about 1.3 near 2.49 GHz (read off the curve, +-0.02 GHz).
- Table 29, 2440 MHz stand-alone: efficiency 94.17%, directivity 6.15 dBi, gain 5.89 dBi. The gain and efficiency refer to the power sent to the antenna (TRP at 0 dBm).

**Assumed or simplified**
- tan d = 0.02 (not given), copper 35 um, solder mask 20 um with er 3.5.
- The 0 ohm resistor is a copper bridge.
- The 50 ohm feed line stops at y = -18 mm, where the port sits; the SMA connector at -22 mm and the cable are missing.
- About 70 of the board's 168 ground vias. Lettering left out.
- The program takes the laminate as endless sideways. Here it ends 0.4-6 mm from the antenna at the sides and 25 mm above it.

**What the edge does.** A time-domain program, same grid (0.27 mm) with and without the edges of the laminate: the dip moves up by 1.9%, which would put YAEMS 0.6% high. The width does not change much, so the edge is not why YAEMS shows it too narrow. That stays open; the cable is the likely cause.

**Uncertainty of the reference.** A small board fed by a cable: the cable carries current and shifts match and pattern. er of FR-4 +-5%. Resonance about +-3%, bandwidth +-20%. A directivity of 6.15 dBi is high for a board of half a wavelength; the cable or the holder may have taken part. No accuracy is stated for efficiency; +-0.5 dB is a guess.
