# Meandered inverted-F antenna on a 45 x 31 mm ground, 868/915 MHz

**Source.** Texas Instruments DN023 (SWRA228C), "868 MHz, 915 MHz and 955 MHz Inverted F Antenna", https://www.ti.com/lit/pdf/swra228, pages 3, 4 and 9.

**Geometry** (Fig. 2, Table 1, page 4): L1 = 20.0, L2 = 5.0, L3 = 4.0, L4 = 10.0, L5 = 6.0, L7 = 43.0, W = 1.0, W2 = 2.0 mm, ground X = 31.0 by Y = 45.0 mm. L6 is the free end's length: 11, 9, 3 or 1 mm (parameter `L6`). FR-4, 0.8 mm (page 3).

**Measured** (Fig. 10, page 9: "at the End of a 15 mm long, 50 ohm, Line Feeding the Antenna"), read off the plot by pixel colour, +-1.5 MHz:

| L6 (mm) | minimum (MHz) | S11 there | -10 dB band (MHz) |
|---|---|---|---|
| 11 | 849 | -27 dB | 822-876 |
| 9 | 861 | -31 dB | 834-890 |
| 3 | 897 | -31 dB | 868-926 |
| 1 | 911 | -26 dB | 882-940 |

Text: bandwidth about 50 MHz.

**Assumed**
- er = 4.4 and tan d = 0.02; the note gives neither. Copper 35 um, solder mask 20 um.
- Ground on both layers, joined by vias. The real board has a chip, parts, traces and an open slot around the feed line; only the feed line is modelled, 10 mm long.
- Endless laminate sideways (real board ends about 1 mm from the antenna).
- No cable. The measurement needs one, and on a ground of an eighth of a wavelength it becomes part of the antenna.

**Uncertainty of the reference.** Because of the cable +-5% in frequency and a factor of up to 2 in bandwidth. The shift from L6 = 11 to 1 mm (62 MHz, +-3) is not reached by any model: YAEMS gives 45 MHz, a time-domain program 46 with endless laminate and 42 with the real edges.

**What the edge does.** The same program, same grid: with the laminate cut where the board ends, the dip moves up by 3.3% (L6 = 11), 3.2% (9) and 2.8% (1). That leaves YAEMS 0.3, 0.4 and 2.5% low.
