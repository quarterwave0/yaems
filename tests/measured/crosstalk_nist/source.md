# Crosstalk between two microstrip lines, 50 MHz to 5 GHz

**Source.** NISTIR 5015 (US National Institute of Standards and Technology, public domain), https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nistir5015.pdf

**Geometry** (Section 4, pages 10-11): "The dielectric substrate was duroid with relative permittivity er = 2.2 and thickness h = 1.55 mm." Strip width w = 4.8 mm, edge-to-edge separation s = 4.8 mm, length l = 19.6 cm. Coaxial 50 ohm connectors at all four ports, unused ports terminated in 50 ohm.
Ports as in Fig. 2: 1 and 2 are the ends of line 1, 3 is beside 1 (near end), 4 beside 2 (far end).

**Measured**, read off plots by pixel position. Reading uncertainty +-0.3 dB; frequency grid 50 MHz.

| Fig. 5 (page 29), near end S31 | |
|---|---|
| 50 MHz | -39.0 dB |
| 100 MHz | -33.4 dB |
| maximum near 300 MHz | -28.1 dB |
| maximum near 850 MHz | -28.5 dB |
| maximum near 1400 MHz | -27.8 dB |
| maximum near 2000 MHz | -28.7 dB |
| minima | 550, 1100, 1650 MHz (grid of 50 MHz) |

| Fig. 6 (page 30), far end S41 | |
|---|---|
| 50 MHz | -47.3 dB |
| 100 MHz | -41.2 dB |
| 200 MHz | -35.4 dB |
| 500 MHz | -27.3 dB |
| 1 GHz | -21.3 dB |
| 2 GHz | -15.2 dB |
| 5 GHz | -7.6 dB |

The report's own quasi-static theory (not measured) lies about 1.6 dB below the measured near end and 1.5 dB above the measured far end. Its even/odd effective permittivities: 1.973 and 1.797.

**Assumed**: copper 35 um and tan d = 0.0009, neither given; both barely matter here. Connectors not modelled.

**Uncertainty of the reference.** Text: S11 stayed below -30 dB under 1 GHz and below -20 dB above; connector-to-connector coupling rose from -87 dB at 50 MHz to -37 dB at 5 GHz. The connector coupling makes the near end above 3 GHz unreliable. Up to 2 GHz about +-1 dB.
