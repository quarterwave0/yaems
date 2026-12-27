# Fourth-order band-pass filter with grounded quarter-wave resonators, 1.5 GHz

**Source.** T.-N. Kuo, W.-C. Li, C.-H. Wang, C. H. Chen, "Wide-Stopband Microstrip Bandpass Filters Using Quarter-Wavelength Stepped-Impedance Resonators and Bandstop Embedded Resonators", IEEE Microw. Wireless Compon. Lett. 18(6), June 2008, pp. 389-391. Open copy in the university repository: https://scholars.lib.ntu.edu.tw/bitstreams/c8f951ee-7191-4400-bb63-c33b3005cd3f/download

**Substrate** (page 390): Rogers RO4003C, er = 3.38, tan d = 0.0022, h = 0.813 mm.

**Dimensions** (Fig. 2 caption, mm): via diameter 1; w1..w10 = 11.3, 8.636, 2.286, 4.826, 3.683, 0.381, 3.302, 3.81, 0.889, 1.27; d1..d8 = 0.254, 4.191, 4.318, 2.54, 0.508, 0.762, 0.635, 2.286. Neck width 1.016 from Fig. 1. Overall 10.414 x 42.672 mm; the captioned values add up to exactly this height.

**Not in the caption, scaled from Fig. 2** (drawn to scale: labelled sizes come out within 0.05-0.1 mm): 50 ohm feed 1.87 mm wide with its mitred corner, 2.03 mm square pads of the outer vias and their position (via centre 4.12 mm below the top edge, 1.02 mm from the outer edge), block at the centre via 2.04 mm wide and 2.75 mm high, 0.889 mm for the strips beside w1. The length to the outer vias carries about +-0.1 mm of 25 mm.

**Measured** (page 390, text): centre frequency 1.5 GHz, 3 dB fractional bandwidth 10.3%, passband insertion loss lower than 2.424 dB, minimum return loss 9.2 dB.

**Assumed**: the vias are GND with `"tie": true` because the resonators are shorted on purpose; copper 35 um, plated vias joined to an endless ground, connectors not modelled.

**Uncertainty of the reference.** The paper uses er = 3.38. Rogers recommends 3.55 for circuit design in this material, which would lower everything by about 2%. The centre frequency is quoted to two digits (+-0.3%). Four coupled resonators are sensitive to 0.254 mm gaps. Frequency about +-2%, bandwidth +-1 percentage point.
