# Three-pole low-pass filter with two open stubs, 2.5 GHz

**Source.** Z. Ma, K. Nomiyama, Y. Kobayashi, "Microstrip Lowpass Filters with Reduced Size and Improved Stopband Characteristics", IEICE Trans. Electron. E88-C, no. 1, Jan. 2005, pp. 62-67, open copy at https://sucra.repo.nii.ac.jp/record/12934/files/A1003111.pdf

**Substrate** (page 62): MCL-E-67, er = 4.23, tan d = 0.025 at 2 GHz, h = 1.20 mm. Feed lines 2.2 mm wide.

**Dimensions**: Fig. 4b (page 64), complete. Stubs 1.0 mm wide, 4.0 mm up and 7.0 / 5.0 mm across (outer edges); high-impedance lines 0.8 mm wide, 3.0 mm across, 4.0 mm down; low-impedance block 9.1 x 5.0 mm; 19.5 mm between the outer stub edges, 20.0 mm feeds.

**Measured**, read off Fig. 6 (page 65) by pixel position: +-0.03 GHz, +-0.4 dB.

| | |
|---|---|
| S11 and S21 cross | 3.06 GHz at -3.4 dB |
| S21 = -10 dB | 3.45 GHz |
| S21 = -20 dB | 3.83 GHz |
| S21 = -30 dB | 4.18 GHz |
| first zero of S21 (7 mm stub) | 4.49 GHz |
| second zero of S21 (5 mm stub) | 5.45 GHz, shallow (-34 dB) |
| S11, passband maxima | -17.6 dB near 1.0 GHz, -16.5 dB near 2.2 GHz |
| S11, minima | 1.62 and 2.63 GHz |

**Authors' Sonnet simulation (not measured)**: zeros at about 4.4 and 5.6 GHz (text), passband S11 maxima near -23 dB.

**Assumed**: copper 35 um (not given), endless ground (board 40 mm wide), connectors not modelled. The authors say dents in the measured curves come from mismatch at the SMA connectors.

**Uncertainty of the reference.** er of an FR-4 type laminate is good to 2-3%, so frequencies to 1-1.5%. Connector mismatch spoils S11 below about -15 dB and the stopband above 4.5 GHz.
