# Inset-fed patch on a 75 um polyimide film, 2.4 GHz

**Source.** M. Joler, M. Mihalic, "A Subtlety of Sizing the Inset Gap Width of a Microstrip Antenna When Built on an Ultra-Thin Substrate in the S-Band", Sensors 2023, 23(1), 213, https://pmc.ncbi.nlm.nih.gov/articles/PMC9824660/ (open access).

**Substrate** (Section 2): Pyralux AP9131R, h = 75 um, copper 35 um, er = 3.3, tan d = 0.0025.

**Dimensions** (Fig. 1 and Tables 1 and 2, mm)

| | Lp | Wp | y0 | g | wf | Lf | w4 | L4 | Lg | Wg |
|---|---|---|---|---|---|---|---|---|---|---|
| Table 1, first version (values in design.json) | 33.69 | 41.75 | 16.06 | 1.01 | 10.13 | 17.89 | 1.61 | 17.47 | 88.05 | 71.75 |
| Table 2, frequency-corrected | 32.76 | 40.59 | 15.62 | 1.01 | 10.13 | 17.39 | 1.61 | 16.98 | 86.13 | 70.59 |

Corrected version: `"set": {"Lp":32.76,"Wp":40.59,"y0":15.62,"Lf":17.39,"L4":16.98}`

**Measured** (Section 4)
- First version, SMA connector: resonance 2397 MHz, bandwidth 49.8 MHz (2.08%). Efficiency 3.6%, directivity 4.8 dB.
- First version, U.FL connector: 2381 MHz, 47.9 MHz (2.01%). Efficiency 1.7%, directivity 5.6 dB.
- Corrected version, U.FL: 2433 MHz (S11 about -34 dB), 43.2 MHz (1.77%). Efficiency 2.7%, directivity 7.1 dB.

**The authors' simulations (not measured)**: 2.33 GHz (Fig. 2b), 2.44 GHz with Feko (Section 4.1). The first has a much narrower band than the measurement.

**Assumed**
- Endless ground and substrate instead of Lg x Wg. The patch is 15 mm or more from the edges, 200 substrate heights.
- Port at the open end of the quarter-wave section; connectors not modelled.
- Smooth copper: roughness is not given. On this film conductor loss decides bandwidth and efficiency.

**Uncertainty of the reference.** Two boards of the same layout differ by 16 MHz (0.7%), and the two simulators used by the authors by 4.6%. er = 3.3 is the authors' value; its tolerance is not stated. How efficiency was measured is not described, so take it as an order of magnitude. Frequency about +-1.5%.
