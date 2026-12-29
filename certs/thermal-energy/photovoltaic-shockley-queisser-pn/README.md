# Exact certificates for photovoltaic p–n junctions

A cell can lose half its peak power while its open-circuit voltage stays
at **630 mV**. In this example a tenfold rise in series resistance moves
the best operating point to a lower voltage. On the interpolated curves
the short-circuit current density falls by less than 1%, from about
34.95 to 34.63 mA/cm².

![Current and power against terminal voltage for two series resistances. The higher resistance halves peak power.](docs/power.svg)

The solid line shows the original cell and the dashed line the damaged
cell. Dots mark the points of maximum power. The labels are rounded to
two decimal places. The ratio is **exactly one half** for the piecewise
linear current–voltage curves through the sampled points.

For the smooth Shockley curve the same resistance pair gives a power
ratio between 49% and 51%. A separate [continuity argument](docs/diode.md#bounds-for-the-smooth-curve)
proves that an exact halving occurs for some initial resistance between
1 and 1.05 Ω cm².

## Engineering results

| Question | What the certificates establish |
| --- | --- |
| [How does series resistance affect fill factor?](docs/diode.md) | The fill factor decreases strictly even after allowing for the change in short-circuit current. Nine pairs of rational bounds separate the smooth optima. |
| [When does shunt leakage dominate?](docs/diode.md#what-a-low-shunt-resistance-guarantees) | If $R_{\rm sh}<V_{\rm ref}/J_{\rm ref}$, peak power is below $V_{\rm ref}J_{\rm ref}/4$. The reference values are the original open-circuit voltage and short-circuit current density. |
| [Which bandgap retains the most energy?](docs/optics.md) | At 1.1 eV the eight-bin spectrum splits 75 mW/cm² into 9 transmitted, 22 thermalised and 44 available for extraction. The Shockley–Queisser ultimate efficiency of 44/75 precedes radiative and electrical losses. |
| [How much can four terminals recover?](docs/optics.md#what-does-current-matching-recover) | A 1.7 eV top cell and a 1.1 eV bottom cell both supply 20 mA/cm². Lowering the top gap to 1.4 eV gives a stack-voltage mismatch of 27.2 mW/cm² and an independent extraction gain of 16 mW/cm². |
| [When does a shaded cell dissipate power?](docs/optics.md#when-does-a-bypass-diode-help) | At 30 mA/cm² the shaded cell absorbs 120 mW/cm². A bypass diode with a 0.4 V drop recovers 108 mW/cm² of string output per unit cell area. |
| [Can the diode current disappear in subtraction?](docs/precision.md) | At a photocurrent of 40 mA/cm², binary32 loses a 1 pA/cm² decrement. Exact current differences retain both diode and shunt contributions. |

## Reproducing the results

The [certificates](certificates/) cover **14 theorems and 5 counterexamples**.
All calculations use integers and rational numbers. The spectra and device
parameters are explicit examples, so the checks need no external data.

The [verification guide](docs/verification.md) covers regeneration,
independent checks, fault injection and timing. The [C11 kernels](native/)
compare scalar, AVX2 and AVX-512F results bit for bit across 8,191 operating
points. The rational checks also run on processors without these extensions.

[Apache License 2.0](LICENSE) · `WEIGHTS=0`
