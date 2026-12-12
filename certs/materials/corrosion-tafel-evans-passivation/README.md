# Corrosion currents and cathodic protection

A 1 cm² fastener coupled to a 100 cm² plate can lose metal **100 times
as fast per unit area** as the same fastener coupled to a 1 cm² plate.
This result assumes that reduction on the plate stays at the same
diffusion limit. Reverse the geometry and the penetration rate falls
to one hundredth of the equal-area rate.

The [area calculations](certificates/galvanic.json) are part of a collection
of **11 theorems and seven counterexamples**. Each calculation uses integers
and fractions. The [derivations](docs/engineering.md) state the assumptions
behind the results and distinguish uniform penetration from local damage.

## Where the currents balance

![Evans diagram showing the two partial currents meeting at 10 microamperes and minus 360 millivolts](docs/evans.svg)

At the intersection, each electrode carries 10 µA. The anode has a quarter
of the cathode's area, so its current density is four times as large.
The [Evans calculation](certificates/evans.json) follows that density
through to mass loss and penetration rate.

## What the checks establish

| Question | Worked result |
| --- | --- |
| How does polarisation resistance vary with current? | At fixed Tafel slopes, a tenfold rise in corrosion current density divides the resistance by ten. The [Stern–Geary proof](docs/stern.md) keeps the logarithm symbolic and bounds it to a width of $10^{-24}$. |
| What happens when chloride lowers the pitting potential? | In the [passivity example](certificates/passivation.json), a margin of 1 mV still lies inside the window. A further fall of 1 mV closes it. |
| How much sacrificial metal supplies half an ampere for 87,600 hours? | At 2,000 Ah/kg and 80% utilisation the [minimum mass](certificates/protection.json) is 27⅜ kg. Allowing 28 kg leaves 2,000 hours in hand, yet excessive cathodic polarisation remains possible. |
| Can a positive voltage step produce a zero reading? | At 0.1 mV, two deliberately shallow exponential branches both round to one in binary32. The [rounding proof](docs/cancellation.md) gives a finite tangent resistance and a control with a measurable current. |

The potentials and capacities are illustrative. A field assessment needs
material and electrolyte data on the same reference scale, together with
the expected current distribution and loading history.

## Reproducing the results

The [verification guide](docs/verification.md) gives the offline build
steps and a worked calculation. The full check compares every output bit
of the [scalar, AVX2 and AVX-512F kernels](native/README.md) with a
rational calculation across 16,399 designs. It also tests altered equations
and reports median CPU times over seven single-threaded trials.

[Apache-2.0 licence](LICENSE) · `WEIGHTS=0`
