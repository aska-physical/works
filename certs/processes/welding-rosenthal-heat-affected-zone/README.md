# Rosenthal cooling and powder-bed fusion certificates

How much does preheating slow a weld as it cools through 800 °C? Can two laser scans deliver the same energy per cubic millimetre and still fall on opposite sides of a keyhole threshold?

The [welding examples](certificates/welding.json) use a 3 kW source at 80% efficiency, moving at 4 mm/s. Raising the preheat from 50 °C to 200 °C changes the temperature difference at the crossing from 750 K to 600 K. The thick-plate cooling rate falls to $(600/750)^2=16/25$ of its original value. At a specified limit of 150 K/s, the colder plate exceeds the limit and the warmer plate clears it. Increasing the travel speed to 6 mm/s takes the warmer plate back over the limit.

## Equal energy, different outcomes

The [laser powder-bed fusion example](certificates/powder.json) fixes the hatch spacing at 100 µm and the layer thickness at 50 µm. Doubling both power and speed preserves line energy and volumetric energy density (VED). It doubles the **square** of the normalised enthalpy $N$, since $N^2$ is proportional to $P^2/v$.

| Quantity | First scan | Second scan |
| --- | ---: | ---: |
| Power | 200 W | 400 W |
| Scan speed | 400 mm/s | 800 mm/s |
| VED | 100 J/mm³ | 100 J/mm³ |
| $N^2$ | 900 | 1,800 |
| Depth / width | 1/2 | 1 |
| Cooling rate at the moving interface | 400,000 K/s | 800,000 K/s |
| Exceeds $N=36$ | No | Yes |

The depth and interface rates follow from an illustrative shape relation and a fixed temperature gradient. The Rosenthal centreline rate stays constant at fixed net line energy. The [derivations](PROOFS.md) explain why the two cooling calculations answer different questions.

The process window records low VED, insufficient width, insufficient depth and excessive enthalpy separately. Every combination occurs in the examples. Equality clears the corresponding test. A clear result means only that the specified limits hold.

## What the certificates establish

Nine theorems cover the bounds on π, trailing isotherms, cooling rate, time from 800 to 500 °C, preheat reduction, critical heat input, plate thickness, the process window and simultaneous scaling. Three counterexamples cover equal VED and two [binary32 decisions](certificates/rounding.json).

* At a preheat of 93 °C, the calculated rate for a 2 mm wall lies just below 35 K/s. Rounding each operation places it **above** 35 K/s.
* A laser scan delivers $63-1/584127$ J/mm³. Rounding gives exactly 63 J/mm³ and misses the shortfall.

All proof arithmetic uses integers and rational fractions. The symbolic identities retain π. The integer kernels check both a declared rational approximation and rigorous bounds for π. One time-window decision in the test set distinguishes them.

These are conditional calculations with illustrative inputs. A cooling limit can flag a risk of martensite formation. Establishing the microstructure requires material and thermal history data. Hydrogen cracking also depends on hydrogen and stress. Assessing porosity or qualifying a weld or build requires experimental evidence.

## Reproducing the checks

Use the `check` target in the [build instructions](PROOFS.md#reproduction). It regenerates the certificates in memory, checks the SHA-256 manifest, tests injected faults and compares the scalar, AVX2 and AVX-512F results on 32,771 schedules. The [kernel notes](native/README.md) give the input units, integer bounds and seven-trial timing method. The `exact` target runs independently of the processor instruction set.

The repository contains the source, certificates and reproducible schedules. No downloads or fitted weights are needed. `WEIGHTS=0`

[Apache License 2.0](LICENSE)
