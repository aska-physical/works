# Involute gears, tooth stress and planetary trains

Move the centres of two involute gears with 24 and 48 teeth apart and the speed ratio stays exactly two. Move them a little further and the teeth lose contact for part of each cycle. Both results follow from the same two base circles.

With a module of 2 mm, the reference pitch radii are 24 and 48 mm. Take the sine and cosine of the reference pressure angle to be 5/13 and 12/13. The [geometry certificate](certificates/geometry.json) gives rational bounds for the contact ratios below. The decimals are rounded for reading.

| Centre distance in mm | Operating cosine | Contact ratio | What happens at handover |
| ---: | ---: | ---: | --- |
| 72 | 12/13 | 1.567 | Two pairs share part of the cycle |
| 8352/115 | 345/377 | 1.293 | The overlap shortens |
| 73440/1001 | 77/85 | 0.984 | One pair leaves before the next arrives |

The common normal to the flanks touches both base circles. Equal normal velocity therefore fixes the ratio of the angular speeds by the two base radii, even as the pitch point moves. The external gears turn in opposite senses, so the signed ratio is −2. During the gap there is no contact to enforce that constraint.

## Where the last tooth matters

The familiar 17 teeth at 20° make a useful test of rounding. For a full-depth rack the ideal limit is just above 17. At 17 teeth the rack cuts into the involute. At 18 it clears. At 14.5° the corresponding pair is 31 and 32.

A positive profile shift of 1/100 suffices for the 17-tooth pinion at 20°. The certificate also checks a case exactly on the boundary. With 12 teeth and a pressure angle whose sine is 5/13, the required shift is 19/169.

## Two different responses to load

For the [pair with 24 and 72 teeth](certificates/loads.json), quadrupling the tangential load quadruples the bending stress and doubles the contact stress. Comparing squared contact stresses keeps the test exact even when the square root is irrational.

| Tangential load in N | Lewis bending in MPa | Modified bending in MPa | Contact in MPa |
| ---: | ---: | ---: | ---: |
| 2,160 | 96 | 180 | 390 |
| 8,640 | 384 | 720 | 780 |

Close to the safety limit, even the direction of the error matters. Every input in the example is exactly representable in binary32. The exact safety factor is **79691775/79691776**, just below one. Rounding each operation gives **8388609/8388608**, just above one. The certificate records the bits of each intermediate value.

The [derivations](docs/derivations.md) specify the Lewis form factor, the AGMA bending factors and the normalisation of the Hertzian contact equation. These calculations concern ideal spur gears with prescribed factors. A service rating would also need material, life and operating data.

## Why the fourth planet will not fit

A 25-tooth sun and a 65-tooth ring leave room for 20 teeth on each planet. With three equally spaced planets the interval between neighbours spans 30 tooth pitches. With four it spans 22½. There is still space between the tips, but a planet indexed to mesh with the sun misses the ring by half a pitch.

For the three-planet train the sun, ring and carrier have signed speeds of 19, 1 and 6. Their applied torques are 25, 65 and −90. The shaft powers are therefore 475, 65 and −540, which sum to zero.

## Checking the results

The [reproduction guide](docs/checks.md) covers the full check and the seven-trial benchmark. The rational reference and the native verifier share no source. For each of 95,180 rows the scalar, AVX2 and AVX-512F implementations return a word of [32 individual decisions](docs/format.md). The [batch certificate](certificates/batch.json) records the digest of each table and the number of times each bit is set.

[Apache-2.0](LICENSE) · WEIGHTS=0
