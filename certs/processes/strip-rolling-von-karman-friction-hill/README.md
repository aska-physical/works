# Strip rolling and the von Kármán friction hill

Take a roll of radius 5 and a coefficient of friction of 3/4. The familiar
maximum draught $\mu^2R$ gives **45/16**. The circle gives **2**.
Try a reduction of 5/2 and the distinction matters. The rolls cannot draw
the strip in unaided, although the small-angle calculation says they can.

The [bite certificates](certificates/bite.json) keep the two calculations
separate. A second [refusal](certificates/binary32.json) is harder to spot.
The radius, draught and friction coefficient all fit exactly in binary32,
yet rounding the intermediate results reverses the decision.

## Inside the roll gap

As the strip thins it speeds up. At one section it travels with the rolls.
Friction pulls the slower strip towards that section from the entry side
and retards the faster strip on the exit side. In the [six-slab
example](certificates/profile.json), the two pressure calculations meet
at 19.

| Section along the bite | Entry | 1 | 2 | Neutral | 4 | 5 | Exit |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Pressure | 10 | 12 | 15 | **19** | 16 | 13 | 10 |

The entry, neutral and exit thicknesses are 48, 34 and 32. Each section
carries the same volume per second, so the backward slip is $7/24$ and
the forward slip is $1/16$. In a [worked pass](docs/mechanics.md#a-metre-wide-strip)
on a metre-wide strip, the two rolls supply 4.53 MW. About 3.21 MW
goes into deforming the strip and 1.32 MW into frictional heating.

The [constant-friction passes](certificates/constant.json) give a useful
check on the mean-pressure estimate. It reproduces the integrated force
of 91,800 in the first pass. In the second it gives 56.736 against 90.
Coupling the estimate to elastic roll flattening also gives a
[lower limit on the exit gauge](certificates/gauge.json). That limit
depends on the assumed pressure law.

## Reproducing the results

The [verification guide](docs/verification.md) covers the offline build,
the independent rational calculations and the mutation tests. The
[batch verifier](docs/batch.md) checks 27 decisions per row across 65,549
rows using scalar C11, AVX2 and AVX-512F. It compares every output bit
before timing seven single-threaded trials.

[Apache-2.0 licence](LICENSE) · `WEIGHTS=0`
