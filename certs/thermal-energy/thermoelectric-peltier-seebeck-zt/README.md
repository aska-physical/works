# Peltier cooling, Seebeck generation and thermoelectric ZT

A cooler can draw more current and remove less heat. A generator can deliver
more power and convert a smaller fraction of its heat input into electricity.
These certificates quantify both trade-offs for a thermoelectric module
with constant properties and fixed junction temperatures.

The [proofs](PROOFS.md) cover ten theorems with thirteen polynomial identities.
The [examples](certificates) give exact rational values in SI units. One
binary32 counterexample shows how rounding alone can reverse the sign of
the cooling power.

## Choosing the operating point

The first [module](certificates/modules.json) has a Seebeck coefficient of
40 mV/K, resistance of 1.5 Ω and thermal conductance of 0.21 W/K. Its
junctions are at 300 K and 400 K. In cooling mode the heat removed from
the cold side is $Q_c = 12I - 3I^2/4 - 21$ watts for current $I$ in amperes.

| Current | Net cooling | Electrical input | Interpretation |
| ---: | ---: | ---: | --- |
| 2 A | 0 W | 14 W | Lower break-even current |
| 4 A | 15 W | 40 W | Maximum coefficient of performance, 3/8 |
| 8 A | 27 W | 128 W | Maximum cooling power |
| 14 A | 0 W | 350 W | Upper break-even current |
| 16 A | −21 W | 448 W | The cold side gains heat |

With the same temperatures in generation mode, the figure of merit at
the mean temperature is $Z\bar T=16/9$. Matching the load to 1.5 Ω yields
the greatest output, 8/3 W at an efficiency of 8/123. Raising the load to
2.5 Ω gives the highest efficiency, 2/29, while power falls to 5/2 W.
The Carnot limit here is 1/4.

## Materials and geometry

For a [pair of legs](certificates/couples.json), the ratio of their
cross-sectional areas per unit length determines the loss relative to
the best attainable $Z$. Scaling both areas together leaves $KR$ unchanged.
The certificates compare eight optimal geometries with sixteen mismatches.

For the [metal examples](certificates/metals.json), the Wiedemann–Franz
law ties electronic heat conduction to electrical conductivity. When
$S^2<L_0$, even a vanishing lattice contribution leaves $ZT$ below one.
Any positive lattice contribution lowers it further.

## When rounding predicts cooling

A [different module](certificates/binary32.json) driven at 10 A lies just
beyond its cooling limit at a span of 60 K. All six inputs are exactly
representable in binary32. The exact net cooling is **−15/2097152 W**.
Rounding each operation to nearest with ties to even gives **+1/131072 W**.
The [rounding check](rounding.py) compares each result with the midpoints
between adjacent representable values using integer and rational arithmetic.

## Reproducing the results

The [verification instructions](PROOFS.md#running-the-checks) cover the
complete build and the portable proof checks. All inputs are synthetic.
No downloads or third-party numerical libraries are required.

* The default `check` target regenerates each table in memory, checks every
  byte and its SHA-256 digest, then verifies the physical claims independently.
* The [native kernels](native/README.md) compare scalar, AVX2 and AVX-512F
  results with a rational reference across 8,207 operating points. Each path
  must agree on every bit of all fifteen output words.
* Address and undefined behaviour sanitisers check all three paths.
  The mutation suite must detect 24 altered formulae, eight corrupted rounding
  records and 45 native arithmetic faults.
* The benchmark reports the median of seven single-threaded process CPU
  times for each path. Speedups depend on the processor and build.

`OMP_NUM_THREADS=1` · `WEIGHTS=0` · [Apache-2.0 licence](LICENSE)
