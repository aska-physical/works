# Reproducing the results

The reference calculation needs only Python 3.10 or later and its standard library. For the complete run use a Linux x86-64 host with AVX2 and AVX-512F, a C11 compiler supporting the supplied instruction flags, address and undefined behaviour sanitisers, Make and `sha256sum`. No network access or package installation is needed once these tools are present.

```sh
OMP_NUM_THREADS=1 make check
```

For the exact calculations alone, run `make python`. The full check fails explicitly if either vector instruction set is unavailable.

## Try a cut

Run this from the repository root. Use integers and `Fraction` objects for inputs. Stiffness is in N/mm, the cutting coefficient in N/mm², depth in mm and natural frequency in Hz.

```sh
python3 -B - <<'PY'
from fractions import Fraction as Q
from dynamics import classify, depth_scale, floor_depth, forbidden_band, outward

stiffness, cutting, active = 16384, 2048, 2
frequency, flutes = 1000, 4
damping, depth = Q(401, 80400), Q(4, 5)
gain = depth / depth_scale(stiffness, cutting, active)

print("Floor in mm", floor_depth(damping, stiffness, cutting, active))
for rpm in (Q(60300, 7), 12000, 13500, 15000, 20100):
    print(rpm, classify(rpm, damping, gain, frequency, flutes))
for n in (0, 1):
    low, high = forbidden_band(damping, gain, n, frequency, flutes)
    print("Lobe", n, "rpm edges", outward(low), outward(high))
PY
```

The three central speeds return `stable`. The flanking speeds return `unstable`. At an edge a finite enclosure may be unable to separate the requested speed from equality. The answer `boundary unresolved` deliberately withholds a strict decision. A band exists only at or above the floor. The fixed-speed calculation requires positive damping.

## What the check does

1. `generate.py` rebuilds the five JSON files, the chart and `SHA256SUMS` in memory and checks every byte. Only `make regen` deliberately replaces tracked data.
2. `verify.py` checks the polynomial identities, the complex inverse, the crossing equations, the example and the two binary32 reversals. It reconstructs the chart using bisection and an independent arctangent series. Both scripts run in isolated mode with bytecode disabled, again with optimisation, and once more with warnings treated as errors.
3. The native input file `build/grid.txt` has 34,510 rows. The line ranges in `build/speeds.tsv` associate 32,712 damped above-resonance cases with their lobe indices and rpm brackets. The remaining rows test undamped, resonant and sub-resonant behaviour. The verifier independently rebuilds the integer rows, checks the speed intervals and validates both digests in [the grid manifest](data/grid.json).
4. The boundary tests compare the integer-index method with direct lobe enumeration at 285 parameter combinations. Sixteen Python source mutations must each produce the intended diagnostic. Syntax errors, unrelated exceptions and timeouts fail the suite.
5. The [native tests](native/README.md) run optimised and sanitised builds. They compare all output bits, reject malformed inputs and require numerical mismatches from twelve separately compiled mutations.
6. The benchmark rotates the order of the paths and reports seven-trial median CPU times with a single thread. The timings cover the kernels alone. Speed ratios depend on processor, compiler and system load.

`make clean` removes the transient grid, speed index and executables. A standalone `python3 -I -B verify.py` reconstructs the temporary inputs in memory.

## How to read the chart

Each cell spans 20 rpm and 1/200 mm. A crossing at the top of a depth strip excludes a green verdict. A crossing strictly below the bottom makes the entire strip unstable at that speed. The chart rounds possible instability outwards in speed and definite instability inwards. Unresolved cells stay white. This construction uses the positive crossing direction proved in [the root count](PROOFS.md#nyquist-crossings).

The plotted domain has $6000\le S\le24000$ and $0\le b\le1$. Hence $t\le5/2$ and $q\le1/4$. A crossing needs $r<5/4$, which forces $n+1/2<tr<25/8$. Only branches zero through two can enter the chart. The dark bar marks the analytically certified interval at 0.8 mm.
