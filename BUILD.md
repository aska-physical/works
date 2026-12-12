# Reproduction and use

The complete check runs offline. It needs an x86-64 processor and operating system with AVX2 and AVX-512F enabled, a C11 compiler compatible with the [build flags](native/build.mk) and intrinsics, AddressSanitizer and UndefinedBehaviourSanitizer, Python 3.10 or newer, GNU Make and standard GNU file utilities. Only the Python standard library is used. No packages, weights or datasets are downloaded.

From the repository root run

```sh
OMP_NUM_THREADS=1 make check
```

The driver checks processor support before entering the vector code. The full run fails if either extension is unavailable. On other architectures use `make proof` for the certificates alone.

| Target | What it does |
| --- | --- |
| `make hashes` | Rebuild the sorted manifest in `build`, compare its bytes and verify each SHA-256 digest |
| `make proof` | Regenerate the JSON and report in three modes, compare both byte for byte and exercise the Python tests |
| `make native-check` | Generate new reference rows, check optimised and sanitised binaries and compile native mutations |
| `make benchmark` | Check results, then report seven-trial CPU-time medians and scalar-relative speedups |
| `make clean` | Remove generated build products |
| `make regenerate` | Deliberately replace the published evidence, report and manifest after reviewing a change |

The manifest covers all regular files except itself, version control metadata and the build directory. Put local output in `build`. The check never overwrites the published evidence. The generator and verifier each run with `python3 -I -B`, `python3 -I -O -B` and `python3 -I -B -W error`. The verifier also accepts a path to a candidate certificate.

## Use the exact calculations

The example below uses millimetres and MPa. The functions accept integers and `Fraction` values. Keep radii in a common unit and all stresses, pressures and moduli in a common unit.

```sh
python3 -B - <<'PY'
from fractions import Fraction as Q
from scripts.vessels import stress
from scripts.columns import envelope, secant_capacity

bore = stress(a=50, b=55, p_i=10, p_o=0, r=50)
print(bore.radial, bore.hoop, bore.axial)
print(bore.margins(103))
pinned = envelope(modulus=200000, strength=250, length_ratio=40, k=1)
print(pinned.coefficient, pinned.capacity, pinned.governs)
print(secant_capacity(200000, 250, 80, Q(1, 2)))
PY
```

The first line gives $-10$, $2210/21$ and $1000/21$. The margins are $-257/21$ MPa and $95423/147$ MPa². The pinned column has Euler stress $125\pi^2$ MPa and reaches yield at 250 MPa. The last line bounds the nominal compressive stress at first yield for equal end eccentricities with $ec/r_g^2=1/2$. Multiply both endpoints by the section area in mm² to obtain force bounds in newtons.

`envelope` returns a coefficient of $\pi^2$, open intervals for Euler stress and critical slenderness squared, a closed interval for the limiting stress and the governing regime. The labels are `Euler`, `yield` and `unresolved`. Equality with either strict Euler bound decides the ordering. A strength strictly inside the interval requires a tighter enclosure.

## How the evidence is checked

* [Polynomial identities](scripts/identities.py) use $b=a+t$ and clear positive denominators. The verifier differentiates the stress numerators, compares individual coefficients and checks strict signs using positive variables. The two pressure excesses vanish at infinity because their degrees in $t$ are lower than those of their denominators.
* [Vessel samples](scripts/verify.py) recover the radial stress by interpolating boundary tractions in $1/r^2$. End-cap equilibrium gives the axial stress. The constant sum then determines the hoop stress. This checks a separate [direct evaluation](scripts/vessels.py) of the field and its three principal differences.
* [Column checks](scripts/columns.py) use $\pi/4=\arctan(1/2)+\arctan(1/3)$. Both angles lie between zero and $\pi/4$ and their sum has tangent one. Ten and eleven terms of each alternating series bound the sum. Squaring positive endpoints proves the grid bounds on $\pi^2$. The symbolic $\pi^2$ coefficients preserve the exact ratio of two Euler loads.
* The eccentric calculation bisects on a grid of one millionth of a stress unit. Alternating bounds on cosine use only the squared argument. The verifier checks the opposite signs at the two endpoints directly with the degree ten and twelve polynomials. The separate exact example uses the triple-angle identity at $\pi/3$. The general routine stops with an error if 64 terms cannot decide a trial point.
* [Binary32 verification](scripts/cancellation.py) decodes positive normal words as rationals. Midpoints between neighbouring words certify each rounded operation. The trace includes an exact halfway case for the inner square. Its even neighbour wins. The relative error of the naïve difference is $431/980049$, more than 7,000 times $2^{-24}$.

The [Python tests](scripts/test.py) change 27 expressions in separate generator copies. Each must still produce a changed, parseable document and the original verifier must reject it. A separate pass alters every scalar field in the published data. The [native tests](native/mutate.py) compile eight changes per implementation. Only a numerical mismatch in the intended path and domain counts. The reported detection rates cover these particular mutations.

## Why signed 32-bit arithmetic suffices

The [native record format](native/README.md) fixes the allowed ranges before computation. There are no divisions or rounding operations in the kernels.

For vessels, $d\le255$, $Yd\le32640$ and $|(p_i-p_o)b^2|\le8192$. Each axial numerator has absolute value at most 8192. Radial, hoop and Tresca numerators have absolute value at most 16384. The squared margin subtracts non-negative numbers bounded by $32640^2=1065369600$ and $3\times8192^2=201326592$.

For columns, $m=E/10$, $q=10K$, $x=L/r_g$ and $qx\le3200$. Multiplication by the positive scale $10(qx)^2$ gives the integer Euler bounds $98696m$ and $98697m$. The latter reaches at most 1,973,940,000. The scaled yield stress reaches at most $10\times20\times3200^2=2048000000$. All products fit below $2^{31}$.

Each implementation checks 2,360,160 vessel output bits and 1,048,960 column output bits against the same reference per full batch. Equality to the reference implies pairwise equality. The reference rows include pressure reversal, equal pressures, a zero Tresca margin and a case inside the Euler interval for each restraint. Short batches of length 0 to 33 exercise every possible remainder for both vector widths. Timing depends on processor state, compiler and memory traffic.
