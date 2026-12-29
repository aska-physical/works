# Running the checks

The full build needs a little-endian x86-64 system with AVX2 and AVX-512F
enabled, Python 3.10 or newer, GNU Make, sha256sum and a C11 compiler with
the x86 intrinsics, address and undefined behaviour sanitisers and flags in
[the native build](../native/Makefile). A standard GCC installation on
Linux with its sanitiser libraries suffices. All calculations run offline.
There are no third-party Python dependencies.

Run from the project root.

```sh
OMP_NUM_THREADS=1 make check
make clean
```

The full check fails if either instruction set is unavailable. Use
`make exact` for the portable certificate and mutation suite alone.
`make native` runs just the integer tests and benchmark.
`make regenerate` explicitly replaces the four JSON files and their
SHA-256 manifest. Ordinary checks leave those files untouched.

## Worked calculation

For a 5 mm radius ball against a plane, use a 10 N normal force,
a Young modulus of 210,000 MPa and a Poisson ratio of 3/10 for each body.
Run this example from the project root.

```sh
python3 -B - <<'PY'
from fractions import Fraction as Q
from mechanics import effective_radius, reduced_modulus, sphere, film, rating_life

e = reduced_modulus(210000, Q(3, 10), 210000, Q(3, 10))
r = effective_radius(5)
contact = sphere(10, r, e)
print(e, contact.a_cubed, contact.pi_peak_cubed)
print(film(15, 3, 4).regime)
first = rating_life(30, 7)
second = rating_life(30, 14)
print(first.ball / second.ball, first.roller_cubed / second.roller_cubed)
PY
```

The first line gives $1500000/13$ MPa, $13/40000$ mm³ and
$5400000000000/169$ MPa³ for $E^*$, $a^3$ and $(\pi p_0)^3$.
The film example sits exactly at the lower boundary of full EHL.
The final line prints 8 and 1024. Only the roller reduction is cubed.
Use integers or `Fraction` values as inputs. A plane is represented by
omitting the second radius. For the concave race with three per cent
clearance, `effective_radius(5, -Q(103, 20))` gives $515/3$ mm.

## Evidence and failure tests

| Certificate | Theorems | Counterexamples |
| --- | ---: | ---: |
| [Contact](../certificates/contact.json) | 5 | 2 |
| [Shear](../certificates/shear.json) | 3 | 1 |
| [Service](../certificates/service.json) | 6 | 3 |
| [Rounding](../certificates/binary32.json) | 1 | 2 |

A count refers to one named claim. Multiple cases under one claim count
once. The [contact and service derivations](laws.md) and the
[centreline argument](shear.md) state the analytical assumptions.
The executable checks cover algebraic identities, signs, rational
enclosures and numerical witnesses. The continuum mechanics and calculus
arguments are given in the text.

The build runs the generator, verifier, regression suite and mutations in
three isolated modes, `-I -B`, `-I -O -B` and `-I -B -W error`. The generator
compares the exact serialised bytes and the complete manifest. The verifier
rejects duplicate keys and floating-point JSON numbers, checks the
mathematical evidence and compares the canonical records. The digest
utility independently reads the four files.

The [mutation suite](../mutate.py) changes every scalar value in the
certificates one at a time. It also substitutes 23 source expressions
individually in a temporary copy. A source change must run to completion
and produce changed evidence. The original equation checks must reject
each mutation without access to the manifest or the regeneration check.
A crash during generation fails the suite. Counts describe these injected
faults only and are counted once across modes.

## Packed verification

The [native reference](../native/fixture.py) constructs 8,203 distinct
rows and computes 19 words per row with rational arithmetic. Fixture bytes
must agree across all three modes. Each C11 path computes its own output.
The harness checks the reference and every pair of paths, including short
unaligned ranges and tails. It repeats the tests under ASan and UBSan and
in an optimised build. See the [integer bounds](../native/README.md) for
the scaling, domain and mutation rules.

Only the optimised build is timed. Each path visits 2,099,968 rows per
trial. The reported speedup divides the median scalar CPU time by the
median for the corresponding vector path. These measurements include
the input and output memory traffic. Cache size, clock frequency and
competing workloads can affect the result.
