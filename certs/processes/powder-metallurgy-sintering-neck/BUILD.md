# Reproducing the certificates

The build uses local sources and the standard library. No download,
installation step or network connection is needed once the repository
has been cloned.

## Commands

For the full check use Linux on x86-64 with AVX2 and AVX-512F enabled
by the processor and operating system. Use Python 3.9 or newer, GNU
Make, GNU coreutils and a C11 compiler with the GCC x86 intrinsics,
CPU feature checks, AddressSanitizer and UndefinedBehaviourSanitizer.
The build treats compiler warnings as errors.

```sh
OMP_NUM_THREADS=1 make check
```

For the portable calculations, including the rational schedule oracle,
unit tests and Python mutation suite, use `make portable`. No native
compiler or vector extensions are needed for that target. The full
check fails if either vector instruction set is unavailable.

The following targets can also be run from the repository root.

| Target | Effect |
| --- | --- |
| `make proofs` | Rebuild and verify the exact records in three modes, check digests and export the validated schedule file |
| `make native` | Run the proofs followed by both C builds, native mutations and timing |
| `make regenerate` | Intentionally replace the eight published tables and checksum manifest, then verify them |
| `make clean` | Remove the local schedule file and native build products |

The [generator](generate.py) normally compares every byte in memory
with the checked-in files, including `SHA256SUMS`. It also checks the
set of table names. The [verifier](verify.py) rejects repeated JSON
keys, non-integer numeric tokens and non-canonical rational strings.
It checks each engineering case and replays every rounding decision.
The [polynomial identities](identities.py) and [proofs](PROOFS.md)
explain the general statements and their hypotheses.

Both scripts run with `python3 -I -B`, `python3 -I -O -B` and
`python3 -I -B -W error`. The final verification also writes
`build/schedules.txt`. Its SHA-256 digest and decision counts are
in the [schedule record](certificates/schedules.json). Timing results
are machine dependent and excluded from the manifest.

## Calculating a different case

In a session started in the source directory, pass integers or exact
fractions to [the engineering functions](sintering.py).

```python
from fractions import Fraction as Q
from sintering import closed_pore, dimensions, herring, pressure_margin

print(herring("boundary", 12, 6, Q(4, 125), Q(1, 10))["acceleration"])
print(dimensions(Q(1, 2), Q(125, 128), 25, 20, Q(1, 20))["within"])
print(closed_pore(10, Q(1, 20), 1, Q(9, 10))["ceiling"])
print(pressure_margin(Q(499, 100), 10, Q(1, 20), 1) < 0)
```

These give `16`, `True`, `72/73` and `True`. The pore calculation uses
µm, MPa and J/m². The root functions reject non-square and non-cube
ratios as appropriate. A pressure margin can still be evaluated exactly
at any positive rational trial radius. The volume and tolerance tests in
[Theorems 6 and 7](PROOFS.md#dimensional-control) also work by clearing
denominators.

## Native schedule format

Each line holds 21 positive decimal inputs followed by six expected
integers. Use single spaces, no header and a final line feed. A line
combines independent tests so that every kernel has the same workload.
The [oracle](schedules.py) evaluates the rational expressions before the
[verifier](verify.py) checks the equivalent integer comparisons.

| Input fields in order | Bounds and scales |
| --- | --- |
| `a2 a1 p` | $a_2<a_1\le215$, $1\le p\le4$ |
| `Ks Kb x a` | Both rate constants at most 10,000 in common units, $x<a\le10000$ |
| `rho rho0 L L0` | $\rho_0\le\rho\le1000$ on one density scale, $L\le L_0\le128$ |
| `r r0 P0 gamma` | $r\le r_0\le128$, $P_0\le1000$, $\gamma\le60000$ in pressure units times radius units |
| `nh nl ch cl u v` | $n_h>n_l$ from $\{2,3,5,6,7\}$, $c_h,c_l\le8192$ on one scale, $u<v\le12$ |

Here $c_i=K_i/(n_i a^{p_i})$ and $d=n_h-n_l$. For the general pair,
$y=u/v$. Positive scaling preserves each comparison. The first two
outputs give the unreduced Herring time ratio. The last four are
signs in $\{-1,0,1\}$. Zero always denotes exact equality.

| Output in order | Integer expression | Upper bound on either product |
| --- | --- | ---: |
| Numerator | $a_2^p$ | 2,136,750,625 |
| Denominator | $a_1^p$ | 2,136,750,625 |
| Surface relative to boundary | $\mathrm{sgn}(6K_s a-7K_b x)$ | 700,000,000 |
| Final mass relative to initial | $\mathrm{sgn}(\rho L^3-\rho_0 L_0^3)$ | 2,097,152,000 |
| Capillary relative to gas | $\mathrm{sgn}(2\gamma r^2-P_0 r_0^3)$ | 2,097,152,000 |
| Higher exponent relative to lower | $\mathrm{sgn}(c_h v^d-c_l u^d)$ | 2,038,431,744 |

The first schedule includes the 8 nm equilibrium from the rounding
example. In units of 4 nm and 16 kPa the pore fields are `2 25 8 15625`.
Both products equal 125,000. The six outputs are `1296 20736 0 0 0 0`.
Other rows test the arithmetic limits, including neck ratios outside
the physical small-neck regime.

The [input reader](native/check.c) rejects out-of-range values before
computing. Products, including unused vector alternatives, fit signed
32-bit lanes. Each batch must contain 4,096 to 65,536 rows. Its prefix
of complete 16-lane vectors must exercise all four size powers, all
three signs for each test and all 30 combinations of pair and sign.

## Bit comparison, mutations and timing

The [scalar code](native/scalar.c) uses `-fno-tree-vectorize`. Two
compilations of the [intrinsic code](native/simd.c) operate on eight
or sixteen lanes, with a scalar tail. Every output word is compared
by exclusive OR against the same rational reference. Zero differences
therefore imply bitwise agreement between all three implementations.
The full batch contains 16,387 rows. A further 49 subranges start one
word off alignment and cover lengths 0 through 48. Sentinel values
guard the surrounding output. Both optimised and combined ASan/UBSan
builds run these comparisons.

The [Python mutation suite](mutations.py) changes 27 formulae and all
564 individual record values in turn. A formula variant must produce
a record that the independent checker rejects. The [native suite](native/mutations.py)
compiles six single changes per implementation. Each must report a
wrong result for the intended implementation and field. Build errors
and crashes fail the suite. Its 35 invalid input tests are counted
separately. The mutation scores apply to these explicit edits.

The single-thread benchmark warms all paths, rotates their order and
measures seven trials per path with the C process CPU clock. Each
trial processes the same 16,387 rows 1,023 times. Comparison is outside
the timed region. The report prints every tick count and uses the
fourth sorted count as the median. Speedup is the scalar median divided
by the corresponding vector median. Only time reporting uses floating
point.
