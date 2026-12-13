# Exact Z-transform filter certificates

Rounding a stable sixth-order denominator to binary32 can put a real pole
above 1.01. For the same filter, rounding three biquads separately preserves
strict stability. This repository gives the coefficients, the sign change
that brackets the escaped pole, and the exact Jury tables for both designs.

[The catalog](data/certificates.json) contains 34 reproducible certificates.
Python uses integers and rational arithmetic. An independent C11 verifier
checks polynomial and filter identities with bounded multiprecision integers.
The fixed-point FIR and SOS kernels have scalar, AVX2 and AVX-512F paths.

## Reproduce

Use Python 3.10 or later with its standard library. The native build targets
Linux with Make, a C11 compiler, and compatible address and undefined-behavior
sanitizers. The integrity check uses `sha256sum` and `diff`.

```sh
python3 -I -B src/verify.py     # recompute the catalog without compiling C
make test                      # native checks and one isolated Python run
make check                     # all three modes, sanitizers and checksums
make bench                     # measured throughput on available paths
```

The Makefile sets `OMP_NUM_THREADS=1` and `WEIGHTS=0`. The normal build uses
`-std=c11 -O3 -Wall -Wextra -Werror`. No downloads or third-party Python
packages are needed. Run `make data` to regenerate the JSON. After staging
intentional changes, `make manifest` hashes every tracked file except
`SHA256SUMS` itself. The integrity check also compares the file list in a
Git checkout.

## What the records establish

| Family | Records | Exact result |
| --- | ---: | --- |
| Schur–Cohn / Jury | 11 | 5 strictly stable, 3 unit-circle witnesses, 3 exterior witnesses |
| Tustin | 6 | Orders 1–6, positive Routh and Jury pivots, zero inverse residuals |
| Linear-phase FIR | 4 | Types I–IV, forced zeros and full linear convolutions |
| Parseval | 3 | Weighted analysis energy equals input energy and synthesis recovers every sample |
| IIR realizations | 3 | Orders 2–4, agreement on 16 impulse and 16 step samples per filter |
| Pole escape | 4 | All four rounded direct forms fail, all rounded sections and lattices pass |
| Other obstructions | 3 | Period-two zero-input orbit, alias loss, noncausal all-pass |

### Stability, mapping and reciprocity

Write $x=z^{-1}$ and $A(x)=a_0+\cdots+a_n x^n$. The tested polynomial is
$z^n A(z^{-1})$. Each paired Jury row starts with a monic vector $u$.
At degree $m$, take $k_m=u_m$ and pivot $p=1-k_m^2$. For positive $p$,
the next row is $(u-k_m\,\mathrm{reverse}(u))/p$ with the last zero removed.
The catalog lists reflections from $k_n$ down to $k_1$. Synthesis uses
the opposite order. For example, $[8,-4,5]$ gives $[5/8,-4/13]$.

A zero pivot stops the recursion. It can also occur for reciprocal roots
such as $2$ and $1/2$. Each boundary claim therefore includes a pole with
squared modulus one and a zero polynomial residual. The exterior cases
have a negative pivot and an explicit outside root.

For $T>0$, set $c=2/T$. The change of variable and its inverse preserve the polynomial scale.

$$
D(x)=(1+x)^n H\!\left(c\frac{1-x}{1+x}\right),\qquad
H(s)=\left(\frac{c+s}{2c}\right)^n D\!\left(\frac{c-s}{c+s}\right).
$$

The pole map $z=(c+s)/(c-s)$ gives
$1-|z|^2=-4c\,\mathrm{Re}(s)/|c-s|^2$. Thus the open left half-plane
maps bijectively onto the open disk. Strict stability rules out $H(c)=0$
and $D(-1)=0$, so both directions preserve order in the pole variable.
The records include nine selected
rational-coordinate pole images. On the unit circle, rational
$t=\tan(\omega/2)$ gives $z=(1+jt)/(1-jt)$ and analog frequency $ct$.
The 36 finite samples exclude $z=-1$, which maps to infinity.

For each of the 11 stable Schur and Tustin examples the reciprocal numerator
$B(x)=x^n A(1/x)$ satisfies $B(x)B(1/x)=A(x)A(1/x)$. Every Laurent
coefficient is checked. Stability excludes denominator zeros on the circle,
so the magnitude is exactly one at every frequency.

The C verifier in [csrc/cert.c](csrc/cert.c) tests leading minors of the
Schur–Cohn matrix (a difference of triangular Toeplitz Gram matrices) and
the Hurwitz matrix. It verifies Tustin by evaluating the cleared identity
at $n+1$ distinct integers. Python clears common denominators for the ABI.
The C interface accepts degrees 1–8, up to 72 decimal digits per integer,
responses up to 32 samples, and square banks up to order 8. It checks
38 catalog denominators, including the rounded alternatives. Python handles
the full record schema, rounding proofs and orbit checks.

### FIR, energy and equivalent realizations

| Type | Taps | Symmetry | Delay | DC | Nyquist | Forced zeros |
| --- | ---: | --- | ---: | ---: | ---: | --- |
| I | 5 | even | 2 | 1 | 1/2 | none |
| II | 4 | even | 3/2 | 1 | 0 | −1 |
| III | 5 | odd | 2 | 0 | 0 | +1, −1 |
| IV | 4 | odd | 3/2 | 0 | 1 | +1 |

For orthogonal analysis rows $r_i$ and $y_i=r_i x$, the identity is
$\sum_j x_j^2=\sum_i y_i^2/\lVert r_i\rVert^2$. The first three full
convolutions give **37/16** (Hadamard), **409/288** (Haar) and **89/128**
(Chebyshev). The six-channel Chebyshev bank repeats its two interior nodes
and includes two difference rows. These are finite rational transforms.
No trigonometric DFT approximation is involved.

The normalized Gray–Markel lattice rotates the forward wave and delayed
backward wave by rows $(c_m,-k_m)$ and $(k_m,c_m)$. The implementation
requires an exact rational $c_m=\sqrt{1-k_m^2}$. It solves the triangular
ladder expansion for the numerator, then compares the actual wave recursion
with direct form I and transposed direct form II. The zero-state difference
system has at most $3n$ delays. Matching feedthrough and the next $3n$
impulse samples suffices by Cayley–Hamilton. This equivalence is for exact
arithmetic and zero initial states.

## Quantization and other failures

Each starting denominator is $(1-rx)^n$. The fixed format has 12 signed
bits including eight fractional bits. Both formats round to nearest with
ties to even. The table shows the rounded direct polynomial $P(z)=z^n D(1/z)$
and the floor of the all-pole impulse sample after coefficient rounding.

| Format | Order | Starting pole | P(1) | Floor of h[256] |
| --- | ---: | ---: | ---: | ---: |
| Fixed | 4 | 6/7 | −1/256 | 537156456940229 |
| Fixed | 6 | 8/11 | −1/256 | 123868999189472944 |
| binary32 | 4 | 105/106 | −1/4194304 | 627507 |
| binary32 | 6 | 20/21 | −15/16777216 | 13567890380 |

In each case $P(101/100)<0<P(2)$. Rounding the repeated quadratic
$[1,-2r,r^2]$ or rounding each reflection separately preserves strict
stability in these examples. The response uses exact arithmetic after
coefficient rounding. State rounding is a separate experiment.

* **Limit cycle.** For $A(x)=1+x+3x^2/16$ and $(y[0],y[-1])=(4,-4)$,
  the exact solution is $(9/2)(-3/4)^t-(1/2)(-1/4)^t$. Rounding each
  update to integer quanta gives $-3,2,-1,1,-1,1,\ldots$. The full state
  repeats at steps 4 and 6. No half ties or saturation occur.
* **Aliasing.** Replacing the odd decimation branch by a second even
  branch maps four repetitions of $[0,2]$ to zero. Energy falls from 16 to 0.
* **Causality.** $(x-2)/(1-2x)$ has unit magnitude on the circle. Its
  left-sided impulse has energy one. The causal realization starts with
  $-2,-3,-6,-12$ and fails Jury with $k_1=-2$.

## Fixed-point kernels

[csrc/dsp.h](csrc/dsp.h) defines the buffer layout and dispatch API.
Samples are signed 16-bit integers and coefficient codes have scale $2^{14}$.
Products accumulate in signed 64 bits. Each output rounds to nearest,
ties away from zero, then saturates to the signed 16-bit range. The FIR
returns the causal prefix with zero prehistory and allows 65,536 taps, so
the accumulator magnitude is bounded by $2^{46}$. For SOS the bound is
$5\cdot2^{30}$. Every section rounds before feedback. Preserve its
four delay rows per channel between calls and supply disjoint buffers.

Runtime dispatch checks the processor before entering a vector function.
The FIR vectorizes output times and the SOS vectorizes channels. Short
tails run scalar. Unsupported forced paths return an error. A separate
scalar-only build tests fallback behavior.

One single-thread run measured the following rates in millions of output
samples per second. Each median covers five batches of four FIR or eight
SOS calls, with 262,144 outputs per call. The benchmark checks timed
outputs against scalar results. Rates depend on the machine and workload.

| Workload | Scalar | AVX2 | AVX-512F |
| --- | ---: | ---: | ---: |
| FIR, 127 taps | 15.35 | 84.80 (5.52×) | 135.95 (8.86×) |
| SOS, 4 sections × 32 channels | 65.23 | 182.11 (2.79×) | 460.20 (7.05×) |

The independent integer oracle scatters FIR products and uses transposed
SOS delay sums. Each path matched 23,005 FIR samples, 71,307 SOS samples
and 29,732 state words bit for bit. Across scalar, both vector paths and
automatic dispatch, **all 496,176 words matched**.

## Verification scope

`make parity` runs all 11 Python files with `-I -B`, `-I -O -B` and
`-I -B -W error`. Each run includes 49 unit tests. The targeted source
mutation suite killed **147/147** variants of the Python arithmetic
(122 mathematical rejections, 25 changed answers). The corruption suite
rejected **1,270/1,270** distinct edited records before catalog comparison.
It also checks malformed JSON, missing cases, substitutions and reordering.
These counts describe the checked-in tests and examples. They do not imply
exhaustive coverage of all filters or inputs.

Licensed under [Apache-2.0](LICENSE).
