# Rectangular waveguide dispersion certificates

A mode with $(k_0,k_c,k_z)=(5/4,1,3/4)$ has phase speed $5c/3$ and carries energy at $3c/5$.
The [first certificate](data/dispersion.jsonl) gives both values, the field norms and the axial power.
The checker evaluates products, signs and energy balances in exact rational arithmetic.

## Reproduce the checks

```sh
make check
```

Use Python 3.10 or later with its standard library, Make, `sha256sum`, `cmp` and a POSIX C11 toolchain with target attributes, AddressSanitizer and UndefinedBehaviorSanitizer. The build sets `OMP_NUM_THREADS=1`. It requires no network access.

`make check` verifies [SHA256SUMS](SHA256SUMS), regenerates every file in memory and runs the Python checks with `-I -B`, `-I -O -B` and `-I -B -W error`. It compares the three integer exports byte for byte, replays the common data in both C builds, injects faults and times both kernels. `make generate` rewrites the data and manifest. `make clean` removes local builds.

| File | Records | Checks |
|---|---:|---|
| [dispersion](data/dispersion.jsonl) | 305 | 140 forward triples, 28 cutoff equalities and 137 decaying modes |
| [fronts](data/fronts.jsonl) | 4 | Energy flux bounds at both moving wavefronts |
| [spectrum](data/spectrum.jsonl) | 243 | 24 bandwidth proofs and 219 open lattice ellipses |
| [obstructions](data/obstructions.jsonl) | 86 | 35 TM axis exclusions, 15 TE₀₀ circulation balances and 36 grounded grids |
| [rounding](data/rounding.jsonl) | 12 | Binary32 and binary64 collapses, sign reversals and positive controls |

The [producer](producer) and [checker](checker) import no code from each other. Each line is one canonical JSON object. Rational strings are reduced, with a positive denominator and no `/1` suffix. [verify.py](verify.py) checks the schema, coverage and mathematics of all 650 records. It also tests 2,056 targeted mutations and 24,819 structural corruptions. [corrupt.py](corrupt.py) exercises both file readers, including altered data with recomputed hashes.

## Dispersion, energy and causality

The guide has perfectly conducting walls and a homogeneous, lossless, nondispersive filling. Divide physical wavenumbers and angular frequency by $\pi$, so $k_0=\omega/c$ in these units. Write $X=m/a$ and $Y=n/b$ for nonnegative indices other than $(0,0)$. Then

$$
k_c^2=X^2+Y^2,\qquad k_z^2=k_0^2-k_c^2.
$$

Rational dimensions guarantee rational **squares**. For rational $k_c>0$ and $0<t<1$ rational, the producer takes $k_0=k_c(1+t^2)/(1-t^2)$ and $k_z=2k_ct/(1-t^2)$. The checker verifies the roots, the defining ratios and both zero residuals. The positive rational constants $c,\eta_0$ specify the medium in the chosen units.

$$
v_p=c\,k_0/k_z>c>v_g=c\,k_z/k_0>0,\qquad v_pv_g=c^2,
$$

$$
Z_{\rm TE}=\eta_0 k_0/k_z>\eta_0>Z_{\rm TM}=\eta_0 k_z/k_0>0,\qquad
Z_{\rm TE}Z_{\rm TM}=\eta_0^2.
$$

On an axis the TM ratio is a formal dual only. The 140 triples give 240 physical polarisations. For each, the checker derives the average power $P_z$ from the electric field and checks $P_z=U v_g>0$ against the energy per unit length $U$. A separate [wavefront bound](DERIVATIONS.md#signal-fronts) explains why a phase crest moving faster than $c$ transmits no information ahead of the signal.

Below cutoff, $k_z=i\alpha$ for the branch decaying towards positive $z$. Pairs `[r,s]` represent $r+s i\alpha$ with $\alpha^2=k_c^2-k_0^2>0$. Both impedances and the complex axial power have zero real part. This statement concerns a single decaying wave. A superposition with a growing branch can carry real power. At $k_z=0$ the checker tests equality separately and avoids division by zero.

## Bandwidth and forbidden modes

For $a>b$, TE₁₀ alone reaches $1/a$. The second cutoff is $\min(2/a,1/b)$, so the ratio of band edges is $\min(2,a/b)$. The **first** aspect ratio to attain an octave is 2:1. TE₂₀ and TE₀₁ tie there. Wider guides retain the octave with TE₂₀ alone at the upper edge.

The lattice records list nonzero index pairs satisfying $X^2+Y^2<k_0^2$ and keep cutoff ties separate. `points` counts nonzero index pairs. `total` counts one TE polarisation per pair and a second, TM, when both indices are positive. The [boundary proofs](DERIVATIONS.md#boundary-obstructions) exclude TM on either axis, TE₀₀ and TEM in a hollow guide with one equipotential wall.

## Rounding near cutoff

Let $k_0=k_c(1+2^{-p})$. For $k_c=1$ and $p=25$, the exact difference is $67108865/2^{50}$. Binary32 rounds the input to 1. Binary64 retains the entire difference. At $p=54$ binary64 also rounds the input to 1. With $k_c=2^{-530}$ and $p=25$, distinct binary64 inputs give equal subnormal squares.

Rounding $X^2+Y^2$ separately can reverse the sign. For $(X,Y)=(247,96)/265$ and $p=25$, binary32 gives $-2^{-23}$. For $(5,12)/13$ and $p=54$, binary64 gives $-2^{-52}$. The producer rounds rational significands to nearest, ties to even. The checker repeats these operations with stored binary values. Only the rounding experiment uses floating point in the Python mathematics.

## Native replay and benchmark

The [C11 verifier](native/verify.c) checks every integer claim before dispatch. It compares all output bits across the [scalar, AVX2 and AVX-512F kernels](native/kernels.c) available at runtime. Each run covers 305 exported rows and 262,144 independently generated rows, plus tails, range endpoints, damaged ratios and output bit flips. [Integer bounds and the replay format](DERIVATIONS.md#integer-replay) explain the widening multiplies.

`make bench` reports median nanoseconds per row and speedup relative to scalar for cutoff classification with multiplicity and for the two cross-products together. Each of nine samples repeats a hot batch of 2,048 rows 1,024 times. Implementation order rotates. Parsing, validation and timing setup are outside the measured interval. These are local kernel timings.

[Apache License 2.0](LICENSE)
