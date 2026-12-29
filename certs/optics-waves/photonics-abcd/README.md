# photonics-abcd-certs

Two independent programs verify the same rational optical certificates.
Python uses integers and `fractions.Fraction`. The standalone C11 program
uses checked `__int128` arithmetic and a bounded integer accumulator for
large multilayer products. Both read a text file, check its physical
claims and print a SHA-256 digest and record count. Neither verifier
uses floating-point arithmetic or a third-party library.

## Run the verifiers

From the repository root on Linux, use Python 3, GCC and Make.

```sh
make verify
```

The Python and optimized C programs each print the following line for
the supplied files in order.

```text
59a9704bd48ae30457e91db623023ca6a881010d65503279f5d4cbd305c3bf81  10122
```

To inspect a smaller certificate, take the first Bragg cell with
$H=2$, $L=1$ and unit ambient and substrate indices. Its trace is
$-5/2$, inside the stopband. Its reflected and transmitted powers are
$9/25$ and $16/25$. After `make verify`, run

```sh
printf '%s\n' 'DBR 1 1 2 1 1 -5/2 1 1 9 1 16 1 25' > build/cell.txt
python3 -I -B python/verify.py build/cell.txt
build/verify build/cell.txt
```

Changing the final 25 to 26 breaks the power witness. Each program exits
with an error before printing a digest.

## What the records prove

[The certificate file](data/certificates.txt) contains 122 records.
Each linked derivation includes its record layout and conventions.

| Family | Records | Checks |
| --- | ---: | --- |
| [Fresnel interfaces](docs/fresnel.md) | 34 | Snell matching, both field polarizations, normal power, Brewster zeros and total internal reflection phases |
| [Dielectric stacks](docs/stack.md) | 41 | Unimodularity, flux, antireflection, Bragg reflectivity and decay, defect resonance and detuning |
| [Ray matrices and cavities](docs/cavity.md) | 25 | Element and round-trip matrices, stability, quadratic invariants, Gaussian modes and expanding multipliers |
| [Polarization](docs/polar.md) | 22 | Jones trains, purity, Hermitian LDL factorization, Stokes-cone preservation and five negative eigenpairs |

[The sweep](data/sweep.txt) adds 10,000 joint samples. It varies the
optical phase of a Bragg cell and the signed curvature of one cavity
mirror. Exactly 7,071 points lie inside the stopband. The cavity passes
from 5,000 strictly stable points through one boundary point to 4,999
unstable points. The adjacent products $g_1g_2$ differ from one by
$10^{-7}$. The interface records use the same step in incident sine
on either side of the critical angle.

Some conventions matter when reproducing the results.

* The Bragg product starts with the low-index layer at the entrance.
  A reversed mirror around a half-wave defect gives $T=1$ at matched
  ports. The two nearby defect phases in the corpus give $T<1/20$.
* For equal confocal mirrors, one leg has period four. Its square is
  the full round trip $-I$, of period two. Both verifiers prove the
  quadratic invariant for every stable matrix and trace five periodic
  orbits for 1,000 steps each. Python also traces the two aperiodic
  examples for 1,000 steps.
* Positive square roots are encoded by their rational squares where
  needed, including $z_R^2$ and the Brewster direction for indices
  1 and 3/2. TIR witnesses carry the sign of the imaginary component.
* Cloude positivity certifies a positive mixture of Jones maps. The
  transpose of a polarization density matrix preserves the entire
  Stokes cone, yet has a negative Cloude eigenvalue. The `REJECT`
  records certify such failures. Passivity is a separate constraint.

## Tests and measurements

| Command | Purpose |
| --- | --- |
| `make check` | Check regeneration, Python and C parity, streaming SHA-256, mutations and the file manifest |
| `make parity` | Compare four Python modes, optimized C and C with AddressSanitizer and UndefinedBehaviorSanitizer |
| `make audit` | Test 3,330 distinct damaged records and 16 source changes in each language |
| `make benchmark` | Compare five-run median wall times for the certificates, the sweep and both together |
| `make drift` | Run the isolated binary64 illustration |
| `make generate` | Rewrite both data files deterministically |

A Linux run with Python 3.14.8 and GCC 16.2.1 caught all 3,362 specified
mutants with no sanitizer diagnostics. Median timings included process
startup, decoding and hashing.

| Input | Python ns | C11 `-O3` ns | Speedup |
| --- | ---: | ---: | ---: |
| 122 certificates | 342,558,787 | 6,903,264 | 49.62× |
| 10,000 sweep points | 1,970,731,214 | 143,128,577 | 13.77× |
| Both files | 2,825,917,958 | 124,585,998 | 22.68× |

Timing depends on the host and on the proof strategy. The
[verification protocol](docs/verification.md) describes the arithmetic
limits, exact build flags, audit design and memory measurements.

### Binary64 contrast

The 32-pair `DRIFT` record has indices 1 and 4, ports 1 and 3/2 and
phase coordinates $(9/41,40/41)$ in each layer. Large terms nearly
cancel in the determinant. On the measured host the isolated
[demonstration](python/drift.py) gave the following signed residuals.

| Arithmetic | $\det M-1$ | $R+T-1$ |
| --- | ---: | ---: |
| Exact | 0 | 0 |
| Binary64 | 4.611686018427388e+18 | 2.220446049250313e-16 |

The much smaller flux residual illustrates why checking the power sum
alone can miss a severe loss of accuracy in the transfer matrix.

## Scope and license

The optical models assume lossless isotropic interfaces, normal-incidence
stratified media and single-plane paraxial cavities. The records check
algebraic claims for supplied parameters. Experimental uncertainty and
material dispersion require separate models.

Law-4 novelty tag — **N0** optics/physics, **N1** engineering candidate
for independent cross-language exact certification. `WEIGHTS=0`.

[MIT license](LICENSE) © 2026 aska-physical Contributors.
