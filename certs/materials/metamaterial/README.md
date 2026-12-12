# Metamaterial certificates

This repository checks exact statements about discrete waves, chiral chains,
bar frameworks and isotropic composites. Each record contains a model,
its rational inputs and explicit witnesses. Two independent programs
reconstruct the witnesses and reject any mismatch. Python uses integers
and `fractions.Fraction`. The C11 implementation uses checked signed
`__int128` arithmetic and includes its own SHA-256 implementation.

For example, take alternating masses 1 and 3 with unit springs. The
dispersion polynomial is $Δ(λ)=2-8λ+3λ^2$, where $λ=ω^2$.
The factorization $Δ+2=3(λ-2/3)(λ-2)$ proves that every point in
$(2/3,2)$ lies in a gap. At $λ=1$ the trace is $-3$. The exact
40-cell determinant is 1. Repeating the matrix multiplications in
binary64 gives a determinant of 0.

## Run the checks

Use Python 3.11 or later, GNU Make and a C11 compiler with GNU-compatible
128-bit integers, overflow builtins and integer vectors. The audit uses
ASan and UBSan. The benchmark uses Linux resource accounting. No Python
packages, third-party C libraries, network access or training data are
needed.

```sh
make
python3 -I -B python/verify.py corpus/certificates.txt
build/verify corpus/certificates.txt
make check
make bench
sha256sum -c SHA256SUMS
```

Both verifiers print the SHA-256 of the validated bytes followed by one
newline. For the [570-record corpus](corpus/certificates.txt) the digest is

```text
5d2e9baae0a284a1a8102bf7222245c14ef9fd28ca4a2455949a318b26965443
```

`make check` runs 49 unit tests, regenerates the corpus in memory, compares
four Python modes with optimized and sanitized C, checks all 16,384 sweep
points, runs the mutation audit and executes the isolated binary64 demo.
The [verification notes](docs/verification.md) describe the format,
arithmetic limits, test counts and measurements.

## What the records establish

| Model | Records | Example result |
|---|---:|---|
| [Diatomic chain and gap endpoints](docs/bloch.md) | 316 | Equal masses give gap width $2\lvert k_1-k_2\rvert/m$ in $ω^2$ |
| [Discrete periodic layers](docs/bloch.md) | 194 | Polynomial unimodularity, strict pass and stop bands, exact powers and transmission for specified ports |
| [SSH and domain walls](docs/ssh.md) | 13 | Winding, semi-infinite tails, finite spectra and zero residual across an interface |
| [Frames and Kagome polarization](docs/frames.md) | 11 | Twisting drops the fixed-cell mode and self-stress counts from $(3,3)$ to $(2,2)$ |
| [Hinge mechanisms](docs/elastic.md) | 6 | Re-entrant ratios $-3/8$ and $-25/168$, convex positive controls and rotating squares at $-1$ |
| [Composite bounds and stability](docs/elastic.md) | 30 | Planar and spatial bounds, stiffness spectra, exact endpoint and $10^{-7}$ perturbation tests |

A finite SSH chain needs special care. For $N$ complete dimers,
$\det H=(-1)^N v^{2N}$, so neither phase has an exact zero mode for
$v>0$. The expression $v(-v/w)^{N-1}$ is the amplitude left at the
opposite boundary by a truncated edge state. For $v=2,w=3,N=2$ its
magnitude is $4/3$, while the actual inner energies are $\pm1$. The
records include the trial residuals and certify the true eigenvalues by
exact roots or rational isolating intervals.

Frame ranks refer to the stated pins and periodicity. The Kagome
certificates also test a uniform lattice strain and specify the cell
convention for winding. The hinge ratios describe one-coordinate
mechanisms. The stability inequalities apply to positive-definite
isotropic solids. None of these idealizations predicts the response of
an unspecified fabricated sample.

## Scope and license

WEIGHTS=0

Law-4 novelty tag — N0 mathematics/mechanics, N1 engineering candidate for independent cross-language exact certification.

Released under the [MIT license](LICENSE).
