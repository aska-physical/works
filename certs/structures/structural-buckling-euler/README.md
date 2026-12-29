# Structural buckling and beam certificates

Recompute 100 exact certificates for Euler–Bernoulli bending, reciprocal work,
elastic buckling and Timoshenko shear locking. The Python calculations use integers
and rational numbers. A separate C11 kernel evaluates both banded stiffness
products and their quadratic forms in signed 64-bit ticks.

The examples cover straight, prismatic, linearly elastic members with ideal
supports and small displacements. Loss of positive definiteness detects linear
instability. It gives neither a nonlinear post-buckling path nor a design load.

## Run the checks

Use Python 3.10 or newer, a C11 compiler, Make and `sha256sum`. The full check
also uses address and undefined-behavior sanitizers on Linux. Everything runs
locally with one thread and the standard library. `WEIGHTS=0`.

```sh
make verify       # recompute and compare the 100 records, Python only
make test         # native self-test and 36 Python tests
make check        # hashes, three isolated modes, portable build and sanitizers
make bench        # median throughput by mesh and available instruction set
```

`make r4` runs every Python file with `-I -B`, `-I -O -B` and `-I -B -W error`.
This includes `make mutations` and `make corruptions`, which can also run separately.

| Check | Result |
|---|---:|
| Beam equilibrium residual entries | 240 of 240 zero |
| Free-load energy derivatives | 174 of 174 equal to displacement or rotation |
| Reciprocal load pairs | 8 of 8 exact |
| First discrete buckling roots | 12 isolated, each with a negative direction above it |
| Source mutations detected | 132 of 132 |
| Corrupt records rejected | 1,000 of 1,000 |
| Independent C self-test | 95 cases on 23 meshes, plus 13 invalid calls |
| Python against each native path | 180 trials on 32 meshes, 404,868 integers, 0 differing bits |

## Bending and reciprocal work

For unit length and unit $EI$, apply a unit force $P$ or a unit uniform load
$q$ separately. Read $w$ at the force location, the tip of the cantilever or
midspan of the other beams. The $q$ column also gives **both reciprocal works**.
The last column integrates the recovered bending moment over the whole span.

| Support | $w$ under $P$ | $w$ under $q$ | Strain energy under $q$ |
|---|---:|---:|---:|
| Cantilever | 1/3 | 1/8 | 1/40 |
| Simply supported | 1/48 | 5/384 | 1/240 |
| Fixed–fixed | 1/192 | 1/384 | 1/1440 |
| Propped cantilever | 7/768 | 1/192 | 1/640 |

Each solution includes reactions, nodal loads and displacements, plus deflection,
moment and shear polynomials on every interval. The nodal energy satisfies
$2U_h=u^\mathsf{T}Ku=f^\mathsf{T}u$. A quartic correction recovers the exact
interior field and continuum energy under uniform loading. A second, nonuniform
mesh checks signed loads and superposition.

Two underconstrained beams admit rigid translation or rotation. Changing one
off-diagonal coefficient of the cantilever stiffness breaks reciprocity, giving
$5/18$ in one direction and $1/3$ in the other.

## First buckling load

The table brackets $\lambda=PL^2/EI$ with **exact rational endpoints** written
as terminating decimals. Each pair denotes an open interval.

| Ends | Continuum | Eight Hermite elements |
|---|---|---|
| Fixed–free | (2.46740110025, 2.46740110075) | (2.467406, 2.467408) |
| Pinned–pinned | (9.869604401, 9.869604403) | (9.869927, 9.869929) |
| Fixed–pinned | (20.190728556, 20.190728558) | (20.193467, 20.193469) |
| Fixed–fixed | (39.478417604, 39.478417612) | (39.498636, 39.498638) |

The prescribed effective-length squares $4,1,1/2,1/4$ give the exact nominal
ratio **1 ∶ 4 ∶ 8 ∶ 16**. The ideal fixed–pinned boundary conditions instead give
$\tan z=z$ with $z=\sqrt{\lambda}$. Its [effective-length factor](https://gab.wallawalla.edu/~louie.yaw/Documents/PinnedFixedColumn.pdf)
is about 0.69916. The continuum certificate proves $\lambda>2\pi^2$ for that case.

Each discrete record includes a characteristic polynomial, Sturm counts,
exact $LDL^\mathsf{T}$ pivots on both sides of the root and a Rayleigh upper
bound. For two fixed–fixed elements the first root is exactly 40. At 40.000001
the first pivot is $-3/625000$.

## Locking and precision loss

For a tip-loaded cantilever with slenderness $r=L/h$ and $n$ equal linear
elements, full integration inflates the stiffness relative to the Timoshenko
continuum by $1+r^2/(3n^2)$ for the section used here. At $r=1000$ a single
element is $1000003/3$ times too stiff.

Selective reduced integration leaves a thin-limit tip displacement of
$1-1/(4n^2)$ times the Euler–Bernoulli value. It rises from $3/4$ at one element
to $16383/16384$ at 64. The [mesh error](https://interactivetextbooks.citg.tudelft.nl/computational-modelling/structural_linear/timoshenko_md.html)
vanishes under refinement. A pure end moment is reproduced exactly on every mesh.

A separate binary32 experiment compares the same reduced element with its exact
rational solution. Its exact second pivot is $1/3$ throughout.

| $L/h$ | Rounded pivot | Relative tip error, approximate |
|---:|---:|---:|
| 1,000 | 5/16 | 6.67% |
| 2,000 | 1/4 | 33.33% |
| 4,000 | 0 | singular solve |

## Native kernel

```sh
make
./build/beam list
printf '1 1 10 0 0 1 2\n' | ./build/beam batch auto
# 4 40 0 0 -2 0 2 -30 -5 30 5
```

The first three outputs are the bending form, the scaled geometric form and
the signed margin. The example has zero margin. See the [scaling, input limits
and verification methods](docs/methods.md) and the [C interface](csrc/beam.h).

One single-thread run measured the following million nodes per second. Each
sample processes 4,194,304 nodes. Medians of five samples include input range
checks, dispatch, both products, reductions and margin. Results depend on
hardware, compiler and cache behavior.

| Elements | Scalar | AVX2 | AVX-512F |
|---:|---:|---:|---:|
| 255 | 216.13 | 736.62 (3.41×) | 1,038.19 (4.80×) |
| 4,095 | 218.57 | 763.16 (3.49×) | 1,103.47 (5.05×) |
| 16,383 | 188.71 | 670.34 (3.55×) | 1,041.29 (5.52×) |

## Reproduction

`python3 -I -B src/certificates.py --emit` writes a fresh canonical stream.
Pass a file path instead to check a copy. `make regenerate` replaces the
[checked-in corpus](data/certificates.jsonl). `make manifest` hashes all tracked
files except `SHA256SUMS` itself. Stage new files before refreshing the manifest.

Licensed under [Apache-2.0](LICENSE).
