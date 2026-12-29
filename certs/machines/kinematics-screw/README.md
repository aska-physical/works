# kinematics-screw-certs

Two independent programs verify the same 79 rational certificates for spatial
motion, linkages and manipulator singularities. Python uses integers and
`fractions.Fraction`. C11 uses checked `__int128` rational arithmetic. A separate
integer kernel compares batches of six-joint forward kinematics across Python,
scalar C and AVX-512F.

## Run the checks

The full audit runs on Linux with Python 3.10 or newer, GCC with `__int128` and
its address and undefined-behavior sanitizers, GNU Make and coreutils. No
Python packages, external math libraries, network access or GPU are needed.

```sh
make test
sha256sum -c SHA256SUMS
```

For just the certificate verifiers, run these commands from the repository root.

```sh
make build/opt/verify
python3 -I -B python/verify.py data/certificates.txt
build/opt/verify data/certificates.txt
```

Each verifier writes one line on success. Both must print

```text
62b70f8d2dcb006f986db0f9c0285858cb2bf1d91b9b7997a11ac4c7e3717735
```

This is SHA-256 of the exact accepted bytes. The verifiers check the mathematics,
record counts and distinct Bennett parameters before comparing the digest with
the pinned value. An invalid file exits with code 1 and a diagnostic on stderr.

## What the certificates establish

| Records | Count | Witnesses |
| --- | ---: | --- |
| `group` | 6 | Unit dual quaternions, products, inverse, double cover, homogeneous matrices and Cayley chart |
| `screw` | 21 | Three screw motions, each with powers from −2 through 4 and a recovered axis |
| `line` | 4 | Plücker condition, instantaneous pitch and power |
| `ball` | 7 | Joint twist bases of dimensions 1 through 5 and their reciprocal wrench bases |
| `lie` | 4 | Motor brackets and nested brackets |
| `planar` | 7 | Four-bar coordinates, Grashof classes and Jacobian ranks |
| `bennett`, `broken` | 16 + 1 | Spatial closure, rank, nonzero minor, joint rates and a perturbed control |
| `arm` | 9 | Three regular poses and two each at wrist, elbow and shoulder singularities |
| `platform` | 4 | Two regular poses and two Hunt–Fichter quarter-turn singularities |

**Rigid motion.** The unit and Study equations are checked exactly.
Both programs also test associativity on all 512 ordered dual-quaternion
basis triples and Jacobi on all 216 twist basis triples. Trilinearity makes
these algebra checks exhaustive. A rational rotation matrix can lack a
rational unit quaternion lift. The screw records encode the angle by its
quarter-angle tangent and keep axial travel exact. See [motors and screw
systems](docs/motors.md) for the pitch convention and the identity and
translation exceptions.

**Linkages.** For the Bennett 4R with alternating lengths 3 and 4, the joint
parameters obey $uv=-5$. Every sampled product is $I_4$ and every loop
Jacobian has rank 3 despite the generic mobility count of −2. Clearing
denominators gives polynomials of degree at most eight. The 16 distinct roots
certify closure along the family. Increasing the common second length by
$1/1000$ at $u=1$ gives translation $(9,-12,3)/13000$ and rank 4.
The [four-bar derivation](docs/linkages.md) explains the directed DH twists
and the planar change-point rank drop.

**Singularities.** Every regular matrix passes a Bareiss determinant check,
two inverse products and an exact solve. Every singular matrix has rank 5
and carries nonzero left and right null vectors. At a positive quarter turn
the platform loses control of the twist $(0,0,1,0,0,-10)$.
See [arm and platform geometry](docs/singular.md) for frame conventions.
The optional `python3 -I -B python/drift.py` demo shows two exact inputs
that round to the same binary64 value. It runs separately from verification.

## Forward kinematics

`make bench` checks every output byte and times the two optimized C kernels.
On x86, runtime CPU and OS support select AVX-512F. `--scalar` forces the
baseline path. The following measurements come from one Intel Core i9-11900H
run with GCC 16.2 and `-O3`. Each time is the median of 15 trials in
nanoseconds per batch. Packing, validation and serialization are excluded.

| Six-link chains | Scalar ns | AVX-512F ns | Speedup | Differing bits |
| ---: | ---: | ---: | ---: | ---: |
| 4,096 | 286,316 | 38,891 | 7.362× | 0 |
| 16,384 | 1,757,010 | 245,987 | 7.142× | 0 |
| 65,536 | 5,755,767 | 2,132,644 | 2.698× | 0 |

Timing depends on the host and memory traffic. See [integer kernel](docs/kernel.md)
for the lane bounds, input sequence and binary layout.

## Audit and scope

`make check` regenerates the corpus in memory, compares four Python modes
and two C builds, exercises 51 boundary cases and runs the batch comparisons.
`make test` adds 5,158 single-field mutations and up to 31 source mutations.
[Verification details](docs/verification.md) describe the acceptance rules,
mutation criteria and memory accounting.

`WEIGHTS=0`

Law-4 novelty tag — `N0` kinematics/mechanics, `N1` engineering candidate for independent cross-language exact certification & verified AVX-512F dual-quaternion kernel.

[MIT license](LICENSE) © 2026 aska-physical Contributors.
