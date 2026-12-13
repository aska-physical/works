# Exact manipulator kinematics

Eight distinct joint configurations reach the same 6R tool pose. Every entry agrees
exactly under both Denavit–Hartenberg (DH) and product-of-exponentials (PoE)
forward kinematics.

```text
          [ -24/125  -107/125   12/25    3   ]
[R | p] = [  93/125    24/125   16/25    4   ]
          [ -16/25     12/25     3/5     5/2 ]
```

The [certificate corpus](data/certificates.jsonl) contains 60 regular
configurations and 11 obstruction or numerical witnesses. Python recomputes
all 71 records with the standard library. A separate C verifier checks the
regular configurations. A fixed-point C library evaluates batches of rigid
transforms and static joint torques.

## Reproduce

Use Python 3.10+, Make, a C11 compiler with signed `__int128` and checked
arithmetic builtins, address and undefined-behavior sanitizers, and
`sha256sum` on Linux. The Python code uses only the standard library. All inputs
are included.

```sh
make check                           # checksums, native tests, Python parity, sanitizers
make bench                           # median throughput and speedups
python3 -I -B src/certificates.py    # recompute and verify the corpus alone
```

`make test` runs the checks without the manifest. `make data` regenerates the
corpus. `make sums` hashes every tracked file except the manifest itself.
All targets run serially with `OMP_NUM_THREADS=1`. The three Python modes
are `-I -B`, `-I -O -B` and `-I -B -W error`.

## Exact results

| Arm | Task | Cases × branches | Records | First squared manipulability |
| --- | --- | ---: | ---: | ---: |
| Planar 2R | xy position | 4 × 2 | 8 | 324/25 |
| Spatial 3R | xyz position | 4 × 4 | 16 | 171396/625 |
| Spherical wrist 6R | Full pose | 4 × 8 | 32 | 171396/625 |
| Redundant 7R | Forward pose and self-motion | 4 configurations | 4 | 154994114466/244140625 |

All regular records have zero DH–PoE residual, proper rotations
($R^T R=I$, $\det R=1$), and zero virtual-work residual. All 56 inverse
solutions meet their stated targets exactly. Changing elbows on the 2R
arm changes orientation. The 3R position branches also differ in orientation.
For both arms, imposing each recovered full pose leaves just its own solution.

A joint is a pair $(c,s)$ with $c^2+s^2=1$. A rational half-angle tangent
$t$ gives $((1-t^2)/(1+t^2),2t/(1+t^2))$. The pair $(-1,0)$ covers the
half turn. [The solver](src/kinematics.py) uses integer square roots of
both parts of a reduced fraction and checks the result by squaring.

* The planar links have lengths 3 and 2. The spatial shoulder is at
  $(0,0,1)$ with yaw about $z$ and pitches about local $-y$.
* The 6R wrist has intersecting ZYZ axes and a tool offset of $1/2$ along
  its final $z$. Subtracting that offset gives the wrist center. The
  signed radial distance selects the shoulder, the law of cosines gives
  both elbow signs, and the residual rotation gives both wrist flips.
  The labels record the signs of radius, elbow sine and wrist middle sine.
* The 7R extension rotates about local $-y$ after the tool offset and adds
  one unit along its new $x$. Its full geometric Jacobian has rank six.

`solve(n, p, r=None)` accepts integer or fraction coordinates. Pass a
rotation to enforce the complete pose, required for 6R. A violated distance
bound returns no solutions. Shoulder-axis degeneracy, wrist poles and
irrational roots raise exceptions. With `rational_wrists_only=True`, the
solver skips nonsquare wrist branches. An empty subset cannot establish
unreachability over the reals. The finite certificates assume rigid links,
unrestricted revolute joints and no collision constraints.

## Differentials and loads

The geometric Jacobian stacks linear velocity at the tip above spatial
angular velocity, both in base coordinates. Each column uses the joint
axis and its moment arm. Differentiating each DH factor independently gives
the same linear velocity and the skew matrix $\dot R R^T$. Analytical
coordinates are position for 2R and 3R, position plus tool ZYZ angles
for 6R, and position plus nine row-major rotation entries for 7R. The
6R analytical chart requires a nonzero rational middle-angle sine.

The first `task_rows` rows of `J` form $J_t$ for Yoshikawa's
$w^2=\det(J_t J_t^T)$. The full six rows pair with force and moment at
the tip. For $\tau=J^T F$, the checker tests
$F^T(J\dot q)=\tau^T\dot q$ on 1,704 basis pairs and on each recorded
load and velocity. Bilinearity extends the basis checks to arbitrary
rational pairs at these configurations.

For each 7R case Python computes $P=I-J^T(JJ^T)^{-1}J$ and verifies
$JP=0$, $P^2=P=P^T$ and $P\dot q\ne0$. The [native verifier](csrc/verify.c)
propagates local frame columns, recomputes the pose, Jacobian, target,
torques and power, and sums squared maximal minors for $w^2$. For 7R,
signed minors form a null vector $v$. The checker verifies $w^2 P=vv^T$
and the projected motion. Its reduced fractions reject intermediate
overflow. Python handles enumeration, analytic derivatives, obstruction
witnesses and stream validation.

## Singularities and floating-point error

* **Elbow.** At radii 1 and 5 the planar task has rank one and $w^2=0$.
  The unit vector $(3/5,4/5)$ lies in $\ker J_t^T$. Velocity along it is
  impossible to first order. A radial force produces zero joint torque.
* **Workspace.** For each inverse problem the squared arm distances
  $81/100$ and $2601/100$ violate the interval $[1,25]$. The 6R targets
  specify orientation and measure distance to the wrist center.
* **Wrist.** At $q_5=0$ the ZYZ rate map drops from rank three to two.
  The rate $(1,0,-1)$ gives zero angular velocity. The missing direction
  is $(-7/25,24/25,0)$ in the wrist base. Quaternion composition stays
  regular with tangent matrix $H^TH=I/4$. The physical wrist still loses
  an axis and the full geometric Jacobian drops from rank six to five.

[The numerical witnesses](src/drift.py) use a separate unit-link planar
arm at rest, unit joint inertia and compensated loads. A radial acceleration
command $a$ gives $J\tau=a$. For these invertible matrices $J^+=J^{-1}$.
The large demand comes from inversion. Direct static $J^T a$ stays small.

| Arithmetic | Exact second torque | Rounded second torque | Relative error | Rounded peak / damped peak |
| --- | ---: | ---: | ---: | ---: |
| binary32 | −268435456/25 | −16777216 | 9/16 | ≈ 2.25 × 10¹⁰ |
| binary64 | −144115188075855872/25 | −9007199254740992 | 9/16 | ≈ 6.49 × 10²⁷ |

The two examples use different elbow distances from singularity.
The unfused two-by-two solve checks each rounding against adjacent
representable values. Exact bounds give
$0<\det(J)^2/\mathrm{tr}(JJ^T)\le\sigma_{\min}^2\le\lVert J^Ta\rVert^2<\lambda^2$
for $\lambda=1/100$. Damped least squares solves
$(J^T J+\lambda^2 I)\tau=J^T a$. Its squared tracking error exceeds $99/100$
for a unit request. The smaller command sacrifices nearly all tracking.

## Fixed-point throughput

[The C interface and arithmetic bounds](csrc/README.md) cover 0–13 links
per chain. Input transforms use a one-fifth grid. The caller supplies a
6 × 6 Jacobian and wrench on a $2^{-16}$ grid. The kernel retains the
exact product scales in signed 64-bit outputs. Quantization occurs before
the call. Runtime dispatch uses scalar, AVX2 or AVX-512F with scalar tails.

| Links | Scalar | AVX2 | AVX-512F |
| ---: | ---: | ---: | ---: |
| 1 | 15.262 | 35.187 (2.306×) | 47.344 (3.102×) |
| 6 | 5.502 | 12.815 (2.329×) | 18.945 (3.443×) |
| 13 | 2.664 | 5.604 (2.104×) | 8.170 (3.067×) |

One x86-64 run, in millions of chains with torque per second. Each entry
is the median of seven rounds on 4,096 samples. Timings include validation
and the call boundary, excluding fixture creation. The build disables
automatic loop vectorization and retains explicit intrinsics. Results
depend on processor, compiler and load.

## Verification coverage

| Check | Result per run with both vector paths |
| --- | ---: |
| Unit tests | 19 passed |
| Arithmetic source mutations compiled in memory | 189 / 189 killed |
| Corrupt records and streams | 9,444 / 9,444 rejected |
| Independent native field and format faults | 4,800 / 4,800 rejected |
| Native batch comparisons | 952 passed |
| Invalid batch calls | 122 rejected without writes |
| Oracle comparison across automatic and three forced paths | 771,120 words, 0 differing bits |

The [batch oracle](tests/batches.py) multiplies full homogeneous integer
matrices and checks 10,710 chains in 252 batches per path. Unavailable
instruction sets are skipped and forced requests for them must fail.
The [stream verifier](src/certificates.py) requires canonical, ordered
JSON Lines and compares bounded reads with recomputed bytes. Rational
fields use reduced strings. Floating results use hexadecimal strings.
The native tests pass selected fields through a separate arithmetic checker.

[Apache-2.0](LICENSE)
