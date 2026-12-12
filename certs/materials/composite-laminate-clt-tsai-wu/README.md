# Exact certificates for composite laminates

Moving the 0° plies from the outside to the inside of a symmetric cross-ply
leaves its in-plane stiffness unchanged. In the example here, the bending
ratio $D_{11}/D_{22}$ changes from $47/9$ to $9/47$. The
[stacking comparison](certificates/counterexamples/stacking_order.json)
gives both complete stiffness matrices.

This collection uses classical lamination theory to calculate laminate
stiffness, curvature after cooling and stress on each side of a ply
interface. It then examines first-ply failure under proportional loading.
Seven [theorem certificates](certificates/theorems) and eight
[counterexamples](certificates/counterexamples) contain the exact evidence.
All proof calculations use integers and rational numbers.

## What the calculations show

| Engineering question | Result |
| --- | --- |
| When does a laminate stay flat during cooling? | [Mirror symmetry](certificates/theorems/mirror_symmetry.json) cancels both the coupling matrix and the thermal moment when stiffness and thermal expansion match across the mid-plane. |
| Does coupling alone guarantee warpage? | A free `[0/90]` pair with unequal expansion coefficients develops [saddle curvature](certificates/theorems/cross_ply_saddle.json). [Matching the coefficients](certificates/counterexamples/matched_expansion.json) removes the curvature while leaving the coupling intact. |
| Is the membrane isotropic? | Equal plies in `[0/+45/−45/90]s` satisfy [all three membrane identities](certificates/theorems/quasi_isotropic_membrane.json). Their bending stiffness still depends on the stacking sequence. |
| Is the laminate stable? | All six [leading minors](certificates/theorems/laminate_stability.json) are positive for each of six stacks. A [Poisson ratio product](certificates/counterexamples/unstable_orthotropy.json) of one makes the normal compliance singular. |
| Is the strength envelope bounded? | The [ellipsoid](certificates/theorems/tsai_wu_ellipsoid.json) requires $F_{12}^2<F_{11}F_{22}$. At [equality](certificates/counterexamples/tsai_wu_singular.json) and [beyond](certificates/counterexamples/tsai_wu_indefinite.json), a biaxial ray stays inside the envelope at every load. |
| Can the two strength criteria disagree? | At local stresses of −720, −190 and 72 MPa, [maximum stress gives 19/20](certificates/counterexamples/maximum_stress_box.json) while the Tsai–Wu index reaches 57/50. |
| Which ply reaches its limit first? | The upper face of ply four reaches the [failure surface](certificates/theorems/first_ply_failure.json) at twice the reference load. |
| How much can rounding change a cure stress? | In a 45 µm carbon–epoxy laminate, [binary32 inversion](certificates/counterexamples/binary32_drift.json) shifts the longitudinal stress at the lower face by between −22 and −21 Pa. |

The [derivations](MECHANICS.md) give the sign convention, stability
conditions and exact failure envelopes. The examples assume perfectly
bonded, linearly elastic plies under plane stress. Cooling is uniform
through the thickness. Cure kinetics, tooling restraint, chemical
shrinkage, buckling and progressive damage lie outside the calculation.
The illustrative material properties carry no design approval.

## Reproducing the results

Follow the [build and verification guide](VERIFICATION.md) to run the
`check` target offline. It regenerates the certificates, checks their
digests, injects faults and compares scalar, AVX2 and AVX-512F results
against an independent rational calculation. The full check needs both
vector instruction sets. The rational checks run separately on other
processors.

The [C11 kernels](native/README.md) use a bounded four-ply grid. They
assemble the three stiffness blocks, recover local stresses at all eight
faces and evaluate the failure index for 4,096 schedules. The benchmark
reports the median process time over seven single-threaded trials.

[Apache-2.0 licence](LICENSE) · `WEIGHTS=0`
