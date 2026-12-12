# Wire drawing, die angle and extrusion pressure

Drawing a wire from 4 mm to 3 mm removes **7/16 of its cross-sectional area**. With no back tension the die in the [Sachs slab calculation](certificates/mechanics.json) requires an exit stress of 7/8 of the flow stress. Apply a back tension of 1/4 of the flow stress and the same pass now requires **65/64**. The wire has lost its tensile reserve.

Why apply back tension at all? It unloads the die. On a smaller reduction, from 10 mm to 8 mm, the same change in tension brings the normal pressure at the exit down from 7/25 to 3/25. The limiting reduction falls from 1/2 to 3/7. The 4 mm to 3 mm pass lies between those two limits.

## Where the angle matters

A shallow die keeps the wire in contact with the wall for longer. A steep die demands more internal shear. For a true strain of 1/2, a friction coefficient of 1/32 and a unit coefficient of redundant work, the two costs balance at a half-angle of **1/8 radian**. Work per unit volume and drawing stress are normalised by the flow stress.

| Half-angle in radians | Homogeneous work | Wall friction | Redundant work | Drawing stress |
| --- | ---: | ---: | ---: | ---: |
| 1/64 | 1/2 | 1 | 1/64 | 97/64 |
| 1/8 | 1/2 | 1/8 | 1/8 | 3/4 |
| 1/2 | 1/2 | 1/32 | 1/2 | 33/32 |

The excess at any positive angle $\alpha$ is exactly $(\alpha-1/8)^2/\alpha$. This proves a strict minimum between the two failed passes. Prescribing diameters instead changes the calculation slightly. Drawing from 9 mm to 7 mm gives a logarithmic strain just above 1/2 and puts the optimum between 0.125328176271565644 and 0.125328176271565645 radians.

## A pass that changes sides on rounding

With homogeneous work alone, the single-pass ceiling is $1-e^{-1}$, about **63.21%** by area. The [limit certificate](certificates/limits.json) gives rational bounds for the strain and for the distance from breakage. Both bounds on the strain exceed one for diameters 17,793 and 10,792 in the same units.

Rounding the diameter ratio, its square, the logarithm and the reciprocal in turn to binary32 gives a safety factor of $1+2^{-23}$. The exact factor is **below one**. Even the sign of the margin depends on how the calculation is done.

## Following the material

The [three-pass schedule](certificates/mechanics.json) takes the diameter from 10 to 9 to 8 to 7. The product of the three retained area fractions is 49/100. Each intermediate pull supplies the back tension for the next die, so the internal contributions cancel when the work is summed.

In direct extrusion the billet slides against the container. With constant wall shear, increasing the billet length from one diameter to two raises the normalised pressure from 2 to 5/2. In indirect extrusion the billet stays still against the wall and the pressure remains 3/2. The [derivation](PROOFS.md#extrusion) also covers pressure-dependent wall shear.

The examples assume a constant flow stress. They identify tensile obstructions and quantify pressure relief. Establishing die life, seizure or central burst (chevron cracking) would also require evidence about wear, lubrication and damage in the material.

## Reproduction

The [build instructions](PROOFS.md#reproduction) include individual pass and schedule checks. The `check` target regenerates the certificates, tests injected faults and compares every output bit across the independent rational calculation, scalar C11, AVX2 and AVX-512F. The [batch](certificates/batch.json) has 131,071 rows. A single thread measures seven trials of each implementation. The `exact` target needs no particular processor instruction set.

[Apache 2.0 licence](LICENSE) · `WEIGHTS=0`
