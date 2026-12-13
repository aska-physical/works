# Integer verification kernels

Each call evaluates 16 independent laminates. The scalar, eight-lane AVX2
and sixteen-lane AVX-512F implementations use the same integer polynomial.
The driver checks CPU support before calling any vector code. All three
implementations must run for the check to pass.

## Input grid and units

The four plies run from the lower face to the upper face. A through-thickness
tick is 1/16 mm. The half-thickness of a ply is one or two ticks. The lower
face of the laminate lies at minus the sum of the four half-thicknesses.
Each angle supplies the integers $c=50\cos^2\theta$ and
$p=50\cos\theta\sin\theta$. The driver checks that
$0\le c\le50$, $|p|\le25$ and $p^2=c(50-c)$.

The illustrative reduced stiffnesses $(Q_{11},Q_{12},Q_{22},Q_{66})$
are $(140,3,10,5)$ GPa. Six entries per symmetric matrix are stored in
the order 11, 12, 16, 22, 26, 66. Divide the integers by the scales below
to obtain the stated units.

| Output | Scale | Units |
| --- | ---: | --- |
| A | 40,000 | GPa mm |
| B | 1,280,000 | GPa mm² |
| D | 30,720,000 | GPa mm³ |
| Ply stresses | 50 | MPa |
| Failure index | 11,250,000,000 | dimensionless |

The three stiffness scales are $2500 n 16^n$ for $n=1,2,3$. This
absorbs both the rotation denominator and the divisor in each integral.

The prescribed mid-plane strain components range from −7 to 7 in units
of 1/1000 strain. The corresponding curvatures range from −1 to 1 in the
same strain units per tick. At both faces of every ply the kernel rotates
the resulting strain, including engineering shear, to the material axes.
It subtracts the transverse free thermal strain (−5 to 0 in the same units)
before applying the local stiffness. Longitudinal thermal strain is zero.
The prescribed deformations exercise stress recovery independently of a
laminate equilibrium solve.

The fibre tensile and compressive strengths are 1500 and 1000 MPa. The
transverse strengths are 50 and 150 MPa and the shear strength is 75 MPa.
With $F_{12}=-1/300000$ MPa⁻² and scaled local stresses $(x,y,t)$,
the cleared index is

$$
x(3x-30y-75000)+y(600y+3000000)+800t^2.
$$

A strict exceedance of the index scale sets every bit of a 64-bit mask.
Equality gives a zero mask. The widening products split even and odd
columns, so column $j$ occupies parity $j\bmod2$ and offset
$\lfloor j/2\rfloor$ in the index and mask arrays.

## Arithmetic bounds

The caller of a kernel must respect the grid above. The driver validates
the inputs before dispatch. All following bounds use absolute values.

* Squared rotation factors are at most 2500 and $p^2\le625$. The
  expanded transformed stiffness entries are below 400,000. For example
  the 11 entry is bounded by $150\cdot2500+26\cdot625$.
  Surface coordinates are at most 8 ticks. Even bounding each power
  difference by 1024 gives a four-ply sum below 1,638,400,000.
* Strain components at a surface are at most 15. After rotation and
  thermal correction the scaled normal strains are bounded by 1125
  and 1375, and the scaled engineering shear by 2250. Thus the local
  stress integers are bounded by 162,000, 18,000 and 11,250.
* The linear factors multiplying the stresses in the cleared polynomial
  are bounded by 1,101,000, 13,800,000 and 9,000,000. All operations so
  far fit signed 32-bit arithmetic. The final products use signed widening
  multiplies and their absolute sum is below 530,000,000,000, well within
  the signed 64-bit range.

## Reproduction and timing

Every check regenerates the reference data and verifies the committed
SHA-256 digest. The generator enumerates all 4096 ordered four-ply stacks drawn
from 0°, 90°, ±45° and the four signed inclinations with cosine 3/5 or 4/5.
It forms the strain rotation matrix and evaluates its stiffness congruence
by rational matrix multiplication. The generator checks that there are
4096 different loadings and 23,472 distinct local stress triples across
32,768 ply faces. Of these faces, 16,930 lie below the limit, one lies
exactly on it in pure shear and 15,837 exceed it.

The driver counts every differing bit in the 9,699,328 output bits per
path against the rational reference and in all three pairwise comparisons.
The sanitised build repeats these checks. Twelve separately compiled
source mutations change the stiffness, thickness integration, recovery
or failure calculation. A mutation counts as detected only if the altered
path alone disagrees with the reference and the driver reports a numerical
mismatch. A compilation error or a crash fails the suite.

The single-threaded benchmark measures process CPU time for 192 passes
over the corpus per trial. It rotates the order of the three paths over
seven trials and reports the ratio of the scalar median to each median.
Each timed loop includes all three calculations, output stores and a
running checksum. Generation, input parsing and verification are outside
the timed region. Only the timing report uses floating-point arithmetic.
