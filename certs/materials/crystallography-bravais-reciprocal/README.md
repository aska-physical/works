# Bravais lattices and reciprocal-space certificates

This repository checks lattice duality, diffraction selection rules, lattice
basis changes and rotational obstructions. The mathematical certificates use
integers and rational numbers. A separate experiment measures binary32 leakage
at reflections whose exact intensity is zero.

## Reproduce

The checks require Python 3.10+ and its standard library, Make,
a POSIX shell, diff, sha256sum and a C11
compiler with address and undefined behavior sanitizers. The x86 build uses
function target attributes and runtime CPU detection. Unsupported SIMD paths
are skipped.

```sh
make check
```

The command fixes `OMP_NUM_THREADS=1`. It regenerates the data in temporary
directories and verifies the committed bytes under `python3 -I -B`,
`python3 -I -O -B` and `python3 -I -B -W error`. It also runs the native
checks, sanitizer build, mutation tests and benchmarks. Use `make bench` for
timings alone or `make regenerate` to replace the fixtures and their manifest.

[generate.py](generate.py) uses cross products, site sums and polynomial
division. [verify.py](verify.py) independently derives the expected records
using row reduction, congruences and polynomial products. It checks the file
set, SHA-256 manifest and each canonical JSON line. Neither script imports
the other. The [C verifier](native/README.md) has its own site, Gram and
determinant calculations.

| File in [data](data) | Rows | Coverage |
| --- | ---: | --- |
| `lattices.jsonl` | 9 | Primitive cells, motifs, duals, volumes, metrics, Laue and spacing examples |
| `shells.jsonl` | 3 | First three cubic shells and squared packing fractions divided by $\pi^2$ |
| `structures.jsonl` | 448 | Seven structures times every Miller triple modulo four |
| `rotations.jsonl` | 10 | Five rotations and five polynomial obstructions |
| `changes.jsonl` | 5 | Two equivalent bases and three proper sublattices |
| `leakage.jsonl` | 3 | Binary32 real, imaginary and intensity words in hexadecimal |
| `native.jsonl` | 731 | Signed grid $[-4,4]^3$ and two large triples with integer matrices |

Rationals use reduced fraction strings. Matrix rows are serialized in order.
The basis vectors are **columns**. Polynomial coefficients start at degree zero.

## Direct and reciprocal cells

For direct basis $A$ and dimensionless dual $B=A^{-\mathsf T}$ the verifier checks

$$
A^{\mathsf T}B=I,\qquad
|\det A|\,|\det B|=1,\qquad
(An)\cdot(Bh)=n^{\mathsf T}h.
$$

The nine coefficients of the first identity prove the last one for **all**
integer $n,h$. Translates of the reciprocal Voronoi cell tile space up to
boundaries, since every point has a nearest lattice point. Thus the first
Brillouin zone has the same volume as a primitive reciprocal parallelepiped.
Its physical volume is $(2\pi)^3/|\det A|$. The factor $2\pi$ stays symbolic.
For every nonzero index $h$ in the primitive basis, the level planes of
$(Bh)\cdot x$ at consecutive integers give
$d_h^{-2}=h^{\mathsf T}B^{\mathsf T}Bh=\|Bh\|^2>0$. For coprime indices each
level contains lattice points. A common divisor greater than one gives a
higher harmonic.

Write $J$ for the all-ones matrix, $C=(J-2I)/2$ and $D=(J-I)/2$.
Since $J^2=3J$, $C^{\mathsf T}(2D)=D^{\mathsf T}(2C)=I$.

| Cell | Direct basis | Volume | Dual basis | Dual volume |
| --- | --- | --- | --- | --- |
| SC | $aI$ | $a^3$ | $I/a$ | $1/a^3$ |
| BCC | $aC$ | $a^3/2$ | $2D/a$ (FCC) | $2/a^3$ |
| FCC | $aD$ | $a^3/4$ | $2C/a$ (BCC) | $4/a^3$ |

The fixtures take $a=1$. Diamond adds a second site at $(1,1,1)/4$ to FCC.
The simple and centered tetragonal bases are $T$ and $TC$ with
$T=\operatorname{diag}(1,1,3/2)$. The orthorhombic basis is
$\operatorname{diag}(1,3/2,2)$. Adding $1/3$ to its top right entry gives
the monoclinic example. The rhombohedral basis $(4I+J)/5$ gives equal
lengths and pairwise cosine $11/27$.

The first three shell counts are $(6,12,8)$ for SC, $(8,6,12)$ for BCC
and $(12,6,24)$ for FCC. Enumeration in half-edge coordinates through
squared radius 12 needs only coordinates from −3 to 3. The squared packing
fractions have ratio $16:27:32$ in that order. [The packing proof](PACKING.md)
establishes the upper bound for arbitrary three-dimensional Bravais lattices
and gives the two-site HCP construction that matches FCC.

## Diffraction in conventional coordinates

Use integer site coordinates $q_j$ in quarter-cell units and real integer
scattering factors. Each site contributes $f_j i^{h\cdot q_j}$, so the
64 residue triples cover every signed conventional Miller triple. The two
species amplitudes `a` and `b` store integer real and imaginary parts.
The intensity array multiplies $(f_A^2,f_A f_B,f_B^2)$ in that order.

Let $s=h+k+l$, $p=(-1)^s$ and $L=4$ for equal parities, $0$ otherwise.
The FCC sum is $1+(-1)^{h+k}+(-1)^{h+l}+(-1)^{k+l}=L$.

| Structure | Amplitude | Intensity |
| --- | --- | --- |
| SC | $1$ | $1$ |
| BCC | $1+p$ | $4$ for even $s$, otherwise $0$ |
| FCC | $L$ | $16$ for equal parities, otherwise $0$ |
| Diamond | $L(1+i^s)$ | $64$ for all even and $4\mid s$, $32$ for all odd, otherwise $0$ |
| NaCl | $L(f_A+p f_B)$ | $L^2(f_A+p f_B)^2$ |
| CsCl | $f_A+p f_B$ | $(f_A+p f_B)^2$ |
| Zincblende | $L(f_A+i^s f_B)$ | $L^2(f_A^2+2\Re(i^s)f_A f_B+f_B^2)$ |

For diamond both (200) and (222) cancel because $i^s=-1$. The glide
$(x,y,z)\mapsto(x+1/4,y+1/4,1/4-z)$ permutes the eight sites modulo one.
It forces $F_{hk0}=i^{h+k}F_{hk0}$, which forbids (200). The (222)
cancellation depends on the identical point scatterers. Bonding charge can
produce measurable [Si (222) intensity](https://journals.iucr.org/j/issues/2015/02/00/zr5001/index.html).

At **NaCl (111)** the intensity is $16(f_A-f_B)^2$. Equal species fill a
simple cubic lattice of edge $a/2$. At **zincblende (111)** the relative
phase is $-i$, giving $16(f_A^2+f_B^2)$. Equal nonzero factors give the
diamond value $32f_A^2$. Zincblende **(200)** gives $16(f_A-f_B)^2$.

## Symmetry and changes of basis

If $R$ maps $A\mathbb Z^3$ onto itself, both $M=A^{-1}RA$ and its inverse
have integer columns. Thus $\det M=\pm1$ and $\operatorname{tr}R$ is integral.
A proper spatial rotation has eigenvalues $1,z,z^{-1}$. In the plane omit
the axial eigenvalue. In either case $t=z+z^{-1}$ is an integer in $[-2,2]$.
The equations $z^2-tz+1=0$ for $t=-2,-1,0,1,2$ give orders $2,3,4,6,1$.
For an improper spatial isometry fixing the origin the axial eigenvalue is
$-1$, so the same trace test applies and the order is the lcm with two.
A planar reflection has order two. Each allowed example checks an exact
order and a positive definite metric $G$ with $M^{\mathsf T}GM=G$.

For a primitive $n$th root $z$, write
$\Phi_n(X)=X^{\deg P_n}P_n(X+X^{-1})$. The following real polynomials
exclude the five requested orders.

| $n$ | $P_n(t)$ |
| ---: | --- |
| 5 | $t^2+t-1$ |
| 7 | $t^3+t^2-2t-1$ |
| 8 | $t^2-2$ |
| 10 | $t^2-t-1$ |
| 12 | $t^2-3$ |

The verifier expands each substitution and checks the divisor product
$\prod_{d\mid n}\Phi_d(X)=X^n-1$. Each monic quadratic or cubic has no
integer root dividing the constant term, hence is irreducible over the
rationals. In particular no integral trace can realize the indicated order.

An integral nonsingular change $A'=AU$ gives $B'=BU^{-\mathsf T}$.
The sublattice index equals the volume ratio $|\det U|$, since each coset
contributes one representative to a half-open sublattice cell. At index
one the adjugate formula gives integral inverse changes in both spaces.
Otherwise some standard vector $v$ has nonintegral $U^{-1}v$, as an
integral inverse would have integral determinant. Then $Av$ is missing.
For example $\operatorname{diag}(2,1,1)$ omits the first direct vector.
The verifier counts cosets by reducing $U^{-1}v$ modulo one for all $v$
modulo the index, a period by the adjugate formula.

## Leakage and fault tests

[leakage.py](leakage.py) rounds $\pi/2$, the product with each quarter-phase
integer, each trigonometric result, all additions and both squares to
binary32. The trigonometric calls use binary64 before rounding. The verifier
checks the resulting words independently with rational arithmetic. It uses
$\pi/2=8\arctan(1/5)-2\arctan(1/239)$, alternating series bounds, quadrant
reduction and Taylor bounds. Both ends of each enclosure must round to the
same binary32 value using ties to even.

| Structure | Forbidden triple | Exact intensity | Rounded calculation, approximately |
| --- | --- | ---: | ---: |
| BCC | (999999, 1000000, 1000000) | 0 | 0.0326081 |
| FCC | (999999, 1000000, 1000000) | 0 | 0.224553 |
| Diamond | (999998, 1000000, 1000000) | 0 | 0.0215617 |

The Python checks corrupt each scalar field and test altered bundles with
fresh checksums. Native checks cover a $65^3$ grid, unaligned batches,
tail lengths, output bit flips and malformed records. [faults.py](faults.py)
changes individual formulas in temporary source copies. A mutant must
produce the expected failure for its dataset or kernel. A build error or
crash fails the test.

## License

[Apache-2.0](LICENSE)
