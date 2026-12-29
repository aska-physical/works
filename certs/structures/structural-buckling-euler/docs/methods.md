# Verification methods

## What a record means

The corpus fixes the inputs, record order and representation. Each line is
one compact JSON object, with sorted keys and a final LF. Integer ticks,
indices and integer polynomial coefficients use JSON integers. Rational
values use reduced strings such as `"-7/3"` or `"1/1"`. Polynomial arrays start
with the constant term. All indices start at zero.

| Kind | Count | Content |
|---|---:|---|
| `element` | 3 | Local stiffness and consistent load |
| `beam` | 24 | Four supports, two meshes, point, uniform and combined load |
| `betti` | 8 | Work in both directions |
| `mechanism` | 2 | Admissible nonzero null vectors |
| `asymmetry` | 1 | Forged stiffness and unequal works |
| `effective_lengths` | 1 | Nominal factors and continuum enclosures |
| `buckling` | 12 | Four end pairs with 2, 4 and 8 elements |
| `locking` | 28 | Four slenderness ratios on seven meshes |
| `binary32` | 5 | Rounded elimination and comparison with exact arithmetic |
| `kernel` | 16 | Tick vectors, products, margin and physical scalings |

[Verification](../src/certificates.py) recomputes every expected line from
trusted inputs. It bounds each read by the expected size and checks the end
of the stream. This accepts exactly one canonical corpus. It never interprets
submitted expressions or allocates arrays from submitted dimensions. Use
the Python functions directly to explore other input cases.

The [mutation test](../tests/mutations.py) loads temporary copies with one
expression changed. A failed mathematical identity or a changed record
kills a mutant. Syntax, import and unexpected execution errors fail the test.
The [corruption test](../tests/corruptions.py) changes six numerical claims
and four structural features in separate copies of each record. Framing tests
also cover omission, reordering, repetition, truncation and excess input.

## Bending

[Beam assembly](../src/beam.py) uses degrees of freedom $(w_0,\theta_0,w_1,\theta_1)$
with $\theta=w'$. On a cell of length $\ell$, the cubic Hermite functions $N_i$
interpolate those four traces. The code integrates $EI\,N_i''N_j''$ and
$qN_i$ and checks the resulting arrays against the closed forms

$$
K_e=\frac{EI}{\ell^3}
\begin{pmatrix}
12&6\ell&-12&6\ell\\
6\ell&4\ell^2&-6\ell&2\ell^2\\
-12&-6\ell&12&-6\ell\\
6\ell&2\ell^2&-6\ell&4\ell^2
\end{pmatrix},\qquad
f_e=q(\ell/2,\ell^2/12,\ell/2,-\ell^2/12)^\mathsf{T}.
$$

Constraints prescribe zero displacement or rotation. On free indices $F$ the
solution satisfies $K_{FF}u_F=f_F$. On the entire mesh $Ku=f+R$ with reactions
$R$ supported only at constraints. The response to each unit generalized force
is a column of $K_{FF}^{-1}$. Differentiating both factors in
$U_h=u^\mathsf{T}Ku/2$ gives $\partial U_h/\partial f_i=u_i$.
The two independently computed works $f_1^\mathsf{T}u_2$ and
$f_2^\mathsf{T}u_1$ must agree.

For constant $q$, add $b(s)=qs^2(\ell-s)^2/(24EI)$ to the cubic on each
cell, with $s$ measured from its left endpoint. Its values and first
derivatives vanish at both ends and $EI\,b''''=q$. The correction is
energy-orthogonal to every cubic by two integrations by parts. Thus

$$
U=\int_0^L\frac{M^2}{2EI}\,dx
=U_h+\frac{q^2}{1440EI}\sum_e\ell_e^5
=\frac{P w(x_P)+q\int_0^L w\,dx}{2}.
$$

The records check $\partial U/\partial q=\int w\,dx$ by differentiating the
moment integral. With $M=EIw''$ and $V=-EIw'''$, the shear derivative is
$-q$. Endpoint actions $(-V(0),-M(0),V(\ell),M(\ell))$ sum to the reactions
and applied point forces. Place a mesh node at each point load.

## Critical loads

The [column code](../src/buckling.py) integrates $N_i'N_j'$ and checks

$$
G_e=\frac1{30\ell}
\begin{pmatrix}
36&3\ell&-36&3\ell\\
3\ell&4\ell^2&-3\ell&-\ell^2\\
-36&-3\ell&36&-3\ell\\
3\ell&-\ell^2&-3\ell&4\ell^2
\end{pmatrix}.
$$

For unit length and rigidity, compressive load $\lambda$ shifts the restricted
matrix to $K-\lambda G$. Both unshifted forms must be positive definite.
For $m$ active degrees of freedom the determinant has degree $m$. Fraction-free
elimination at $0,-1,\ldots,-m$ and Newton interpolation recover its
coefficients up to positive scale. The Sturm variation count drops by zero
from zero to the lower endpoint and by one through the upper endpoint.

The lower matrix has only positive pivots. At the upper load $\lambda_+$
exactly one pivot $D_j$ is negative. With $LDL^\mathsf{T}=K-\lambda_+G$
and $L^\mathsf{T}v=e_j$, direct substitution gives

$$
v^\mathsf{T}(K-\lambda_+G)v=D_j<0,\qquad
\lambda_-<\lambda_{1,h}\le
\frac{v^\mathsf{T}Kv}{v^\mathsf{T}Gv}<\lambda_+ .
$$

The unpivoted factorization rejects a zero pivot. Both endpoints avoid roots.
Conforming Hermite fields give upper bounds on the continuum minimum.
A discrete lower bound alone cannot bound that minimum from below.

### Separate continuum enclosures

Set $z^2=PL^2/EI$. On a unit span the mode solves
$w''''+z^2w''=0$, so it lies in the span of $1,x,\cos(zx),\sin(zx)$.
At a fixed end set $w=w'=0$, at a pin $w=w''=0$, and at a free end
$w''=w'''+z^2w'=0$. Eliminating the four coefficients gives the following
equations for positive $z$.

| Ends | Characteristic equation |
|---|---|
| Fixed–free | $\cos z=0$ |
| Pinned–pinned | $\sin z=0$ |
| Fixed–pinned | $\sin z-z\cos z=0$ |
| Fixed–fixed | $2\sin(z/2)(2\sin(z/2)-z\cos(z/2))=0$ |

For $y=z^2$ the sine and fixed–pinned equations, divided by $z$ and $z^3$
respectively, have power series with coefficients
$(-1)^m/(2m+1)!$ and $(-1)^m 2(m+1)/(2m+3)!$.
On $0\le y\le25$ the tail terms decrease in absolute value from degree 13
onward. Degree 13 truncations are lower bounds and degree 14 truncations
are upper bounds. Sturm counts show that each lower polynomial stays positive
from zero through the reported lower endpoint. Even the upper polynomial is
negative at the upper endpoint, proving existence of a first root between them.
The sine root gives $\pi^2$. Scaling it by $1/4$ and $4$ gives the fixed–free
and fixed–fixed results, since the first positive fixed–pinned root exceeds $\pi$.

## Shear locking

The [shear calculation](../src/shear.py) uses unit length, $EI=1/3$, a
rectangular section, Poisson ratio $1/4$ and shear correction $5/6$. With
$r=L/h$ this gives shear rigidity $S=4r^2/3$. On a linear element of length
$a=1/n$ let $\bar\gamma=\Delta w/a-(\theta_0+\theta_1)/2$. Direct integration
of the squared affine shear strain gives

$$
2U_e=\frac{EI}{a}(\Delta\theta)^2+
Sa\left(\bar\gamma^2+\frac{(\Delta\theta)^2}{12}\right).
$$

The extra bending rigidity is $Sa^2/12$. Midpoint integration of shear removes
this term. For unit tip force, the mean shear is $1/S$ and the midpoint
moment is $1-x_\mathrm{mid}$. Summing the rotation increments and mean
rotations uses $\sum a(1-x_\mathrm{mid})^2=1/3-a^2/12$, giving

$$
w_\mathrm{full}=\frac{1+1/S}{1+r^2/(3n^2)},\qquad
w_\mathrm{reduced}=1-\frac1{4n^2}+\frac1S.
$$

The Euler–Bernoulli tip displacement equals one. The reduced error is bounded
by $1/(4n^2)+3/(4r^2)$, so any joint refinement and thin-beam limit converges.
A unit end moment has constant curvature and zero mean shear.
Both load cases are checked against the assembled weak equilibrium, including
the reactions.

The one-cell reduced system has diagonal entries $S$ and $EI+S/4$ and
off-diagonal $-S/2$. Its infinity-norm condition number is $9r^2$ for $r\ge1$.
The Schur complement subtracts $S/4$ from $EI+S/4$. Each input and arithmetic
operation is rounded to nearest binary32 with ties to even using rational
arithmetic. An independent test repeats the examples using single-precision
storage. When the pivot vanishes, the record reports failure without dividing.

## Band kernel

The C API accepts a uniform mesh with $1\le n\le16383$ and disjoint input,
output and result buffers. Interleave integer ticks
$x=T(w_0,\ell\theta_0,\ldots,w_n,\ell\theta_n)$ at positive scale $T$.
The kernel operates on dimensionless matrices $A$ and $B$ assembled from
the unit-cell $K_e$ with $EI=1$ and $30G_e$. Set constrained entries to zero
before the call. The output includes the support entries.

```text
input    n p q x[0] ... x[2n+1]
output   N D margin (Ax)[0] ... (Ax)[2n+1] (Bx)[0] ... (Bx)[2n+1]
```

Use whitespace-separated decimal integers of at most 19 digits, optionally
prefixed with a minus sign. Each input consumes exactly $2(n+1)$ ticks after
the three header integers. A failed stream returns nonzero and can already
have emitted preceding records. Check exit status before accepting the batch.

For $N=x^\mathsf{T}Ax$ and $D=x^\mathsf{T}Bx$, the physical energy and
Rayleigh load are

$$
U_h=\frac{EI\,N}{2\ell^3T^2},\qquad
P_R=\frac{30EI\,N}{\ell^2 D}\quad(D>0).
$$

For the physical products multiply each pair of $Ax$ by
$EI\,\mathrm{diag}(1,\ell)/(\ell^3 T)$ and each pair of $Bx$ by
$\mathrm{diag}(1,\ell)/(30\ell T)$. Set $p/q=P\ell^2/(30EI)$ with
$p\ge0,q>0$. The sign of $qN-pD$ is the sign of the shifted quadratic
form **in this direction**. A positive margin on one vector cannot establish
positive definiteness.

The input limit is $2^{20}$ ticks in magnitude. Absolute row sums are bounded
by 60 and 150. Every product operand fits in 32 signed bits, including
stiffness outputs. Widening multiplies and reductions use signed 64-bit lanes.
Absolute sums are bounded by $2^{15}\cdot150\cdot2^{40}<2^{63}$.
Both $qN$ and $pD$ must fit separately in signed 64 bits.

The [C self-test](../csrc/main.c) integrates squared derivatives of local
cubics and recovers each force by polarization. The [Python oracle](../src/oracle.py)
independently integrates derivative products with five-point Boole quadrature.
The kernel uses neither verifier's table nor its integration code. Of 180
trials, 144 exercise the fixed-point domain and 36 transfer physical solutions
to ticks. These include all 12 unit-span beam cases and both endpoints of all
12 buckling brackets. The latter recheck the signs after rounding each trial
vector. The scalar fallback needs no vector instructions. On supported x86
builds automatic dispatch prefers AVX-512F, then AVX2, then scalar.
