# Characteristic matrices and power certificates

Take normal incidence in a nonmagnetic stack. The positive real admittance
of each medium is its refractive index in units of vacuum admittance.
A layer with phase $\phi$, cosine $u$ and sine $v$ has characteristic matrix

$$
L(y,u,v)=
\begin{pmatrix}u&i v/y\\i y v&u\end{pmatrix},
\qquad \det L=u^2+v^2=1.
$$

For finite rational $t=\tan(\phi/2)$ we take
$(u,v)=((1-t^2)/(1+t^2),2t/(1+t^2))$. The point $(-1,0)$ supplies the
half-wave case separately. A phase on the rational unit circle need
not be a rational multiple of $\pi$.

## Boundary matching

The product $M=L_1\cdots L_m$ relates exit fields to entrance fields.
Layer 1 touches the ambient medium. Write $M$ as
$\left(\begin{smallmatrix}a&i b\\i c&d\end{smallmatrix}\right)$.
Then $ad+bc=1$. Python uses the similar real matrix with rows $(a,b)$
and $(-c,d)$ in the $(E,iH)$ basis. C clears denominators and multiplies
the four real coefficients of the complex matrix directly.

With ambient and substrate indices $n_0,n_s$, the exit field is
$t(1,n_s)^\top$ and the entrance field is
$(1+r,n_0(1-r))^\top$. Set $X=n_0 a$, $Y=n_s d$, $U=n_0 n_s b$, $V=c$.
Solving gives

$$
r=\frac{X-Y+i(U-V)}{X+Y+i(U+V)},\qquad
t=\frac{2n_0}{X+Y+i(U+V)}.
$$

Let $D=(X+Y)^2+(U+V)^2$. The reflected power numerator
$F=(X-Y)^2+(U-V)^2$ and transmitted power numerator $G=4 n_0 n_s$
satisfy $D-F=4n_0 n_s(ad+bc)=G$. Thus $R=F/D$ and $T=G/D$ are
nonnegative and sum to one. A quarter-wave layer has $X=Y=0$ and
$U=V$ precisely when $n_c^2=n_0 n_s$.

## Bragg ordering and resonance

The cell is a low-index quarter-wave layer followed by a high-index
quarter-wave layer. Its matrix is
$-\operatorname{diag}(H/L,L/H)$ with $H>L>0$. Its trace is below
$-2$ because $H/L+L/H-2=(H-L)^2/(HL)>0$. Reversing the order swaps
the diagonal entries, which changes the reflectance for unmatched
ports. For $N$ cells in the stated order,

$$
R_N=\left(\frac{n_0 H^{2N}-n_s L^{2N}}
                  {n_0 H^{2N}+n_s L^{2N}}\right)^2,\qquad
0<T_N=\frac{4x}{(1+x)^2}\le 4x,\qquad
x=\frac{n_s}{n_0}(L/H)^{2N}.
$$

The bound proves exponential suppression even when the initial
transmission is nonmonotone. C cross-multiplies the two integer powers.
Python checks the reduced ratio and the geometric bound.

A reversed quarter-wave mirror is the inverse of the original mirror.
The central half-wave defect contributes $-I$, so the whole product is
$-I$. Equal ports give $T=1$. To resolve the peak, hold both mirrors
fixed at eight cells with $H=2$, $L=1$, ports of index 1 and a defect
of index $7/5$. On each side, change only the defect phase to
$\pi+2\arctan(\pm1/10000)$. The two exact transmissions are both

$$
\frac{8220836004416717622083584}{188364820934819840859599209}<\frac1{20}.
$$

These are local detunings of the cavity. A dispersive scan of a whole
physical device would require additional material and thickness data.

## Record fields

All prescriptions begin with the tag and the pair $n_0,n_s$. The
following fields precede the common power witness.

| Tag | Further prescription fields |
| --- | --- |
| `STACK` | Layer count from 1 to 64 followed by triples $(y,u,v)$ |
| `AR` | Matching quarter-wave index |
| `DBR` | $H,L,N$, signed cell trace |
| `DEFECT` | Same as `DBR`, then the central half-wave index |
| `FLANK` | Same as `DEFECT`, then the signed tangent of half the phase offset |
| `DRIFT` | Same as `DBR`, then $(u,v)$ for both layers in every cell, with $N=32$ |

The pair count is between 1 and 32 per mirror. The common suffix is
the claimed determinant 1 followed by the nonnegative integers
$S^2 F,S^2 G,S^2 D$. For a reduced rational $z$, write $p(z)$ for
its numerator and $q(z)$ for its denominator. The prescribed scale is

$$
S=q(n_0)q(n_s)\prod_j q(u_j)q(v_j)p(y_j)q(y_j).
$$

Each integer is a count followed by that many base-$10^9$ digits,
most significant first, without leading zero digits. Zero takes the
single field `0`. This unreduced encoding permits exact cross-products
without big-integer division in C. For example, the one-cell record

```text
DBR 1 1 2 1 1 -5/2 1 1 9 1 16 1 25
```

has $R=9/25$ and $T=16/25$.

## Sweep

Each `SWEEP` line stores an integer $i$ from 0 to 9999, the Bragg
cell trace, gap flag, $R,T$, then the [cavity fields](cavity.md).
Use $t=(5001+i)/10000$, $H=2$, $L=1$ and equal unit ports.
This samples the phase angle, a frequency coordinate for a fixed
nondispersive optical thickness. The spacing is uniform in $t$.
The trace is $2-9v^2/2$. The strict gap is equivalent to
$(2t^2-1)(t^2-2)<0$, which holds at indices 2071 through 9141
inclusive. At index 4999 the layer phase is exactly a quarter wave.
