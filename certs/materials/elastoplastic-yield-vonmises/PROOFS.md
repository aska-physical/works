# Derivations and arithmetic bounds

## Stress split and the discriminant

Use the Frobenius product $X:Z=\mathrm{tr}(X^\top Z)$, so each off-diagonal
stress enters twice. Write $I_1=\mathrm{tr}(\sigma)$, $p=I_1/3$ and
$s=\sigma-pI$. Then $I:s=0$ and

$$
\|\sigma\|_F^2=3p^2+\|s\|_F^2,\quad
J_2=\tfrac12\mathrm{tr}(s^2),\quad J_3=\det s.
$$

Adding $\alpha I$ adds $\alpha$ to $p$ and leaves $s$ unchanged.
Under $\sigma\mapsto Q\sigma Q^\top$ with $Q^\top Q=I$ and $\det Q=1$,
cyclicity fixes the trace. Hence the new deviator is $QsQ^\top$,
whose square is $Qs^2Q^\top$ and whose determinant is $\det s$.
The rational frames come from integer quaternions divided by their squared
norm in the rotation formula. The verifier checks both frame conditions
and all nine entries of the conjugation.

For traceless symmetric $s$, its characteristic polynomial is
$\lambda^3-J_2\lambda-J_3$. Taking traces in $s^3=J_2s+J_3I$ and after
multiplication by $s$ gives $\mathrm{tr}(s^3)=3J_3$ and
$\mathrm{tr}(s^4)=2J_2^2$. Thus

$$
\det\mathrm{Gram}(I,s,s^2)=
\det\begin{pmatrix}3&0&2J_2\\0&2J_2&3J_3\\2J_2&3J_3&2J_2^2\end{pmatrix}
=4J_2^3-27J_3^2\ge0.
$$

For $\sigma=A/d$ with integer $A$ and $d>0$, set $T=3A-\mathrm{tr}(A)I=3ds$.
The verifier evaluates the discriminant of $T$ directly and as the sum
of squares of all 84 maximal minors of the nine-row matrix with columns
$I,T,T^2$ flattened. Cauchy–Binet gives equality. The positive scale
factor is $(3d)^6$. This includes hydrostatic stress without an angle
or a division by $J_2$.

## Sharp envelope

For ordered principal stresses let $a=\sigma_1-\sigma_2$ and
$b=\sigma_2-\sigma_3$. Both gaps are nonnegative. Let $M$ and $R$
denote **squared** von Mises and Tresca stresses.

$$
M=3J_2=\tfrac12(a^2+b^2+(a+b)^2)=a^2+ab+b^2,\qquad R=(a+b)^2.
$$

$$
4M-3R=(a-b)^2,\qquad 4R-4M=4ab.
$$

Thus $3R\le4M\le4R$. Uniaxial tension and equal biaxial tension have a
zero gap and $M=R$. Equal positive gaps give $4M=3R$, including pure
shear $(\tau,0,-\tau)$ with $\tau>0$. The largest stress ratio is
$2/\sqrt{3}$ for $M>0$. At strength $Y$, every
$Y/2<\tau<Y/\sqrt{3}$ passes von Mises strictly and fails Tresca.

## Convexity and associated flow

For flattened deviators $a,b$ the Cauchy–Schwarz difference is a sum of
integer squares after multiplying by a common denominator to the fourth power.

$$
(a:a)(b:b)-(a:b)^2=\sum_{i<j}(a_i b_j-a_j b_i)^2.
$$

If $3(a:a),3(b:b)\le2Y^2$, then $9(a:b)^2\le4Y^4$. Expanding the norm
of $c=\theta a+(1-\theta)b$ with $0\le\theta\le1$ gives $3(c:c)\le2Y^2$
since both weights are nonnegative. Independently the Jensen difference
$\theta M(a)+(1-\theta)M(b)-M(c)$ equals
$\frac32\theta(1-\theta)\|a-b\|_F^2$.

To construct rational trials choose $h>0$ and a four-vector $r$ of integers.
Set $D=h^2+3r\cdot r$, $w=(h^2-3r\cdot r)/D$ and $(x,u,v,z)=2hr/D$.
The six components $(2w/3,-w/3+x,-w/3-x,u,v,z)$ give a unit direction
because $w^2+3(x^2+u^2+v^2+z^2)=1$. Scaling by any rational $V>Y>0$
gives $M(s^{\mathrm{tr}})=V^2$.

For shear modulus $G>0$ take the plastic branch

$$
a=s^+=\frac{Y}{V}s^{\mathrm{tr}},\qquad
\Delta\lambda=\frac{V-Y}{3G},\qquad
e=\Delta\varepsilon^p=\frac{3\Delta\lambda}{2Y}a .
$$

This is flow along the gradient of $\sqrt{M}$ at $a$.
It gives $s^{\mathrm{tr}}-a=2Ge$, $M(a)=Y^2$, $\mathrm{tr}(e)=0$ and
$\sigma^+=pI+a$. Every admissible $b$ satisfies
$a:b\le\|a\|_F\|b\|_F\le a:a$. Consequently

$$
(a-b):e=\frac{3\Delta\lambda}{2Y}(a:a-a:b)\ge0,\qquad
\sigma^+:e=Y\Delta\lambda>0.
$$

Adding the supporting inequalities for two returns proves Drucker
monotonicity. For stresses $a,b$ rescaled to unit strength and increments
$e,f$ with multipliers $m,n$, the exact residual check uses

$$
(a-b):(e-f)=\tfrac34(m+n)\|a-b\|_F^2\ge0.
$$

## Two failure mechanisms

Take $Y=2G=1$, diagonal stress $s=(2,-1,-1)/3$, outward normal $n=3s/2$
and tangent $t=(0,1,-1)$. For loading rate $n+t$ with flow $n$, or
loading rate $n$ with tilted flow $n+t$, the consistency multiplier rate
is one. The two stress rates are $t$ and $-t$. Euler stepping by $1/4$
gives $M(s\pm t/4)=19/16$. For admissible $b=(1,1,-2)/3$ the tilted
flow has $s:(n+t)=1$ but $(s-b):(n+t)=-1/2$.

Take $s=(2,-1,-1)/100$ and $Y=31/1000$. Then $M(s)=9/10000<Y^2$.
Add $10^5$ to each diagonal. The binary32 spacing there is $1/128$.
Rounding each addition, the mean calculation and each subtraction
leaves $(3,-1,-1)/128$ with trace $1/128$. Evaluating the deviatoric
norm formula on this residual gives $33/32768>Y^2$. Both signs and
all three choices of exceptional axis fail. The unshifted controls pass.

## Exact Tresca classification without diagonalization

Set $K=6J_2$, $H=27J_3$ and $w=Y^2$. A coefficient comparison gives

$$
108(w-a^2)(w-b^2)(w-R)=27w(2w-K)^2-2K^3+4H^2.
$$

The C kernels require $2w\ge K$ and a nonnegative right side.
Indeed, $R\ge M=K/2\ge\max(a^2,b^2)$. If $w<M$, Tresca fails.
For $w\ge M$ the first two factors are positive unless $w=M$ and
one gap is zero, in which case $R=M=w$. This proves the test including
repeated eigenvalues.

The independent integer oracle restricts $E\mapsto AE-EA$ to skew
matrices. In a principal frame its three squared gains are
$a^2,b^2,R$. For the usual skew basis $E_{ij}-E_{ji}$, with Gram matrix
$2I$, the oracle tests positive semidefiniteness of
$2wI-\mathrm{Gram}([A,E_{ij}-E_{ji}])$ via all seven nonempty principal
minors. This test applies to general integer stresses with irrational
principal values.

## Integer range

Write $L=32$. With components in $[-L,L]$, the sum of three squared
diagonal differences is at most $8L^2$ by maximizing at cube vertices.
The shear contribution is at most $18L^2$. Thus $K\le26L^2=26624$.
The diagonal and off-diagonal magnitudes in $3A-\mathrm{tr}(A)I$ are at
most $4L$ and $3L$. Expanding its determinant bounds $|H|$ by
$(64+54+108)L^3=7405568$.

With $1\le Y\le128$, $|2w-K|\le32768$. The factors $K^2$,
$(2w-K)^2$, $2H$, $2K$ and $27w$ all fit signed 32 bits. The vectors
multiply signed low halves into full 64-bit lanes. The sum of absolute
term bounds in the factored cubic is below $2^{50}$. The expanded
scalar expression fits the same bound since
$w|w-K|\le\max(w^2,K^2/4)\le16384^2$.
The scaled dot products have magnitude at most $26L^2$ by
Cauchy–Schwarz, and their difference at most $52L^2$.
