# Unfolded resonators

The ray column consists of height and paraxial slope in a medium of unit
index. A reflection changes the slope in a coordinate frame that follows
the outgoing beam. Write $k=1/R$ for signed mirror curvature, including
$k=0$ for a plane. Propagation, reflection and a complete leg are

$$
F(L)=\begin{pmatrix}1&L\\0&1\end{pmatrix},\qquad
S(k)=\begin{pmatrix}1&0\\-2k&1\end{pmatrix},\qquad
U(L,k)=S(k)F(L).
$$

A thin lens replaces $2k$ by $1/f$. A GRIN segment has entries
$(c,s/u,-us,c)$ in row order, where $u>0$ is the gradient scale and
$c^2+s^2=1$. Each element preserves the oriented phase-space area.
For a bow-tie ring we use the product $U_4 U_3 U_2 U_1$. This is a
single-plane calculation with effective curvatures. Astigmatic
resonators require separate tangential and sagittal products.

## Two mirrors

Start immediately after mirror 1. For separation $L>0$ the round trip is
$M=U(L,k_1)U(L,k_2)$, with $g_j=1-Lk_j$. Multiplication gives
$\tau=A+D=4g_1g_2-2$, so $|\tau|<2$ exactly when $0<g_1g_2<1$.
The sweep fixes $L=1$, $k_1=0$ and $k_2=(5000-i)/10^7$ for
$i=0,\ldots,9999$. Indices 4999 through 5001 straddle the upper
boundary by one part in ten million.

At equal confocal mirrors, $g_1=g_2=0$. The **single leg** satisfies
$U^2=-I$ and has order four. The **round trip** is $M=-I$ of order
two. This bounded degeneracy lies on the trace boundary. At equal
concentric mirrors $g_1=g_2=-1$ the trace is two and $B=-2L$. Plane
mirrors give $M=F(2L)$. At either trace boundary put
$N=M-(\tau/2)I$. We check $N^2=0$. If $N$ is nonzero the power
$M^j=(\tau/2)^j(I+j(\tau/2)N)$ exhibits linear drift for rays
outside its kernel.

## Quadratic invariant and Gaussian mode

In the elliptic interval $C\ne 0$. The symmetric matrix

$$
Q=\operatorname{sgn}(C)
\begin{pmatrix} C & (D-A)/2 \\ (D-A)/2 & -B \end{pmatrix}
$$

has leading entry $|C|$ and determinant $(4-\tau^2)/4>0$.
The verifiers check positivity and $M^\top Q M=Q$, which proves
conservation on every orbit for every iteration count. In both languages, five
periodic examples also trace $(2,-1)^\top$ for 1,000 round trips each, testing
the quadratic form at every step and checking the endpoint against the
certificate. Python also checks both aperiodic examples for 1,000 steps.
Writing $M=P/k$ with integral $P$, it iterates $P^j x$ and scales the
initial invariant by $k^{2j}$ to avoid repeated fraction reduction. In C,
the pullback identity covers these orbits without growing ray coordinates.

For rational trace, a finite period requires integer trace
because a root of unity and its inverse sum to an algebraic integer.
Inside this interval the possibilities $-1,0,1$ give orders $3,4,6$.

Write $q=x+i\sqrt{z_R^2}$ with the positive square root. The equation
$q=(Aq+B)/(Cq+D)$ gives

$$
x=\frac{A-D}{2C},\qquad
z_R^2=\frac{4-\tau^2}{4C^2},\qquad
\frac1{R_{\rm beam}}=\operatorname{Re}(1/q)=\frac{x}{x^2+z_R^2}.
$$

Both parts of the fixed-point equation are checked after canceling the
nonzero $z_R$ from the imaginary part. The two stored coordinates are
rational even when $z_R$ is irrational. The plane/curved example with
$L=1$ and $k_2=1/2$ has $q=i$.

## Hyperbolic growth

For $\Delta=\tau^2-4>0$ set $a=\tau/2$ and
$b=\operatorname{sgn}(\tau)/2$. The expanding multiplier
$a+b\sqrt\Delta$ has magnitude strictly greater than $|a|>1$.
Its partner is reciprocal since $a^2-b^2\Delta=1$.
The identity $(M-aI)^2=b^2\Delta I$ and zero trace of $M-aI$
give two distinct real eigendirections. A ray with nonzero component in
the growing direction diverges exponentially. The contracting
eigenline is the exception. Both signs of the trace occur in the corpus.

## Record fields

All matrices use the order $A,B,C,D$. Numeric sequences in the table
follow the record tag.

| Tag | Fields |
| --- | --- |
| `RAY` | Kind, parameter, cosine, sine, matrix. Kinds 0 through 3 mean propagation length, focal length, mirror curvature and GRIN scale. Only GRIN uses a phase. The other rows require $(1,0)$. |
| `CAVITY` | $L,k_1,k_2,g_1,g_2$, then the common suffix below |
| `BOW` | Four $(L,k)$ pairs in traversal order, then the common suffix |
| Cavity sweep component | $g_1g_2$, trace, class |

The common suffix starts with the round-trip matrix, the sign of
$\Delta$ and $\Delta$. The remaining fields depend on that sign.

| Class | Witness fields |
| --- | --- |
| $-1$ | $Q_{11},Q_{12},Q_{22},x,z_R^2,1/R_{\rm beam}$, period and endpoint pair. The last three entries are zero for aperiodic orbits. |
| $0$ | Order one or two for scalar matrices, zero for a nontrivial shear |
| $+1$ | Coefficients $a,b$ of the growing multiplier |
