# Laminate mechanics and failure envelopes

## Coordinates and material data

Plies are listed from bottom to top. The geometric mid-plane is $z=0$.
The strain at height $z$ is $e+z\kappa$, with engineering shear in the
third component of each vector. Stresses and moduli use MPa, lengths use
mm and temperature differences use K. The resulting membrane force per
unit width is in N/mm and the moment per unit width is in N. These
conventions fix the signs of both coupling and curvature. For the
underlying plate theory see [Basic Mechanics of Laminated Composite
Plates](https://ntrs.nasa.gov/api/citations/19950009349/downloads/19950009349.pdf).

In the schedule records the six constants are
$(E_1,E_2,\nu_{12},G_{12},\alpha_1,\alpha_2)$. Reciprocity gives
$\nu_{21}=\nu_{12}E_2/E_1$. With $d=1-\nu_{12}\nu_{21}$, the non-zero
entries of the reduced stiffness are

$$
a=Q_{11}=E_1/d,\quad b=Q_{22}=E_2/d,\quad
c=Q_{12}=Q_{21}=\nu_{12}E_2/d,\quad g=Q_{66}=G_{12}.
$$

Positive moduli and $d>0$ make the local compliance positive definite.
Its normal determinant is $d/(E_1 E_2)$. The
[two inadmissible plies](certificates/counterexamples/unstable_orthotropy.json)
give Poisson products $1$ and $36/25$. Their normal determinants are
respectively zero and negative. The constructor rejects both before
attempting inversion.

## Rotation and integration

A pair $(u,v)\ne(0,0)$ gives the direction cosines
$m=(u^2-v^2)/(u^2+v^2)$ and $n=2uv/(u^2+v^2)$. The strain transformation
only needs $(p,q,r)=(m^2,n^2,mn)$. For 0° and 90° the triples are
$(1,0,0)$ and $(0,1,0)$. At ±45° they are $(1/2,1/2,\pm1/2)$.
Thus the calculation never needs a rounded trigonometric value.

$$
T=\begin{bmatrix}p&q&r\\q&p&-r\\-2r&2r&p-q\end{bmatrix},
\qquad \bar Q=T^{\mathsf T}QT,\qquad
\sigma_{\rm local}(z)=Q\left[T(e+z\kappa)-\alpha\Delta T\right],
\qquad \alpha=(\alpha_1,\alpha_2,0)^{\mathsf T}.
$$

The transpose maps work-conjugate stresses back to the global axes.
For interfaces $l,h$ define $I_j=(h^{j+1}-l^{j+1})/(j+1)$. Summing
over the plies gives

$$
A=\sum I_0\bar Q,\quad B=\sum I_1\bar Q,\quad D=\sum I_2\bar Q,
\quad
K=\begin{bmatrix}A&B\\B&D\end{bmatrix}.
$$

With $\beta=T^{\mathsf T}Q\alpha$, the equilibrium equations are

$$
K\begin{bmatrix}e\\\kappa\end{bmatrix}
=\begin{bmatrix}N\\M\end{bmatrix}_{\rm external}
+\Delta T\sum\begin{bmatrix}I_0\beta\\I_1\beta\end{bmatrix}.
$$

The [off-axis example](certificates/theorems/ply_rotation_and_integration.json)
combines carbon and glass plies with unequal thicknesses. The verifier
expands the six rotated components separately and uses moments
$t,tw,tw^2+t^3/12$ at each ply centre $w$, with $t=h-l$. It checks the
local compliance at both faces. For global stresses $s_l,s_h$ the force
is $P=t(s_l+s_h)/2$ and the moment is $wP+t^2(s_h-s_l)/12$.
Summing these contributions independently recovers zero external force
and moment in each free cooling example.

For any non-zero pair $(e,\kappa)$ the affine strain can vanish at most
at one height. Each $T$ is invertible and each admissible $Q$ is positive
definite. Hence the integral of $(e+z\kappa)^{\mathsf T}\bar Q(e+z\kappa)$
is strictly positive for any non-empty stack of positive thickness.
This proves positive definiteness of the full matrix, including coupling.
The [Sylvester certificates](certificates/theorems/laminate_stability.json)
also give all six leading determinants for each of six stacks.
Elimination computes them and expansion by cofactors checks them.

## Reflection and free cooling

A ply occupying $[l,h]$ and its reflection $[-h,-l]$ have opposite
first moments. A central ply has zero first moment. If each pair has
the same material, orientation and thickness, cancellation gives
$B=0$ and $\sum I_1\beta=0$. With uniform cooling and no applied
moment, $D\kappa=0$. Positive definiteness then gives $\kappa=0$
under any membrane load in this linear theory. Internal stresses can
remain. The [thermal mismatch example](certificates/counterexamples/thermal_mismatch.json)
keeps $B=0$ but changes the transverse expansion of one ply. The
resulting thermal moment gives $\kappa_y=-27/1250$ mm⁻¹.

For a free `[0/90]` pair of the same material, each of thickness $t$,
$B_{11}=-B_{22}=(b-a)t^2/2$. Put $w_1=a\alpha_1+c\alpha_2$ and
$w_2=c\alpha_1+b\alpha_2$. Substitution of $e=(s,s,0)$ and
$\kappa=(k,-k,0)$ reduces all six equilibrium equations to

$$
\begin{bmatrix}
t(a+b+2c)&(b-a)t^2/2\\
(b-a)t^2/2&t^3(a+b-2c)/3
\end{bmatrix}
\begin{bmatrix}s\\k\end{bmatrix}
=\Delta T\begin{bmatrix}t(w_1+w_2)\\t^2(w_2-w_1)/2\end{bmatrix}.
$$

The full solution is unique. With $H=ab-c^2>0$ the determinant
of this reduced system is $t^4((a-b)^2+16H)/12$ and

$$
\kappa_x=-\kappa_y=k=
\frac{12H(\alpha_2-\alpha_1)\Delta T}{t((a-b)^2+16H)}.
$$

The checker verifies both polynomial identities on an interpolation
grid of three values per stiffness and two per expansion coefficient.
Their individual degrees are at most two and one respectively. The same
coefficient argument checks reflection of the first moment.

For the [cooling example](certificates/theorems/cross_ply_saddle.json)
$t=1/8$ mm, $\Delta T=-120$ K and $E_1/E_2=20$. The coupling entry is
$-14843750/12451$ N and $k=-13671198/1327628125$ mm⁻¹. Unequal
expansion is essential. With [equal coefficients](certificates/counterexamples/matched_expansion.json)
the same coupling gives zero curvature. An imposed membrane force would
also enter the reduced balance, so the saddle result assumes free edges.

## Quasi-isotropy and stacking order

For equal thicknesses of one material the sum of the four orientations
0°, +45°, −45° and 90° is linear in $(a,b,c,g)$. Checking each basis
vector proves $A_{11}=A_{22}$, $A_{16}=A_{26}=0$ and
$2A_{66}=A_{11}-A_{12}$. Doubling that sum produces the
[symmetric eight-ply example](certificates/theorems/quasi_isotropic_membrane.json).

For four equal plies the outer pair contributes seven times the second
moment of the inner pair, since $2^3-1^3=7$. With the 0° pair outside,
$D_{11}/D_{22}=(7a+b)/(7b+a)$. Exchanging the two pairs preserves $A$
and inverts the ratio. The [two matrices](certificates/counterexamples/stacking_order.json)
give $47/9$ and $9/47$.

## Tsai–Wu envelope

Use positive strength magnitudes $(X_t,X_c,Y_t,Y_c,S)$ and local
stresses $(x,y,\tau)$. In the [plane-stress convention](https://smdogroup.github.io/tacs/theory/failure_criteria.html)
the index is

$$
I=F_1x+F_2y+F_{11}x^2+2F_{12}xy+F_{22}y^2+F_{66}\tau^2.
$$

The fibre intercepts give $F_1=1/X_t-1/X_c$ and $F_{11}=1/(X_tX_c)$.
Replacing $X$ by $Y$ gives the transverse coefficients. $F_{66}=1/S^2$.
The interaction coefficient is a separate input. Here the strengths
are $(1600,900,50,200,80)$ MPa. Multiplying by the common denominator
$L=1440000$ gives the integer coefficients
$(u,v,h,k,g,m)=L(F_1,F_2,F_{11},F_{22},F_{66},F_{12})$.
Completing the square yields

$$
h(LI-ux-vy)=(hx+my)^2+(hk-m^2)y^2+hg\tau^2.
$$

The determinant $hk-m^2$ has the sign of $F_{11}F_{22}-F_{12}^2$.
For positive determinant, translation to the stationary point leaves a
positive definite quadratic with positive level since $I(0)=0<1$.
For a non-positive determinant choose $y=\pm1$, $x=-my/h$, $\tau=0$
with sign chosen so $ux+vy\le0$. Both powers of the load multiplier
then have non-positive coefficients. The whole ray satisfies $I\le1$.

| Cleared interaction $m$ | Determinant | Certified geometry |
| --- | ---: | --- |
| −6 | 108 | [Ellipsoid](certificates/theorems/tsai_wu_ellipsoid.json) with translated level $679/432$ |
| −12 | 0 | [Singular quadratic](certificates/counterexamples/tsai_wu_singular.json) with unbounded ray $(-12,-1,0)$ |
| −24 | −432 | [Open hyperboloid](certificates/counterexamples/tsai_wu_indefinite.json) with translated level $1859/1728$ and ray $(-24,-1,0)$ |

A non-positive determinant therefore predicts unbounded strength along
at least one biaxial direction. Equality is the singular boundary.
For the stable coefficients, the [compression and shear example](certificates/counterexamples/maximum_stress_box.json)
has normal contribution $33/100$ and shear contribution $81/100$.
Their sum exceeds one even though each component lies within its
individual strength limit. The interaction between the two normal
stresses enters through $2F_{12}xy$. Shear contributes additively.

## First-ply failure

The [reference load](certificates/theorems/first_ply_failure.json)
contains three membrane forces followed by three moments. The
`[0/90]s` laminate starts without thermal stress. A positive load
multiplier $\lambda$ scales each face stress by the same factor.
For each non-zero stress the failure equation is
$a\lambda^2+b\lambda-1=0$ with $a>0$, so it has one positive root.
Each polynomial and either a rational root or a rational isolating
interval of width $2^{-24}$ specify that root exactly. The checker
substitutes both endpoints and verifies the governing load on all faces.

Within each ply the stress is affine in $z$. The index is convex in
stress, so its maximum occurs at a face. The upper face of ply four
has $a=5/32$, $b=3/16$ and reaches $I=1$ at $\lambda=2$ with stress
$(0,25,60)$ MPa. Every other face is strictly inside the envelope.
This is the first onset criterion. It gives no post-failure capacity.

## Binary32 inversion

The [drift record](certificates/counterexamples/binary32_drift.json)
uses three 15 µm carbon–epoxy plies at 0°, +45° and 90°, a modulus
ratio of 30 and a temperature change of −150 K. With the stated mm
convention, $157509 < \lVert K\rVert_\infty\lVert K^{-1}\rVert_\infty < 157510$.
The number depends on units and on the different scales of the
membrane and bending variables.

The experiment rounds the assembled matrix to binary32 and applies
Gauss–Jordan elimination with partial pivoting. Every division,
multiplication and subtraction rounds separately to nearest with ties
to even. Integer significands and rational powers of two implement the
rounding. A second method bisects ordered magnitude bit patterns and
compares distances exactly. The record includes the exact inverse,
all 36 rounded words, the inverse error and the residual norm.

The rounded inverse loses symmetry. Using it with an exact thermal load
and exact subsequent arithmetic shifts the longitudinal stress on the
bottom face by between −22 and −21 Pa. Rounding the thermal load and
each dot product as well gives a shift between −37 and −36 Pa. Stress
recovery itself remains exact in both comparisons. These bounds apply
to this particular algorithm and specimen.
