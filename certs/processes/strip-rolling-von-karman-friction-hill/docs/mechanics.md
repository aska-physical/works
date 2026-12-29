# Circular contact and the von Kármán friction hill

Lengths, velocities and stresses use consistent units within each pass.
The numbers are constructed examples. We assume plane strain, constant
width $w$, steady flow, two equal rolls, no applied tension and a constant
plane-strain flow pressure $Y$. The equations below specify precisely
which approximations the certificates test.

## Entry without a pusher

Write $d=h_0-h_1$ for the reduction in thickness. For $R>0$, $0<d<2R$
and $\mu\ge 0$, the angle is acute. At limiting friction the inward
component of traction must at least balance the outward component of
the normal reaction. Thus $\mu\cos\alpha\ge\sin\alpha$.

$$
\cos\alpha=1-\frac{d}{2R},\qquad
\tan^2\alpha=\frac{d(4R-d)}{(2R-d)^2}.
$$

For $\mu=m/k$ with $k>0$, the test is
$m^2(2R-d)^2\ge k^2d(4R-d)$. Equality is the limiting case.
The largest admissible draught in the circular geometry is

$$
d_* = 2R\left(1-\frac{1}{\sqrt{1+\mu^2}}\right).
$$

The [records](../certificates/bite.json) give the exact rational endpoint
when possible. Otherwise integer square roots enclose the critical cosine
between consecutive multiples of $2^{-64}$. The decision itself needs
no square root. Replacing $\tan^2\alpha$ by $d/R$ gives the small-angle
maximum $\mu^2R$. The direction of the error follows from

$$
\tan^2\alpha-\frac dR=\frac{d^2(3R-d)}{R(2R-d)^2}>0.
$$

Consequently every positive draught at or above $\mu^2R$ fails the
circular test. At $R=5$, $\mu=3/4$ and $d=5/2$, even a smaller draught
fails because $7/9>9/16$. The [rolling lecture notes, p. 67](https://www.vssut.ac.in/lecture_notes/lecture1429093331.pdf#page=67)
show the small-angle step.

### When rounding changes the sign

With $R=3471$, $d=316$ and $\mu=5/16$, the cleared left side minus the
right side is $-28$. Let $f$ round to nearest binary32 with ties to even.
Form $c=f(1-f(d/(2R)))$, $z=f(c^2)$ and compare $f(f(\mu^2)z)$ with
$f(1-z)$. Their rounded difference is $+2^{-24}$. The two margins have
different positive scale factors. Only their signs are being compared.

The [trace](../certificates/binary32.json) stores the word at each step.
The constructor rounds integer quotients. The independent check decodes
each word and its two neighbours, then tests the midpoints of the
rounding interval. All non-zero quantities in this trace are normal.

## Neutral section

The projected distance $x$ from the exit decreases along the pass. Using
$t=\tan(\alpha/2)$ gives rational coordinates on the circle,

$$
x=\frac{2Rt}{1+t^2},\qquad h=h_1+2tx,\qquad
L=x_{\rm entry},\qquad L^2=Rd-d^2/4.
$$

The slab kinematics take the roll speed along the strip to be
$v_r=R\omega$ throughout contact. This neglects the local cosine correction.
[Overhagen, equations 1–8](https://link.springer.com/article/10.1007/s00170-023-11584-x)
gives the circular geometry, the more general projected velocity and the
von Kármán equilibrium equation.

For an interior neutral section $h_0>h_n>h_1>0$. With volume flux per
unit width $q=h_nv_r>0$, division by each thickness gives

$$
h_0v_0=h_nv_r=h_1v_1=q,\qquad v_0<v_r<v_1,
$$

$$
S_f=\frac{v_1-v_r}{v_r}=\frac{h_n-h_1}{h_1}>0,\qquad
S_b=\frac{v_r-v_0}{v_r}=\frac{h_0-h_n}{h_0}>0.
$$

We choose zero tangential traction at zero slip, with direction elsewhere
given by the sign of $v_r-v$. This is an explicit sliding convention.
Static friction could sustain a non-zero traction at equal velocities.
The shear at the neutral node vanishes while the net torque on a roll
can remain positive.

## Discrete balance

For consecutive nodes $i,j$ in the direction of travel, write
$\ell=x_i-x_j>0$, $H=(h_i+h_j)/2$, $A=(p_i+p_j)/2$ and
$\Delta h=h_j-h_i<0$. Take the compressive longitudinal stress to be
$p-Y$ and let $\tau=\mu A\,\mathrm{sgn}(v_r-q/H)$ act on the strip.
We use uncapped Coulomb sliding. Some examples deliberately exceed the
range where a shear cap or sticking would matter in a mill.

The horizontal force balance per unit width and its midpoint form are

$$
\Delta[h(p-Y)] = A\Delta h + 2\tau\ell,\qquad
H\Delta p=Y\Delta h+2\tau\ell .
$$

The equivalence follows by expanding the difference of the two products.
Start at each free end with $p=Y$. For a step from an outer node to an
inner node towards the neutral section on either branch,

$$
p_{\rm inner}=
\frac{(H+\mu\ell)p_{\rm outer}+Y(h_{\rm inner}-h_{\rm outer})}
     {H-\mu\ell}.
$$

The constructor requires positive denominators, strict pressure growth
on both branches and exact agreement where they meet. The checker uses
the original longitudinal resultants at every cell. In the
[six-cell pass](../certificates/profile.json) the friction coefficients
were chosen cell by cell to admit a prescribed hill. They can be recovered
from the absolute value of $(H\Delta p-Y\Delta h)/(2A\ell)$.
The [other three passes](../certificates/constant.json) each use a single
coefficient. The location and strictness of a peak are checked for each
pass. Arbitrary input profiles need not have this property.

## Force, torque and work

Integrating the linear pressure on each cell gives $F=w\sum A\ell$.
Every cell has $Y<A<p_n$ in the multi-cell example, and the same strict
bounds hold in the two-cell examples. Thus $F_{\min}=YwL<F<p_nwL$.
A separate mean-pressure estimate takes $\bar h=(h_0+h_1)/2$ and uses

$$
Q_p=1+\frac{\mu L}{2\bar h},\qquad F_Q=F_{\min}Q_p .
$$

For positive $L,\bar h,w,Y$ it gives $F_Q>F_{\min}$ for every $\mu>0$,
with equality at zero friction. This estimate and the integrated force
agree for the first constant-friction example. They differ in the second.

The signed torque per roll is $T=Rw\sum\tau\ell$. Opposing tractions
give $0<T<R(\max\mu)F$ in these passes. For cell speed $u=q/H$ calculate
the plastic work rate and the two-surface dissipation separately,

$$
W=wqY\sum\frac{-\Delta h}{H},\qquad
D=2w\sum\tau(v_r-u)\ell.
$$

Both are positive. The plastic term uses midpoint quadrature for thickness
strain. Subtracting $D$ from the input power $2T\omega$ leaves
$2w\sum\tau u\ell=wq\sum(\Delta p-Y\Delta h/H)=W$.
The pressure differences telescope because both ends have pressure $Y$.
No work term is obtained by subtracting two measured powers.

### A metre-wide strip

The third [constant-friction pass](../certificates/constant.json) uses
millimetres, seconds and megapascals. A roll of radius 196.625 mm
turns at 8 radians per second. The strip is 1,000 mm wide. It enters
at 8.485 mm, reaches the neutral section at 6.307 mm and leaves at
6.065 mm. The two projected cell lengths are 14.883 and 6.897 mm.

Both ends have pressure 970 MPa. Each branch reaches 1,410 MPa at
the neutral plane. The mean of the two end pressures of either cell
is 1,190 MPa, so $F=1190\times1000\times21.78=25{,}918{,}200$ N.
Here $Q_p=119/97$ gives the same result. With $\mu=5/33$ the magnitude
of the shear is $5950/33$ MPa. Its two contributions to the torque
have opposite signs. The lever arm is the radius and the difference
of the cell lengths is 7.986 mm.

Each roll supplies 283,120.3375 N m, giving a combined mechanical power
of 4,529,925.4 W. The certificate expresses power in N mm/s. Dividing
the two rational terms by 1,000 gives approximately 3,210,367 W of
plastic work and 1,319,559 W of frictional dissipation. The balance
is checked before rounding.

## When elastic flattening prevents a further reduction

With a positive compliance $C$ the [Hitchcock relation, equation 1](https://www.jstage.jst.go.jp/article/isijinternational/58/4/58_ISIJINT-2017-623/_html/-char/en)
gives $R'=R(1+CF/(wd))>R$. The input is the combined compliance
$C=16(1-\nu^2)/(\pi E)$ supplied as a rational number. The slab records
give a single update from the integrated load.

The [gauge calculation](../certificates/gauge.json) instead requires
the updated radius and the mean pressure law to agree on the same
length $L>0$. Write $B=d(R-d/4)>0$ and $p_Q=YQ_p$. The circular
projection $L^2=R'd-d^2/4$ requires
$p_{\rm el}=(L^2-B)/(RCL)$. Equivalently,

$$
RCL(p_{\rm el}-p_Q)=
\left(1-\frac{RCY\mu}{2h_1+d}\right)L^2-RCYL-B.
$$

If $h_1\le (RCY\mu-d)/2$ the right-hand side is strictly negative
for **every** positive length. The required pressure always exceeds the
compatible elastic pressure. Above this threshold the quadratic has one
positive root, since the constant term is negative and the leading
coefficient positive. The threshold is an excluded lower endpoint when
positive. It is conditional on the chosen mean law, fixed draught and
circular flattening assumption.

For $R=197$, $d=4$, $Y=4$, $\mu=1/4$ and $C=21/788$ the endpoint is
$5/8$. At that gauge the required pressure at $L=56$ is $44/3$ against
an elastic value of 8. With exit gauge 5 the same length works exactly,
with pressure 8 and updated radius 785.
