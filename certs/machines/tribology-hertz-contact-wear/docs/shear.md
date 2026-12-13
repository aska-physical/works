# Why shear peaks beneath a circular Hertz contact

Consider the centreline of a frictionless circular contact under a positive
normal load. Use the Poisson ratio $-1<\nu<1/2$ of the body being examined.
Let $t=z/a$ measure depth in contact radii, $u=1+\nu$, $D=1+t^2$ and
$A=\arctan(1/t)$, with $A(0)=\pi/2$. Taking tension as positive, the
[Hertz solution for an elastic half-space](https://doi.org/10.1017/CBO9781139171731.004)
gives the principal stresses on the axis as

$$
\frac{\sigma_z}{p_0}=-\frac{1}{D}, \qquad
\frac{\sigma_r}{p_0}=\frac{\sigma_\theta}{p_0}=
\frac{1}{2D}-u(1-tA).
$$

The radial compression relaxes faster than the axial compression just
beneath the surface. In fact the initial slopes of the normalised stresses
are $u\pi/2$ and zero respectively. A single decay rule would miss the change
of sign further down. At $\nu=3/10$ and $t=2$ the certificate gives
$\sigma_r/p_0>27418917/5000000000>0$, while $\sigma_z/p_0=-1/5$.

## One maximum on the whole half-line

Write $G=(\sigma_r-\sigma_z)/p_0=3/(2D)-u(1-tA)$. The maximum principal
shear at a given depth is $p_0|G|/2$. Differentiating with $A'=-1/D$ gives

$$
G'=uA-\frac{ut}{D}-\frac{3t}{D^2}, \qquad
D^3 G''=-(3+2u)+(9-2u)t^2 .
$$

The coefficient checks in `shear.py` use
$H=-(u+3)t-ut^3$ and expand $-uD^2+DH'-4tH$, the numerator obtained from
$G'=uA+H/D^2$. All coefficients depend affinely on $u$. Their values at
$0$ and $3/2$ establish their signs throughout the open interval. The
constant is strictly negative, the quadratic coefficient strictly positive
and the quartic term cancels. Thus $G'$ decreases strictly up to
$t_c=\sqrt{(3+2u)/(9-2u)}$ and increases strictly afterwards.

At infinity both $G$ and $G'$ tend to zero. For $G$ this follows directly from
$0<1-tA=\int_0^1 x^2/(t^2+x^2)\,dx<1/(3t^2)$ for $t>0$.
Consequently $G'$ is negative on $[t_c,\infty)$, since it increases there
towards zero. At the surface $G'(0)=u\pi/2>0$. Continuity and strict
decrease before $t_c$ give precisely one zero $t_*$ in $(0,t_c)$.
The gap rises from $G(0)=3/2-u>0$ to this peak and then falls strictly to
zero. Hence $G$ stays positive and the absolute value preserves this
**unique strict subsurface maximum**. The proof concerns the entire axis.
It makes no comparison with off-axis stresses or with line contact.

## A certified depth and a yield example

At $\nu=3/10$ the rational bounds are

$$
\frac{48086}{100000}<t_*<\frac{48087}{100000}, \qquad
\frac{31002050}{10^8}<\frac{\tau_{\rm peak}}{p_0}<\frac{31002051}{10^8}.
$$

To check the angle at either end of the depth interval, add the arctangents
of $1/2$, $1/3$ and $(1-t)/(1+t)$. The first two sum to $\pi/4$ and the
third supplies the remaining angle by the tangent addition formula.
All three arguments lie in $(0,1/2]$. For each argument $x$ the 24-term
alternating sum of $(-1)^k x^{2k+1}/(2k+1)$ is a lower bound. The next
term $x^{49}/49$ completes an upper bound. The checker uses these bounds
independently of the generator's angle reduction. At $t=2$ it uses
$\arctan(1/2)$ directly.

The computed intervals for $G'$ have opposite signs at the two depths.
For the peak height, the left endpoint gives a lower bound. Its tangent
evaluated at the right endpoint gives an upper bound since $G''<0$
throughout and the left slope is positive.

At the surface centre the principal stresses are $-p_0,-4p_0/5,-4p_0/5$.
Their common hydrostatic component contributes no shear. The remaining
difference gives $\tau(0)=p_0/10$. For an illustrative uniaxial yield
stress of $3p_0/5$, the Tresca limit is $3p_0/10$. The elastic trial field
therefore crosses the limit beneath the surface. Beyond first yield the
elastic solution alone cannot determine the redistributed stress.

Repeated rolling can load a subsurface defect cyclically. A crack that grows
from it to the surface can release a fragment and leave a spall.
[Rolling contact fatigue tests](https://ntrs.nasa.gov/citations/19980232192)
have shown this mechanism. The calculation locates a region of high shear.
Predicting crack initiation, growth or service life also requires loading
history, material and defect data. Traction, roughness and residual stress
can change where damage starts.
