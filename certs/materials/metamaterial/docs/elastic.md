# Hinge kinematics and isotropic elasticity

## One hinge coordinate

A `hinge` record starts with five inputs `kind c s h stiffness`. The positive
rational pair `(c,s)` lies on the unit circle. The generalized stiffness
$κ>0$ includes all flexural hinges of one cell, per unit thickness.
Its small-angle elastic energy is $κ(δθ)^2/2$. Ribs and squares are rigid.
Axis 1 is horizontal, so applying stress along the horizontal pitch $x$
measures the transverse change of the vertical pitch $y$.

For a honeycomb with unit inclined rib and vertical rib of length $h$,
let $t$ be the signed sine of the rib angle. Kind $-1$ uses $t=-s$
(re-entrant) and kind $1$ uses $t=s$ (convex). Then

$$
x=2c,\qquad y=2(h+t),\qquad
a=\frac{x'}x=-\frac{t}{c},\qquad b=\frac{y'}y=\frac{c}{h+t}.
$$

The prime differentiates with respect to the signed angle. For the
re-entrant cases we require $h>2s$ for clearance. Swapping the measurement
axes interchanges the two directional Poisson ratios. This matters when
comparing with other [honeycomb conventions](https://jngrima.com/wp-content/uploads/2017/11/smith2000.pdf#page=3).

Kind $0$ uses [counter-rotating squares](https://jngrima.com/wp-content/uploads/2017/11/grima-evans-2000-auxetic-behavior-from-rotating-squares.pdf)
of side $h$, with a four-square repeat. Here $x=y=2h(c+s)$ and
$a=b=(c-s)/(c+s)$. The equal pitch changes determine the response.
The calculation depends only on the relative rotation of neighboring units.

For normal stress $σ$, minimizing the energy minus the work
$xy(σ_1 a+σ_2 b)δθ$ gives the symmetric normal compliance
$S=(xy/κ)(a,b)^T(a,b)$. Both verifiers check that the diagonal entries
are positive and the determinant vanishes. Under unit uniaxial stress
$ν_{12}=-S_{12}/S_{11}=-b/a$. Output fields are
`x y a b S11 S12 S22 nu12`. For $h=2$ and $κ=7/3$ the results are

| $(c,s)$ | Re-entrant | Convex | Rotating squares |
| --- | ---: | ---: | ---: |
| $(3/5,4/5)$ | $-3/8$ | $9/56$ | $-1$ |
| $(5/13,12/13)$ | $-25/168$ | $25/456$ | $-1$ |

The re-entrant witnesses target $-2<ν_{12}<0$. Other geometries can
give different ratios. The square result $-1$ describes a mechanism with
rank-one normal compliance. The strict stability tests below apply to
finite, positive-definite isotropic solids.

## Two isotropic phases

A `mixture` record starts with `d K1 G1 K2 G2 f1 f2 Ktrial Gtrial`.
The dimension $d$ is 2 or 3. Use intrinsic planar moduli in 2D.
All moduli and fractions must be positive and $f_1+f_2=1$.

For $M=K$ or $G$, define

$$
B_M(z)=\left(\frac{f_1}{M_1+z}+\frac{f_2}{M_2+z}\right)^{-1}-z.
$$

Python evaluates this form. C computes the equivalent two-phase expression
$V-f_1f_2(M_1-M_2)^2/(f_1M_2+f_2M_1+z)$ with $V=f_1M_1+f_2M_2$.
Reuss is $B_M(0)$, Voigt is $V$ and Hill is their arithmetic mean.
The substantiated inequalities are $0<R≤B_M(z_-)≤B_M(z_+)≤V$.
Hill is an estimate and can lie outside the inner bracket.

Use the componentwise minima of $K,G$ in the shifts below for the lower
bound, and the maxima for the upper bound. These are the Hashin–Shtrikman
bounds for ordered phases and the Walpole extension when the orderings
cross. See [Gibiansky and Sigmund, equations 1–5](https://doi.org/10.1016/S0022-5096%2899%2900043-5)
and [Paulino et al., Appendix A](https://paulino.princeton.edu/journal_papers/2009/SMO_09_OptimalDesign.pdf).

| $d$ | Bulk shift | Shear shift |
| --- | --- | --- |
| 2 | $G$ | $KG/(K+2G)$ |
| 3 | $4G/3$ | $G(9K+8G)/(6(K+2G))$ |

The output contains five bulk values, then five shear values, each in
the order Reuss, lower, upper, Voigt, Hill. Eight triples follow, for
phase 1, phase 2, the five estimate pairs in that order, and the trial.
Each triple gives the volumetric stiffness eigenvalue $dK$, the
deviatoric eigenvalue $2G$ of multiplicity $d(d+1)/2-1$, and

$$
ν=\frac{dK-2G}{d(d-1)K+2G}.
$$

The last two bits separately report whether the trial bulk and shear
moduli lie within their closed inner bounds. For example, for
$(K_1,G_1,K_2,G_2)=(2,1,11,6)$, $f_1=2/5$ and $d=3$, the bulk interval
is $[239/52,203/34]$ and the shear interval is $[124/49,121/36]$.
Each dimension includes four trials beyond a single endpoint by $10^{-7}$.
An in-range pair passes the two necessary scalar tests. Realizability
of a pair by one microstructure requires additional information.

## Stability controls

A `stable d nu` record fixes Young's modulus to one. It reports the two
compliance eigenvalues $1-(d-1)ν$ and $1+ν$, followed by a bit for strict
positivity of both. Thus $-1<ν<1/(d-1)$. Both endpoints, perturbations by
$±10^{-7}$ and the interior point zero are covered in each dimension.
An out-of-range trial carries a verified zero bit. Changing that bit to one
invalidates the certificate.
