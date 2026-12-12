# Contact and service calculations

The [contact](../certificates/contact.json) and [service](../certificates/service.json)
records use N, mm and MPa for load, length and stress, with
$1\,\mathrm{MPa}=1\,\mathrm{N/mm^2}$. Lengths in a film ratio can use any
common unit. The speed calculation uses SI units. Both loads in a life
ratio use kN. All powers of positive quantities denote the positive branch
when inverted.

## Elastic reduction and internal fit

Take two homogeneous, isotropic, linearly elastic bodies with $E_i>0$ and
$-1<\nu_i<1/2$. Their normal compliances add. Write $E=E^*$ and $R=R^*$
for the reduced quantities throughout.

$$
\frac{1}{E}=\frac{1-\nu_1^2}{E_1}+\frac{1-\nu_2^2}{E_2},\qquad
\frac{1}{R}=\frac{1}{R_1}+\frac{1}{R_2}.
$$

The first surface is convex. A plane contributes zero curvature.
For a concave surface write $R_2=-B$ with $B>0$. The combined curvature
is $(B-R_1)/(BR_1)$, so a finite positive reduced radius requires
**strictly** $B>R_1$. Equality gives zero curvature. A smaller race gives
interference. A zero radius is undefined.

This test concerns fit in one section. A grooved race generally has two
different principal curvatures and an elliptical contact patch. The
[Hertz approximation](https://www.mdpi.com/2075-4442/10/10/233) also
requires a small patch compared with body dimensions and local radii.
Near conformity demands particular care even when the clearance is positive.

## Pressure integrals and scaling

Use [frictionless Hertz contact](https://doi.org/10.1017/CBO9781139171731.005)
under positive normal force $F$. For a sphere on a plane the pressure at
radius $r\le a$ is $p_0\sqrt{1-r^2/a^2}$. Integrating over the disc gives

$$
F=2\pi p_0\int_0^a r\sqrt{1-r^2/a^2}\,dr=\frac{2\pi p_0 a^2}{3}.
$$

Thus $p_0=3F/(2\pi a^2)=3p_{\rm mean}/2$. The Hertz radius and approach
relations are $4Ea^3=3FR$ and $\delta=a^2/R$. Eliminating the radius gives

$$
16E^2R\,\delta^3=9F^2,\qquad R^2(\pi p_0)^3=6FE^2.
$$

For a long cylinder of length $\ell$ on a plane, neglect the ends and set
$w=F/\ell$. With half-width $b$, the pressure across the strip is
$p_0\sqrt{1-x^2/b^2}$. The integral is the area of a scaled semicircle.

$$
w=\int_{-b}^b p_0\sqrt{1-x^2/b^2}\,dx=\frac{\pi b p_0}{2},\qquad
p_{\rm mean}=\frac{w}{2b}.
$$

The peak factor is $4/\pi$. The Hertz half-width gives
$\pi b^2=4wR/E$, hence $\pi p_0^2=wE/R$. The ratio is strictly smaller
than the circular factor since
$\pi/4=\int_0^1(1+x^2)^{-1}\,dx>\int_0^1(1-x^2)\,dx=2/3$.

The certificates keep $\pi$ inside the stated products. For example
`pi_peak_cubed` stores $(\pi p_0)^3$ for the sphere, whereas
`pi_peak_squared` stores $\pi p_0^2$ for the cylinder. The line mean is
stored as $p_{\rm mean}^2/\pi$. No decimal approximation to $\pi$ enters
a proof.

Each scaling vector gives the exponents of independent positive
multipliers of $(F,R,E)$, holding $\ell$ fixed. The vector $(2,-1,-2)$
for $\delta^3$ means multiplying $F,R,E$ by $x,y,z$ changes $\delta^3$
by $x^2/(yz^2)$. The checker balances each exponent in the unreduced
equations. This certifies the scaling for arbitrary positive multipliers.
The numerical rows also check the constants. See the [shear proof](shear.md)
for the stresses along the circular contact axis.

## Sliding wear

For dimensionless wear coefficient $K\ge0$, normal load $W\ge0$, sliding
distance $s\ge0$, indentation hardness $H>0$ and nominal area $A>0$,
the [Archard law](https://www.copper.org/publications/pub_list/pdf/sleevebearing_a1063_06.pdf#page=68)
gives $HV=KWs$. At uniform pressure $p=W/A$, the mean depth satisfies

$$
Ah=V,\qquad Hh=Kps.
$$

The exponent order here is $(K,W,A,s,H)$. Depth varies linearly with
pressure and distance and inversely with hardness at fixed coefficient.
At $K=1/100000$, $W=500$ N, $s=1000$ mm, $A=25$ mm² and $H=2000$ MPa
the volume is $1/400$ mm³ and the depth is $1/10000$ mm. At $H=0$
the cleared equation would require $0=5$ in the same units. Vanishing
numerator and hardness together leave the volume indeterminate.
Calibrating $K$ and allowing pressure or hardness to evolve require
further measurements.

## Film thickness and speed

For dynamic viscosity $\eta$ in Pa s, rotational frequency $n$ in
revolutions per second and nominal pressure $p$ in Pa, the
[Hersey number](https://publications.lib.chalmers.se/records/fulltext/202243/202243.pdf#page=24)
$\eta n/p$ is dimensionless. It places an operating point on the horizontal
axis of a Stribeck curve. The film calculation takes a separate minimum
thickness $h_{\min}$ as input.

Let $S=R_{q,1}^2+R_{q,2}^2>0$ for two root mean square roughnesses.
Since the lengths are non-negative, comparing $\Lambda=h_{\min}/\sqrt S$
with 1 and 3 is equivalent to the following exact tests.

| Squared lengths | Regime used here |
| --- | --- |
| $h_{\min}^2<S$ | Boundary |
| $S\le h_{\min}^2<9S$ | Mixed |
| $9S\le h_{\min}^2$ | Full elastohydrodynamic film |

The examples straddle both equalities by a billionth of a length unit.
They also cover $S=2$ where the combined roughness is irrational.
Two perfectly smooth surfaces give $S=0$ and an undefined ratio.
At zero minimum thickness the boundary regime applies for $S>0$, but
the positive gap needed for fluid separation has vanished. Assessing
seizure risk also requires information on temperature, surface chemistry
and sliding. These [regime thresholds](https://www.stle.org/files/TLTArchives/2026/07_July/Feature.aspx)
are engineering conventions and can vary with the surfaces.

## Rolling fatigue life

The [basic rating life](https://cdn.skfmediahub.skf.com/api/public/0901d196802809de/pdf_preview_medium/Rolling_bearings_-_17000_1_EN_pdf_preview_medium.pdf#page=91)
$L_{10}$ denotes life in millions of revolutions at 90 per cent reliability.
Use a dynamic rating $C>0$ and an equivalent dynamic bearing load $P>0$.
The Lundberg–Palmgren power laws take the following cleared forms.

$$
P^3L_{\rm ball}=C^3,\qquad P^{10}L_{\rm roller}^3=C^{10}.
$$

With $C=30$ kN, the examples compare 7 kN with 14 kN. For any positive
$C,P$, doubling $P$ divides ball life by eight. The cube of the roller
life reduction factor is $2^{10}=1024>1000=10^3$, so that factor exceeds
ten. The rating calculation excludes contamination and lubrication
adjustments. It cannot forecast the failure time of a particular bearing.

## Cancellation in the raceway

For a ball of unit radius and relative radial clearance $g>0$,
$R_2=-(1+g)$ and $R=(1+g)/g$. The [binary32 record](../certificates/binary32.json)
rounds each stored radius, each reciprocal, their sum and its reciprocal
to nearest with ties to even. The verifier checks each word against both
neighbouring midpoints. The witness needs only normal numbers with normal
neighbours and exact zero.

With $g=3/100$, the net curvature falls from $3/103$ to $30541/1048576$.
The resulting radius $2250073/65536$ exceeds $103/3$ by $11/196608$.
The correctly rounded radius is $9000277/262144$. The two outputs are
15 steps apart at spacing $2^{-18}$. If the clearance is available
independently, evaluating $1+1/g$ reduces the absolute error by a factor
of 22 in this example. At $g=2^{-25}$ the stored radii cancel exactly,
blocking inversion despite a finite exact radius of $33554433$.
