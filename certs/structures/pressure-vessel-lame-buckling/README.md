# Pressure vessels and columns at first yield

A cylinder with a 50 mm bore radius and a 5 mm wall carries 10 MPa of internal pressure. The thin-wall estimate gives 100 MPa. With a yield strength of 103 MPa that leaves an apparent margin of 3 MPa. Resolving the three principal stresses at the bore gives a different verdict.

| Quantity at the bore | Exact value | Interpretation |
| --- | ---: | --- |
| Radial stress | −10 MPa | Compressive surface traction |
| Hoop stress | 2210/21 MPa | Greater than the membrane estimate |
| Axial stress | 1000/21 MPa | Closed ends |
| Tresca margin | −257/21 MPa | First yield exceeded |
| Squared von Mises margin | 95423/147 MPa² | Below first yield |

The two yield criteria disagree in this example. A squared margin has units of stress squared. Its sign decides the test, but its magnitude cannot be read as a stress reserve.

The [certificate](certs/structure.json) and [verification report](certs/results.txt) cover ten theorems and six counterexamples. The [reproduction guide](BUILD.md) gives the complete check and examples for other geometries. All proofs use integers and rational numbers. The [C11 kernels](native/README.md) compare scalar, AVX2 and AVX-512F results with the exact calculation for 8,195 distinct cylinders and 8,195 distinct columns.

## Stress through the wall

Consider a long, homogeneous, isotropic cylinder with closed ends, far from local end effects. Tension is positive. Let $0<a<b$ be the inner and outer radii, $a\le r\le b$, $p_i>0$ and $p_o\ge0$. Write $d=b^2-a^2$. The [Lamé solution](https://structures.dhu.edu.cn/_upload/article/files/17/08/7d3cfbb24537870263a545aeb205/a150fdee-7a33-43ca-ada1-0b45cb4facf6.pdf) has the form

$$
A=\frac{p_i a^2-p_o b^2}{d},\qquad B=\frac{(p_i-p_o)a^2b^2}{d},
\qquad (\sigma_r,\sigma_\theta,\sigma_z)=(A-B/r^2,A+B/r^2,A).
$$

The radial stress runs from $-p_i$ to $-p_o$. Radial equilibrium requires $r\,d\sigma_r/dr=\sigma_\theta-\sigma_r$. The sum $\sigma_r+\sigma_\theta=2A$ is constant. With the uniform axial stress from end-cap force balance, the axial strain is $(1-2\nu)A/E$ everywhere in the wall. Plane sections remain plane under these assumptions. The axial strain can be non-zero.

The principal stresses lie an equal distance either side of $A$. The [yield measures](https://mechanics.ju.se/SolidMechanics/YieldCriteria.html) therefore reduce to

$$
T=2|B|/r^2,\qquad V^2=3B^2/r^4.
$$

For yield strength $Y$, the two margins are $Y-T$ and $Y^2-V^2$. Zero marks first yield. Either pressure can be greater. Equal pressures give hydrostatic compression with both equivalent stresses zero. When $p_o>p_i$ the hoop stress increases outwards, although the equivalent stresses still peak at the bore.

### What the membrane estimate misses

Set $p_o=0$, $k=b/a$ and $t=b-a$. Hoop stress then decreases strictly outwards. Its peak is $p_i(k^2+1)/(k^2-1)$. The estimate $S=p_i a/t$ uses the inner radius. Both differences are strictly positive for every finite $t>0$.

$$
\sigma_\theta(a)-S
=\frac{p_i(b^2+a^2-a(b+a))}{(b-a)(b+a)}
=\frac{p_i b}{a+b},\qquad
T(a)-S=p_i+\frac{p_i b}{a+b}.
$$

The numerator of the hoop correction contains the **outer radius**. At $a=1$, $b=2$ and $p_i=3$ the peak is 5 and the estimate is 3. Using $a$ in the correction gives 1 instead of 2. The strict bias applies to these two comparisons. It gives no general ordering between the membrane estimate and von Mises stress.

### A pressure limit that thickness cannot remove

For the same internal loading,

$$
T(a)=2p_i+\frac{2p_i a^2}{d},\qquad
V(a)^2=3p_i^2+\frac{3p_i^2a^2(2b^2-a^2)}{d^2}.
$$

The excesses stay positive and tend to zero as $b$ tends to infinity at fixed $a$. A stress-free monobloc cylinder cannot remain wholly elastic at any finite thickness if $p_i\ge Y/2$ under Tresca, or $p_i\ge Y/\sqrt{3}$ under von Mises. Even at $b/a=1000$ and $p_i=Y/2$, the Tresca margin is $-Y/999999$. [Autofrettage and shrink fitting](https://spectrum.library.concordia.ca/id/eprint/974966/) introduce residual stresses and require a separate analysis.

## End restraint, buckling and crushing

For an initially straight prismatic column under concentric compression, let $r_g=\sqrt{I/A_s}$ for section area $A_s$ and second moment $I$ about the buckling axis. With slenderness $\lambda=KL/r_g$, the ideal upper envelope for nominal stress is

$$
S_{\rm lim}=\min\left(Y,\frac{\pi^2 E}{\lambda^2}\right),\qquad
\lambda_c^2=\frac{\pi^2 E}{Y}.
$$

| End restraint | Effective length factor $K$ | Euler load relative to pinned–pinned |
| --- | ---: | ---: |
| Fixed–fixed | 1/2 | 4 |
| Fixed–pinned | 7/10 | 100/49 |
| Pinned–pinned | 1 | 1 |
| Fixed–free | 2 | 1/4 |

The [fixed–pinned factor](https://mechanics.ju.se/SolidMechanics/Buckling.html) rounds the ideal value of about 0.699. The arithmetic uses exactly 7/10. Fixed–fixed restraint gives **16 times** the cantilever Euler load for the same member. That ratio carries over to the envelope precisely when the larger Euler load is at or below the yield load.

Below $\lambda_c$ the Euler stress exceeds $Y$. For $E=200\,000$ MPa, $Y=250$ MPa and pinned ends at $L/r_g=40$, it is $125\pi^2$ MPa, more than four times yield. At $L/r_g=200$ both the fixed–fixed and cantilever columns buckle elastically in this idealisation. The strict bounds $98696/10000<\pi^2<98697/10000$ decide these examples. A yield stress between the stress bounds leaves the comparison unresolved.

### Eccentric load

Apply equal end eccentricities $e>0$ to a pinned member with a symmetric section and equal tensile and compressive yield strengths. Take compression as a positive magnitude here. Put $s=P/A_s$ and $\eta=ec/r_g^2$, where $c$ is the distance to the extreme compressive fibre. The [secant formula](https://mechanics.ju.se/SolidMechanics/Buckling.html#eccentric-load-and-the-secant-formula) gives

$$
\sigma_{\max}=s(1+\eta\sec z),\qquad z=\frac{L}{2r_g}\sqrt{s/E}.
$$

Up to the smaller of yield and Euler stress, $(Y-s)\cos z-\eta s$ decreases strictly from $Y$ to a negative value. Its unique zero therefore lies below the concentric limit. With the same material, $\eta=1/2$ and $L/r_g=80\pi/3$, the concentric limit is 250 MPa. At $s=125$ MPa the angle is $\pi/3$ and the secant is 2. The first-yield load falls by **exactly half**. With $L/r_g=80$ instead, the certified first-yield stress lies strictly between 128.478384 and 128.478385 MPa.

## Rounding in thin walls

Take $a=70\,000$ and $b=70\,007$, so $t/a=1/10\,000$. Both radii are exactly representable in binary32. Rounding the two squares separately to nearest with ties to even gives 4,900,980,224 and 4,899,999,744 for the outer and inner squares. Their difference is 980,480. The factored product $7\times140\,007$ gives the exact 980,049. The [rounding trace](scripts/cancellation.py) checks adjacent representable values at every step. Factoring cannot restore information already lost when rounding the radii.

## Scope

These synthetic cases check elastic first yield and ideal instability. They cannot establish allowable working pressure, ultimate collapse load or airworthiness. End details, imperfections, local shell buckling, inelastic buckling, fatigue, temperature, material variation and design factors require separate assessment.

[Apache-2.0 licence](LICENSE) · `WEIGHTS=0`
