# Sheet-metal bending, springback and forming limits

Take a sheet two units thick, bend it through $3/2$ radians around an inside radius of one unit and put the neutral axis a third of the way through the sheet. The bend uses $5/2$ units of blank. The outer fibre stretches by $4/5$ while the inner fibre shortens by $2/5$. Moving the neutral axis inwards changes all three quantities together.

The [certificates](certificates/bending.json) retain those fractions all the way to the decision at a limit. One example sits just $2^{-28}$ above the forming limit. In single precision it lands exactly on the line. A second example crosses the line in the other direction.

[Reproduce the checks and timings](BUILD.md) · [Apache 2.0](LICENSE) · `WEIGHTS=0`

## Where the bend allowance comes from

Write $x=R_i/t$ for the inside radius in thicknesses. A choice of $K$ places the neutral axis at $Kt$ from the inside surface. With a common bend angle $\theta$ in radians, the three arcs have radii $R_i$, $R_i+Kt$ and $R_i+t$. Comparing their lengths gives the bend allowance and the signed engineering strains

$$
BA=\theta(R_i+Kt),\qquad
e_{\rm out}=\frac{1-K}{x+K},\qquad
e_{\rm in}=-\frac{K}{x+K}.
$$

For the examples I use the rational interpolation $K=1/2-1/[4(x+1)]$. It places $K$ between $1/4$ and $5/12$ for $0<x<2$. The inward displacement is $t/[4(x+1)]$, so the axis approaches the middle of the sheet as the radius grows. An actual bend needs a value of $K$ appropriate to the material and process.

## What the minimum radius rules out

Let $0<r_A<1$ be the fractional reduction of area in tension. Under constant volume the corresponding engineering strain is $f=r_A/(1-r_A)$. Equating this to the outer strain for a mid-thickness axis gives $x_{\min}=1/(2r_A)-1$. For a displaced axis the useful identity is

$$
(x+K)(1-r_A)(e_{\rm out}-f)
=\left(\tfrac12-K\right)+r_A(x_{\min}-x).
$$

Both terms on the right are non-negative when $K\leq 1/2$ and $x\leq x_{\min}$. The second is positive below the bound, so the outer fibre must exceed the tensile strain proxy there. The converse fails. At $x=1$ and $r_A=9/32$ the bound is only $7/9$, yet $5/11>9/23$.

These comparisons hold the bend at $x=1$ and vary the assumed ductility. I chose the fractions to illustrate contrasting ductilities. Selecting tooling for a particular sheet requires measured material data.

| Sheet | Assumed $r_A$ | $x_{\min}$ | Strain excess, $e_{\rm out}-f$ |
| --- | ---: | ---: | ---: |
| 6061-T6 aluminium | 1/8 | 3 | +24/77 |
| 1100-O aluminium | 2/5 | 1/4 | −7/33 |
| DP980 steel | 1/6 | 2 | +14/55 |
| DQSK steel | 3/8 | 1/3 | −8/55 |

## How much angle remains

Use $R_i$ and $R_f$ here for the initial and final radii **of the line whose length is conserved**. With $S=(R_i/t)(\sigma_y/E')$, Gardiner's retained curvature fraction on $0\leq S<1/2$ is

$$
g=1-3S+4S^3=(1-2S)^2(1+S).
$$

The slope of the lost fraction $1-g$ is $3(1-2S)(1+2S)>0$. Increasing either positive factor in $S$ therefore increases springback until the response is wholly elastic. At and above $1/2$ the retained fraction is zero and there is no finite compensation for a positive target angle.

Conserving the arc gives $\theta_f/\theta_i=R_i/R_f=g$. At $S=1/4$ only $5/16$ of the loaded angle remains, so the required angle is $16/5$ times the target. This is an algebraic inverse, with no tooling or travel constraints. If the radii describe the inside surface instead, the conserved neutral arc gives $(R_i+K_i t)/(R_f+K_f t)$ for the angle ratio. The [worked springback calculation](https://web.mit.edu/2.810/www/files/homeworks/2015_homeworks/sol/hw4-sheet-forming-solutions-2015.pdf#page=5) makes the radius convention explicit.

## Which strain is larger at necking?

For proportional loading with principal true strains $\varepsilon_1$ and $\varepsilon_2$, let $\beta=\varepsilon_2/\varepsilon_1$ and let $n>0$ be the hardening exponent. Use Hill's localised limit on $-1<\beta\leq0$ and Swift's diffuse limit on $0\leq\beta\leq1$. In the [isotropic case of equations 7 and 8](https://doi.org/10.1016/j.aime.2024.100148), the limiting major strains are

$$
H=\frac{n}{1+\beta},\qquad
W=\frac{2n(1+\beta+\beta^2)}{D},\qquad
D=(1+\beta)(2-\beta+2\beta^2).
$$

On the left $\varepsilon_1+\varepsilon_2=n$. On the right $W-n=n\beta(1-\beta)(1+2\beta)/D$. The plane-strain minimum is therefore $\mathrm{FLD}_0=n$, reached again at equal biaxial strain.

Extending both expressions to the left explains a sign that is easy to miss. Since $8(2-\beta+2\beta^2)=(4\beta-1)^2+15$, the denominator is positive. For $-1<\beta<0$,

$$
W-H=\frac{3n\beta}{D}<0,\qquad
\beta W-\beta H=\frac{3n\beta^2}{D}>0.
$$

Swift gives the larger **signed minor strain**. At $\beta=-1/2$ its major strain is $n$ while Hill's is $2n$.

## A decision that changes on rounding

Count a split only when the major strain strictly exceeds the selected limit. On the left this amounts to testing $\varepsilon_1+\varepsilon_2>n$. In the first example the three inputs are $3/8+2^{-28}$, $-1/8$ and $1/4$. The extra stretch disappears when the first input rounds to binary32.

| Example | Exact margin | Binary32 margin | Change |
| --- | ---: | ---: | --- |
| 1 | $2^{-28}$ | 0 | Split to safe |
| 2 | $-29/2^{32}$ | $2^{-25}$ | Safe to split |

The [independent checker](oracle.py) places each input and sum between the rounding midpoints of adjacent binary32 values. The [batch oracle](batch.py) uses integer rounding, including ties to even. Scalar C11, AVX2 and AVX-512F evaluate the exact decision and the single-precision comparison side by side across 131,101 rows. Each path must agree with every bit of all 17 output columns.
