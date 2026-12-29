# What keeps a feed path open?

## Equal volumes and different freezing times

Write $V$ for volume, $A$ for the area through which heat is lost and $B>0$ for a common mould constant. Chvorinov’s rule gives

$$
M=\frac VA,\qquad t_s=B M^2.
$$

If $B=p/q$ and the exponent is a positive integer $n$, the more general law clears to $q A^n t_s=p V^n$. All factors we divide by are positive. The [shape certificate](certificates/shape.json) checks this identity at five exponents. The remaining time comparisons use $n=2$ and the same $B$ throughout. Two different mould constants would introduce their ratio into the comparison.

For a sphere $M=R/3$ and for a cube $M=a/6$. Comparing their cubes at a common volume avoids both a cube root and a numerical approximation to $\pi$.

$$
M_{\rm sphere}^3=\frac{V}{36\pi}>\frac{V}{144}>
\frac{V}{216}=M_{\rm cube}^3.
$$

The unit disc lies strictly inside a square of area four apart from its points of contact. This gives the only bound on $\pi$ we need.

For sides $L,W,t$ put $S=LW+Lt+Wt$. The arithmetic–geometric mean inequality gives $S^3\geq27(LWt)^2$, with equality only when all three sides agree. As the box has area $2S$, every non-cubic box has a smaller modulus than the equal-volume cube. The thin plate limit follows directly from

$$
M_{\rm plate}=\frac{t/2}{1+t/L+t/W}.
$$

The edges shorten the freezing time even for a very wide plate. At $V=729$, a plate measuring $27\times27\times1$ has modulus $27/58$ and the cube has modulus $3/2$. Raising these positive moduli to any common positive power preserves their order.

## How much feeding time and how much liquid?

Let $X=M_r/M_c$ and $Y=V_r/V_c$. The [feeding certificate](certificates/feeding.json) records three decisions in this order.

1. Require $X\geq6/5$. Since $t_r/t_c=X^2$, this is equivalent to $t_r/t_c\geq36/25$.
2. Require $Y>b$ and $X\geq a/(Y-b)+c$. The curve describes the boundary. The accepted side satisfies $(X-c)(Y-b)\geq a$. We use the illustrative values $(a,b,c)=(1/10,1/20,1)$. The curve itself is undefined at the pole. The reference refuses to evaluate it for $Y\leq b$ and the batch marks the criterion false there.
3. The available volume is $\eta_{\rm eff} V_r$. Shrinkage consumes $\beta(V_c+V_r)$ because the reservoir also contracts. Their difference must be non-negative. For positive shrinkage this requires $\eta_{\rm eff}>\beta$ and $Y\geq\beta/(\eta_{\rm eff}-\beta)$.

We vary the curve and the volume balance independently. In particular, the fitted offset $b$ stays fixed as the test input $\beta$ changes. This lets us exercise the three equalities in one row.

| Case | $X$ | $Y$ | $t_r/t_c$ | Liquid surplus | Failed checks |
|---|---:|---:|---:|---:|---|
| All three boundaries | 6/5 | 11/20 | 36/25 | 0 | None |
| Riser freezes first | 4/5 | 1/2 | 16/25 | 5 | Timing and curve |
| Riser freezes late but misses the margin | 11/10 | 11/10 | 121/100 | 23 | Timing |
| Riser cannot supply the contraction | 8/5 | 2/5 | 64/25 | −6 | Volume |

The last case makes the distinction particularly clear. The hot spot can draw at most eight units from the riser while the two volumes contract by fourteen. Six units remain unaccounted for even with an open neck. A non-negative balance rules out that particular deficit. It says nothing about gas porosity, permeability or the actual thermal history of an alloy.

## How insulation changes the optimum

Let $x=H/D$, let $s>0$ be the fraction of side-wall heat loss retained and let $e$ be the sum of the two end-face loss fractions. A fully cooling face contributes one and an adiabatic face contributes zero. Weighting the areas in this way is a specified simplification of heat transfer.

$$
V=\frac{\pi D^2 H}{4},\qquad
A=\pi D^2(sx+e/4),\qquad
M=\frac{Dx}{4sx+e}.
$$

For a closed cylinder with both ends cooling, $s=1$ and $e=2$, so $M=DH/[2(D+2H)]$. At fixed volume minimise $A^3/V^2$, which is proportional to $(4sx+e)^3/x^2$. For $e>0$ set $x_*=e/(2s)$ and $u=x/x_*$. Division by the value at $x_*$ gives

$$
\frac{(2u+1)^3}{27u^2}
=1+\frac{(u-1)^2(8u+1)}{27u^2}.
$$

This factorisation proves a strict global minimum of area and hence a strict maximum of modulus at $u=1$. The [cylinder certificate](certificates/cylinder.json) includes three designs of volume $54\pi$ and verifies the factorisation at four distinct positive arguments. After clearing the denominator the two sides are cubics.

| Heat loss | $s$ | $e$ | Optimum $H/D$ |
|---|---:|---:|---:|
| Both ends and wall | 1 | 2 | 1 |
| Cooling top, base joined to casting | 1 | 1 | 1/2 |
| Same ends, half the wall loss | 1/2 | 1 | 1 |

Insulating the top alone when the base is already adiabatic leaves $e=0$. Then $M=D/(4s)$ and increasing $D$ while holding $D^2H$ fixed always raises $M$. There is no finite optimum under those assumptions.

**Yield requires a different comparison.** At fixed volume every riser uses the same amount of metal. At fixed target modulus, $A^3/V^2=V/M^3$, so the same factor gives the volume ratio $V_r/V_*$. For $u=2$ the ratio is $125/108$. With casting volume $4V_*$ and no running system, the fraction of poured metal in the casting falls from $4/5$ to $432/557$.

## When the neck freezes first

Along a single path to a riser, require $M_i<M_{i+1}$ on every edge. With the common quadratic law the times increase strictly too. At the instant any section freezes, every section downstream towards the riser is still liquid in this discrete description. A tie provides no positive interval.

The [path certificate](certificates/direction.json) compares $(1/2,1,11/10,6/5)$ with $(1/2,1,3/4,6/5)$. At $B=1$ the narrower neck freezes at $9/16$, the hot spot at $1$ and the riser at $36/25$. The neck isolates the hot spot despite the reservoir passing all three feeding tests. The section pairs specify local moduli. We reuse the casting modulus at the hot spot and do not add the section volumes to the volume balance.

## A single-precision false acceptance

Use $(V_c,A_c,V_r,A_r)=(211,286,107,119)$ with $\eta_{\rm eff}=1/5$ and $\beta=1/20$. The path increases, the margin holds and the feed surplus is $11/2$. Yet

$$
X=\frac{30602}{25109},\qquad
1+\frac{1/10}{107/211-1/20}=\frac{2351}{1929},\qquad
2351\cdot25109-30602\cdot1929=1.
$$

The shortfall is $1/48435261$. The [rounding certificate](certificates/rounding.json) rounds each modulus, each ratio, the constants, the subtraction, the division and the final sum to nearest binary32 with ties to even. For a positive normal input in $[2^k,2^{k+1})$, the spacing is $2^{k-23}$. Integer division by this spacing gives the lower significand and a remainder. Compare twice the remainder with the spacing and use parity at equality.

Both sides become $1277969/1048576$, with word **0x3f9c0088**. The inclusive comparison passes. A separate [C calculation](tests/rounding.c) repeats those operations with single-precision stores. None of the batch decisions uses floating point.

## Physical background

The [discussion of riser sleeves and geometric modulus](https://beckermann.lab.uiowa.edu/sites/beckermann.lab.uiowa.edu/files/2023-10/Sleeves2016.pdf) explains why the heat loss area matters. [Peter Beeley, *Foundry Technology*, figure 3.12](https://www.academia.edu/4161769/foundry_technology_by_peter_beeley) gives the freezing-ratio convention for Caine’s curve. [*Prediction of Macroporosity in Castings*](https://digital.library.unt.edu/ark%3A/67531/metadc666050/m2/1/high_res_d/2137.pdf) discusses progressive freezing towards a riser. The numerical examples here test the stated assumptions and have no alloy calibration.
