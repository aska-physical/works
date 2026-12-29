# Illuminated junctions under load

Current density $J$ is positive when the cell supplies power. Voltages are in
V, currents per unit area in A/cm², power densities in W/cm² and area-specific
resistances in Ω cm². Write $r=R_s$, $R=R_{\rm sh}$ and $U=V+rJ$. The
[single-diode circuit](https://pvpmc.sandia.gov/modeling-guide/2-dc-module-iv/single-diode-equivalent-circuit-models/)
gives

$$
F(U)=J_{\rm ph}-J_0(\exp(U/a)-1)-U/R,\qquad J=F(U).
$$

Choose the thermal scale $a=n k_B T/q=d/\log 2$ with $d=18/1000$ V. At
$U_k=kd$ the exponential is exactly $2^k$. This choice holds temperature and
ideality factor fixed throughout the sweep. Only the grid values of the
exponential need to be rational.

The device uses $J_0=10^{-12}$, $R=1000$ and
$J_{\rm ph}=J_0(2^{35}-1)+35d/1000$. Each of the 36 samples gives

$$
J_k=F(kd),\qquad V_k=kd-rJ_k,\qquad P_k=V_k J_k.
$$

The verifier checks the implicit equation
$(J_{\rm ph}-J_k)R=J_0(2^k-1)R+V_k+rJ_k$ at the required junction voltage.
The last node gives $V_{\rm oc}=35d$ for every $r$. To put short circuit at
index $h<35$, choose $r=hd/J_h$. Then $J_{\rm sc}=J_h$ exactly. Strict
decrease of $F$ makes both circuit limits unique.

## Why series resistance reduces fill factor

Let $M(r)$ be the maximum of $VJ$ at series resistance $r$. Define
$FF(r)=M(r)/(V_{\rm oc}J_{\rm sc})$ and the loss
$\Delta FF_{\rm series}(r)=FF(0)-FF(r)$.

Let $u(J)$ be the inverse of $F$ on $0\le J\le J_{\rm ph}$. It is decreasing
and strictly concave since $F'<0$, $F''<0$ and
$u''=-F''(u)/(F'(u))^3<0$. Write $s=J_{\rm sc}$, so $u(s)=rs$. Increasing
$r$ strictly decreases $s$. At a fixed fraction $0<x<1$ of short-circuit
current the normalised power is

$$
\frac{P(xs)}{V_{\rm oc}s}
=\frac{x}{u(0)}[u(xs)-x u(s)].
$$

The derivative of the bracket with respect to $s$ is
$x[u'(xs)-u'(s)]>0$. Thus every interior fraction yields strictly less
normalised power as $r$ increases. The endpoints give zero. Taking the
maximising fraction for the larger resistance proves that the optimum also
falls strictly, so the loss increases strictly. The optimum lies between
zero and one, excluding both endpoints, because voltage and current at an
interior point are below their respective circuit limits.

In the series table, `ff` uses the largest **sampled** power. The sampled
loss `ff_loss` is measured from $r=0$. The smooth curve has a fill factor in
`[ff, ff_ceiling]`. The nine intervals are disjoint and strictly ordered.

## Ten times the resistance, half the peak power

Put $A=J_{31}$ and $B=J_{33}$. Solving $2P_{33}(10r)=P_{31}(r)$ gives

$$
r_* = d\frac{66B-31A}{20B^2-A^2}
=\frac{267933331640625}{260173311608261}\ \Omega\,\mathrm{cm}^2.
$$

The verifier compares each candidate with every other sample. It also checks
that both peaks are exact for continuous **linear interpolation** of the
computed $V(J)$ points. The chords have decreasing negative slopes as current
increases. On a chord with slope $m$, the derivative of power is $V+mJ$. It
decreases along the chord and drops at each join. Its signs on the two sides
of the selected knot therefore certify the global maximum. For any series
module of identical equal-area cells at the same illumination the peak powers
scale by the same area and cell count, preserving the factor of two.

### Bounds for the smooth curve

The interpolated peak need not coincide with the smooth optimum. At a sampled
peak $(v,j)$ the tangent to $u$ has slope $-t$, where

$$
t=\left(1/R+J_0 2^k\log(2)/d\right)^{-1}.
$$

Concavity puts $u$ below its tangent, hence for $J=j+z\ge0$,

$$
P(J)\le vj+[v-(r+t)j]z-(r+t)z^2.
$$

A candidate ceiling $C$ suffices if
$4(r+t)(C-vj)-[v-(r+t)j]^2\ge0$. This expression is concave in $t$, so two
endpoint checks suffice. To bound $t$ the verifier uses
$69/100<\log(2)<7/10$. The series for $2\operatorname{atanh}(1/3)$ begins
with $2(1/3+1/81)$ and the positive remainder is bounded by
$2/[5\cdot3^5(1-1/9)]$.

For the smooth peak power $M(r)$, each `defects` row encloses
$M(10r)/M(r)$ by dividing the sampled lower bounds by the opposing upper
bounds and vice versa. At $r_*$ the ratio is between $49/100$ and $51/100$.
At $r=1$ it is strictly above half and at $r=21/20$ it is strictly below.
Over $0\le J\le J_{\rm ph}$, a resistance change $\Delta r$ alters each
power by at most $J_{\rm ph}^2|\Delta r|$. The same holds for the maximum.
Continuity therefore guarantees an exact smooth half-power crossing inside
$(1,21/20)$, without assuming that its resistance is rational.

## What a low shunt resistance guarantees

Reducing $R$ at fixed $r$ lowers $F(U)$ at every positive junction
voltage. At the new optimum, holding its positive current fixed, the
old cell could supply a larger junction voltage and hence more power.
Thus leakage strictly reduces peak power. For any positive operating
point the diode draws current, so

$$
V<RJ_{\rm ph}-(R+r)J,\qquad
P_{\rm max}<\frac{R^2 J_{\rm ph}^2}{4(R+r)}.
$$

The power bound follows by maximising the quadratic in $J$. Also
$V_{\rm oc}<RJ_{\rm ph}$. Both bounds vanish with $R$. Relative to the
reference cell with $r=0$, $V_{\rm ref}=35d$ and $J_{\rm ref}=J_{\rm ph}$,
crossing below $R=V_{\rm ref}/J_{\rm ref}$ guarantees voltage below the
reference and power below a quarter of its voltage–current rectangle.

Using the **degraded cell's own** circuit limits changes the conclusion.
Subtracting the two current balances gives
$V_{\rm oc}<(R+r)J_{\rm sc}$ since the diode current increases strictly.
For $r=0$ this rules out $R<V_{\rm oc}/J_{\rm sc}$. With series resistance
the last shunt row has open circuit at index 18 and short circuit at index 9.
It satisfies $R<V_{\rm oc}/J_{\rm sc}$ yet supplies positive power at
index 13. Leakage causes progressive loss without a universal cut-off.
