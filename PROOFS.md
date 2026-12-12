# Proofs and scope

Each of the 15 results below has a corresponding group of coefficient checks
in [identities.py](identities.py). The checker multiplies sparse integer
polynomials and requires every coefficient of each difference to vanish.
The sign arguments, the monotonicity of the exponential and the integral
bounds are given here. [The table verifier](verify.py) checks the numerical
witnesses independently. A finite sweep alone would establish none of the
universal statements.

## Electrode kinetics

Use the single-electron convention with the anodic coefficient $\alpha$.
Let $F,R,T>0$, $x=F\eta/(RT)$ and $j_0\ge0$. The starting law is

$$
j(x)=j_0\left(e^{\alpha x}-e^{-(1-\alpha)x}\right).
$$

Here $\eta$ is a signed interfacial overpotential. We take the exponential
factor as the rational input. This does not require both a non-zero rational
$x$ and a rational $e^x$. See the
[background on electrode kinetics](https://catalogimages.wiley.com/images/db/pdf/9781118183656.excerpt.pdf#page=17)
for the linear and Tafel regimes.

### Symmetric reduction and oddness

At $\alpha=1/2$ put $u=e^{x/2}=p/q$ with $p,q>0$. The hyperbolic form and
its integer clearing are

$$
j=2j_0\sinh(x/2)=j_0(u-u^{-1}),\qquad pqj=j_0(p-q)(p+q).
$$

Reversing $\eta$ swaps $p,q$, preserving the denominator and negating the
numerator. For rational $j_0$ its own denominator can be cleared too.

### Strict increase

For $0<u<v$ and $j_0>0$,

$$
uv\,[j(v)-j(u)]=j_0(v-u)(1+uv)>0
$$

where the argument here denotes the exponential factor. The exponential
preserves order, so current increases strictly with overpotential.

### Linear limit

Write $s=|u-1|/(u+1)<1$. The substitution $u=(1+s)/(1-s)$ for $u\ge1$,
or its reciprocal otherwise, gives

$$
|x|=4\int_0^s\frac{dt}{1-t^2},\qquad
|j|=\frac{4j_0s}{1-s^2}.
$$

For $0\le t\le s$, the excess of the integrand over one lies between zero
and $t^2/(1-s^2)$. Integrating gives the rational bounds in the table,

$$
4s\le |x|\le 4s+\frac{4s^3}{3(1-s^2)}\le\frac{4s}{1-s^2}.
$$

Thus $j$ and $j_0x$ have the same weak sign and

$$
0\le |j-j_0x|\le j_0|x|\frac{s^2}{1-s^2}.
$$

The multiplier tends to zero. This proves the exact slope
$\lim_{\eta\to0}j/\eta=j_0F/(RT)$ and bounds the error of a finite linear
approximation. The inequality also holds at zero drive and zero exchange
current without dividing by either.

### Tafel error on both branches

For $x>0$ set $X=e^{\alpha x}$ and $Y=e^{(1-\alpha)x}$. The forward and
reverse currents are $j_0(X-1/Y)$ and $j_0(1/X-Y)$. Omitting the smaller
exponential loses a fraction $1/(XY)=e^{-x}$ of the dominant term on
either branch. For the symmetric law at any signed drive this multiplier
is $\min(u,u^{-1})^2$. It tends to zero as $|\eta|$ grows. Relative to the
exact non-zero current magnitude the error is instead $1/(XY-1)$.

### Rectification at matched current

Take $j_0>0$ and $0<\alpha<1$. For positive drive,

$$
\frac{j(x)+j(-x)}{j_0}=\frac{(X-Y)(XY-1)}{XY},\qquad
\frac{j(x)}{-j(-x)}=\frac{X}{Y}.
$$

The sum has the sign of $2\alpha-1$. Both magnitudes increase continuously
from zero to infinity with $x$. In particular, for increasing $X,Y$ the
forward difference clears to $(X_2-X_1)Y_1Y_2+Y_2-Y_1>0$. Interchanging
$X,Y$ proves the reverse case. Hence every matched non-zero current requires
a larger reverse drive magnitude when $\alpha>1/2$ and a smaller one when
$\alpha<1/2$.

For $\alpha=a/b$ the witnesses use $z=e^{x/b}>1$ rational, so
$X=z^a$ and $Y=z^{b-a}$. At $a/b=2/3$, $z=2$, the two normalised currents
are $7/2$ and $-7/4$. For a reversed drive factor $w$, the magnitude is
$(w^3-1)/w^2$. It is $26/9$ at 3 and $63/16$ at 4, bracketing $7/2$.
The table narrows each match by 48 bisections. The verifier evaluates
cleared residuals at both endpoints, including the symmetric controls.

### Passivation

If $j_0=0$, multiplication by the exchange current annihilates both
branches at every finite drive. This precludes strict increase and any
non-zero prescribed current in this law.

### Irreversible power

The sign of $\eta$ is the sign of $p-q$. Since
$pqj(p-q)=j_0(p-q)^2(p+q)$, the irreversible power density $j\eta$ is
non-negative. It is positive precisely when $j_0>0$ and $\eta\ne0$.
The table field `power_lower` bounds $(F/RT)j\eta=|j||x|$ from below by
$4s|j|$. This is the charge-transfer contribution to dissipation.

## Charge limits and capacity

Take $I\ge0$ to be the magnitude of the charging current. Measure the
anode potential against Li/Li⁺. The charge-transfer loss is now a
non-negative magnitude, distinct from the signed $\eta$ above. In the
charge tables, mΩ times A gives mV. All state functions are synthetic.

### Strict charge ceiling

At state of charge $S$ and temperature $T$, set $U=U_{\rm eq}(S)$,
$R_a>0$ and $\eta_{\rm ct}=b+rI$ with $b,r\ge0$. This includes a fixed loss
at $r=0$. Then

$$
V_{\rm anode}=U-IR_a-\eta_{\rm ct}=(R_a+r)(I_{\max}-I),\qquad
I_{\max}=\frac{U-b}{R_a+r}.
$$

If $U\le b$ no non-negative current qualifies. Otherwise $V_{\rm anode}>0$
holds exactly on $[0,I_{\max})$. The continuous ceiling is a supremum.
On an integer milliampere grid the greatest allowed setting is
$\lceil1000 I_{\max}\rceil-1$. The verifier checks both that setting and
its rejected successor. The table uses $U=180-120S$ mV, $R_a=596/T$ mΩ
and $r$ equal to zero or $894/T$ mΩ for $T$ in kelvin.

At equality the positive margin is exhausted. Below zero the rule flags
plating risk. Nucleation, transport and local surface saturation affect
actual deposition. Dendrites and internal short circuits are possible
consequences. See the [experimental study of plating onset](https://doi.org/10.1039/D4TA00244J).

### Coupled charge ceiling

For a non-linear check take $I_0=10$ A and the illustrative thermal voltage
$V_T=257T/2980$ mV. With $u\ge1$ the symmetric law in current magnitudes gives

$$
I(u)=I_0(u-u^{-1}),\qquad
V(u)=U-R_a I(u)-2 V_T\log u.
$$

Here $U,R_a$ are as above. The potential decreases continuously from
$U>0$ to negative infinity, so exactly one factor gives zero. To bracket
it, the generator estimates logarithms after range reduction. The checker
uses a separate expansion directly at each rational endpoint. With
$s=(u-1)/(u+1)$ define

$$
B=2\sum_{j=0}^{63}\frac{s^{2j+1}}{2j+1},\qquad
B\le\log u\le B+\frac{2s^{129}}{129(1-s^2)}.
$$

Indeed the finite geometric identity leaves $t^{128}/(1-t^2)$ in the
integrand for $\log u=2\int_0^s dt/(1-t^2)$. Bounding its denominator
below by $1-s^2$ and integrating gives the stated remainder.

The checker proves positive potential at $u_l$ using the upper log bound
and negative potential at $u_h$ using the lower bound. The interval has
width $2^{-32}$. For each row it proves
$m\le1000 I(u_l)<1000 I(u_h)\le m+1$. This certifies the last accepted
milliampere $m$ exactly, even though the continuous root need not be rational.

### Parabolic growth

For a diffusion-limited solid electrolyte interphase (SEI), assume a constant
$k>0$, initial thickness $L_0\ge0$ and the non-negative solution of
$L^2=L_0^2+2kt$. Squared thickness increases by exactly $2k(t_j-t_i)$
between samples. This gives square-root growth at zero seed. The
[diffusion-limited SEI literature](https://doi.org/10.1149/2.044302jes)
discusses the scope of such ageing laws.

A square time alone need not give rational thickness. At $L_0=k=t=1$,
$L^2=3$, and a rational square root of an integer must itself be an integer
by reduction to lowest terms. For $L_0=0$, choose $2k=c^2$ and $t=m^2$
so that $L=cm$. For $L_0>0$ take rational $m\ge0$ with $m^2<2k$ and set

$$
s=\frac{2L_0m}{2k-m^2},\qquad t=s^2,\qquad L=L_0+ms.
$$

Substitution gives $(L-L_0)(L+L_0)=2ks^2$. The root $s$ increases with
$m$, providing an ordered grid of rational square times and thicknesses.

### Convex retention

Assume retained capacity $C=C_0-\beta(L-L_0)$ with $\beta>0$ over the
range where capacity remains positive. For any $t_j>t_i$ the secant is

$$
\frac{C_j-C_i}{t_j-t_i}=-\frac{2k\beta}{L_j+L_i}.
$$

Successive slopes are negative and strictly increasing. Their difference
has numerator $2k\beta(L_{i+2}-L_i)>0$ over the product of their positive
denominators. This proves strict convexity in physical time, including
unequally spaced samples. The table uses thickness in nm, time in seconds,
$C_0=1$ and $\beta=1/100$ per nm.

### Electrode capacity obstruction

Let $N,P>0$ be available negative and positive capacities in mAh. A first
transfer of $fP$ with $0\le f\le1$ fits exactly when $N/P\ge f$.
Conservation requires at least $\max(0,fP-N)$ outside negative-electrode
intercalation. At full cathode delithiation and $N/P<1$, this is $P-N>0$.
If transfer is compulsory and metal deposition is the only other sink,
at least that amount must plate on cycle one. A cut-off, interphase formation
or another reaction changes the premise. Excess capacity alone cannot rule
out local plating. See [measurements at different electrode balances](https://doi.org/10.1149/1945-7111/ac4b87).

## Load and heat

Let $V=V_{\rm oc}>0$, $R=R_{\rm int}>0$ and $0\le I\le V/R$. The table
uses V, Ω, A and W. It includes the idle and short-circuit limits.

### Round-trip loss

For equal charge and discharge current magnitudes and constant parameters,
the Coulombic efficiency $0<e\le1$ multiplies the voltage ratio,

$$
\eta_E=e\,\frac{V-IR}{V+IR},\qquad
1-\eta_E=\frac{(1-e)V+(1+e)IR}{V+IR}.
$$

This gives the stated voltage-only formula at $e=1$, and strict loss for
every $I>0$. At zero current the ratio denotes a limit.

### Maximum load power

The identity $V^2-4R I(V-IR)=(V-2RI)^2$ proves the unique maximum
$V^2/(4R)$ at $I^*=V/(2R)$. There the terminal voltage is $V/2$ and
the one-way load efficiency is $1/2$. The equal-current round trip gives
$e/3$. For example, $V=4$ V and $R=1/10$ Ω give 20 A at peak power.

### Steady thermal ceiling

Write $G=hA>0$ in W/K and $\Delta=T_{\max}-T_{\rm amb}\ge0$ in K. With
only ohmic heat and linear cooling, the steady rise is $I^2R/G$. Hence

$$
T_{\rm steady}\le T_{\max}
\quad\Longleftrightarrow\quad
I^2R\le G\Delta
\quad\Longleftrightarrow\quad I^2\le G\Delta/R.
$$

Heat increases strictly for increasing non-negative current. Equality
meets the thermal bound. Comparing squares avoids rounding the limiting
current. At 10 A through $1/10$ Ω, 10 W of heat exceed a 9 W cooling
budget even with positive terminal voltage. This test excludes
temperature-dependent resistance and exothermic reactions. Those effects
matter in [thermal runaway](https://doi.org/10.1149/1.3515880).

## Binary32 counterexample

The [integer simulation](drift.py) starts at $15/32$ of
3,600,000,000 µA s. Each 1 ms at 1.8 A adds 1,800 µA s, or $1/2000000$
of capacity. The exact total after 100,000 steps is 1,867,500,000 µA s.
The binary32 experiment rounds the normalised increment once and then
rounds every sum to nearest, with ties to even. Its positive normal numbers
are all integer multiples of $2^{-44}$ for this trajectory.

In these ticks the stored increment is 8,796,093. A unit in the last place
is $2^{19}$ below half charge and $2^{20}$ above. The increment lies
strictly within half a unit of 17 smaller units and of eight larger units.
The exceptional addition at step 61,681 crosses the change in spacing.
Its exact sum lies between the two unequal rounding midpoints around
$1/2$, so it rounds to $1/2$. The remaining 38,319 steps advance by
eight larger units each. This gives final word `0x3f04ad78` and exact drift

$$
\frac{1086895}{2097152}-\frac{83}{160}=-\frac{5013}{10485760}.
$$

The verifier proves the two constant strides and the transition directly.
The generator performs the full sequence of integer roundings.
