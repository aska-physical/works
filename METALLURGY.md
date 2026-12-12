# What the certificates establish

## The invariant and the charge

The [phase rule at fixed pressure](https://home.iitm.ac.in/ratna/course_material/ME2200/phasediagram_education_module.html)
counts one temperature and $C-1$ independent compositions for each of $P$
phases. Equality of each component's chemical potential across phases supplies
$C(P-1)$ independent constraints. Under these assumptions

$$
F=1+P(C-1)-C(P-1)=C-P+1.
$$

For $C=2$ and $P=3$, $F=0$. This fixes the intensive state locally. To assign
numerical values we use the [Pb–Sn diagram](https://faculty.sites.iastate.edu/tec/files/inline-files/L19%20-%20Phase%20Equilibria%205.pdf#page=34),
the [Al–Si diagram](https://www.usna.edu/NAOE/_files/documents/Courses/EN380/Addl_Resources/EN380_Quiz3_Solution.pdf#page=2)
and the [metastable Fe–Fe₃C diagram](https://faculty.sites.iastate.edu/tec/files/inline-files/L19%20-%20Phase%20Equilibria%205.pdf#page=22).
The [input table](cases.py) uses the printed mass percentages, including the
rounded cementite composition of 6.70% C. The iron section excludes graphite.

Write $a<e<b$ for the low product, parent and high product compositions.
For a eutectic the parent is liquid at $C_E=e$. For the eutectoid it is
austenite. Phase fractions during the reaction require an additional measure
of progress. The certificates compare the limiting states immediately before
and after complete reaction.

## Two ways to account for the same mass

For $a\le x\le b$, the distances $b-x$ and $x-a$ are non-negative and sum to
$w=b-a>0$. Their weighted sum $a(b-x)+b(x-a)=wx$ proves solute balance.
The determinant $w$ gives uniqueness. For $x=a-h$ with $h>0$ the numerators
are $w+h$ and $-h$. At $x=b+h$ they exchange places. The outside examples
assume that the neighbouring phase field extends to the chosen charge on the
product side of this particular reaction.

The primary fraction $P_0$ and the reacting fraction $R$ are tabulated
separately from the phase fractions.

| Charge | Primary solid | $P_0$ | $R$ |
|---|---|---:|---:|
| $a\le x<e$ | Low product | $(e-x)/(e-a)$ | $(x-a)/(e-a)$ |
| $x=e$ | None | $0$ | $1$ |
| $e<x\le b$ | High product | $(x-e)/(b-e)$ | $(b-x)/(b-e)$ |

For the primary composition $s$, $P_0+R=1$ and $sP_0+eR=x$. The reacting
fraction supplies $R(b-e)/w$ of the low product and $R(e-a)/w$ of the high
product. Add $P_0$ to the appropriate product. The resulting fractions
satisfy both balance equations, hence agree with the unique direct solution.
The [polynomial checks](theorems.py) expand both branches after clearing
positive denominators.

In the eutectic iron example, primary austenite or cementite coexists with
ledeburite, itself a mixture of austenite and cementite. The eutectoid examples
count proeutectoid ferrite or cementite separately from pearlite. These are
two temperature sections with separate charges.

### Time–temperature–transformation limits

The [five holds](data/holds.jsonl) illustrate one hypothetical isothermal
section for austenite at 0.76% C and 650 °C. Assume that pearlite is the only
product, that transformation starts at 5 s and that it finishes at 60 s.
Use zero through the start time and one from the finish time onwards. At
12.5 s the only reported bounds are $[0,1]$. The examples show why equilibrium
alone cannot supply a transformation rate. The times are synthetic and have
no status as heat-treatment recommendations.

## Why more liquid reaches the eutectic

Use the [Scheil–Gulliver assumptions](https://www.doitpoms.ac.uk/tlplib/solidification_alloys/summary.php)
of a well-mixed liquid, interfacial partition and no subsequent diffusion
within the solid. Use the same constant $k=a/e$ for the comparison with
equilibrium. This is an idealisation of a hypoeutectic liquidus and solidus.
The calculation below is a finite-step mass balance. Step size affects the
result.

Start with liquid mass $L=1$ and composition $c=x$, with $0<ke\le x<e$
and $0<k<1$. Freeze mass $m=rL$ at composition $kc$, using the liquid
concentration at the start of the step. The residual concentration and enrichment follow from
$Lc=mkc+L'c'$.

$$
L'=L(1-r),\qquad c'=c\frac{1-kr}{1-r},\qquad
c'-c=\frac{cr(1-k)}{1-r}>0.
$$

Choose $r$ as the smaller of a fixed cap in $(0,1)$ and $(e-c)/(e-kc)$.
The latter lies strictly between zero and one because $c<e$ and $k<1$.
It gives $c'=e$. Each full step multiplies $c$ by the same factor greater
than one, so the terminal step occurs after finitely many increments.

With $S=\sum_i m_i k c_i$ the solute already in the solid, the terminal
balance is $x=Le+S$. At equilibrium $L_{\rm eq}=(x-ke)/(e-ke)$. Subtracting
the two balances gives

$$
(e-ke)(L-L_{\rm eq})=(1-L)ke-S=\sum_i m_i k(e-c_i)>0.
$$

Every increment started below $e$. The strictly increasing deposits give a
discrete coring profile. Strict excess requires a positive freezing step.
Starting at $x=e$ instead would give equality. The [casting study, section
2.3.1.1](https://www1.eere.energy.gov/manufacturing/resources/steel/pdfs/castings_fr.pdf#page=110)
discusses how solid diffusion changes segregation.

For the Al–Si example at 7% Si, $k=11/84$. A cap of $1/3$ gives two steps.

| Step | Fraction of current liquid frozen | Si in deposit (%) | Si in residual liquid (%) | Liquid mass |
|---|---:|---:|---:|---:|
| Initial | 0 | — | 7 | 1 |
| First | 1/3 | 11/12 | 241/24 | 2/3 |
| Final | 25788/113753 | 2651/2016 | 63/5 | 175930/341259 |

## Strength, reversal and the shear comparison

Use micrometres for $d$, write $t=\sqrt d=p/q>0$ and set
$t_c=1/10$, so $d_c=1/100$ µm. On a common shear-equivalent scale take
$\sigma_0=100$ MPa, $k_y=300$ MPa √µm and $G=26000$ MPa. Comparing a
uniaxial tensile measurement to a shear limit would require a stress
conversion. The illustrative law is

$$
\sigma_y(t)=
\begin{cases}
\sigma_0+k_y/t & t\ge t_c,\\
\sigma_0+k_y t/t_c^2 & 0<t<t_c .
\end{cases}
$$

The two expressions coincide at $t_c$. For $u>t>0$, the classical strength at
$t$ exceeds that at $u$ by $k_y(u-t)/(tu)$. On the sliding branch the strength
at $u$ exceeds that at $t$ by $k_y(u-t)/t_c^2$. The peak is 3,100 MPa.
The assumed reversal illustrates an inverse Hall–Petch relation.
[Naik and Walley](https://doi.org/10.1007/s10853-019-04160-w) discuss grain-boundary
mechanisms and the uncertainty in experimental evidence for softening.

Use [Frenkel's ideal shear estimate](https://doi.org/10.1007/s10853-021-05991-2)
$G/(2\pi)$ as a comparison scale. For any positive target $M$, a positive
root smaller than $k_y/M$ makes the unmodified Hall–Petch strength exceed
$M$. To certify a finite crossing using only rationals, integrate

$$
\frac{1}{1+z^2}=\sum_{j=0}^{7}(-1)^j z^{2j}+\frac{z^{16}}{1+z^2}
$$

from zero to one. The integral of the finite sum exceeds $3/4$, the remainder
is positive and the full integrand is below one in the interior. Thus
$3<\pi<4$, giving $G/8<G/(2\pi)<G/6$. All strengths on the piecewise curve
are below $G/8$. The classical extrapolations at roots $1/16$, $1/20$ and
$1/40$ exceed $G/6$. Failure to exceed this upper bound is inconclusive.

## Cancellation in binary32

The [rounding traces](binary32.py) use mass fractions throughout. In the
first example $a=0.6189993$, $x=0.619$ and $b=0.6190031$. The original
width is $38/10^7$. The rounded endpoints are 64 binary32 spacings apart,
with the bulk 12 spacings above the lower endpoint. Subtraction of the
stored operands is exact here. Cancellation makes the earlier input
rounding errors large relative to the width.

The rounded fractions reconstruct a residual $+1/80000000$ against the
original rational endpoints. Multiplying by the rounded endpoints and
rounding each product and the sum instead gives a residual $+2^{-24}$
against the rounded charge. At $a=0.61899999$ and $b=0.61900001$ both
endpoints coincide with the rounded bulk. The trace stops before division.
These corridors test numerical resolution near 0.619. They are synthetic,
whereas the Pb–Sn diagram has a much wider product tie line.
