# Proofs and certificate format

The two streams have constant heat capacity rates $C_h,C_c>0$ in kW/K.
The duty $Q$ is a heat transfer rate in kW. Temperatures are absolute and in
kelvin. The overall conductance is $G=UA$ in kW/K. Assume adiabatic outer
walls, negligible axial conduction, no phase change or pressure loss, and
a single pass in each stream. Write

$$
D=T_{h,i}-T_{c,i}>0,\qquad
r=C_{\min}/C_{\max},\qquad N=G/C_{\min}>0.
$$

Here $i$ and $o$ refer to the inlet and outlet of the subscripted stream.
The boundary $r=0$ denotes the limiting case of one infinite capacity rate.
The standard engineering relations are given in the
[heat transfer handbook, section on heat exchangers](https://handbook.ashrae.org/handbooks/F21/IP/F21_Ch04/F21_Ch04_ip.aspx).
The following derivations and checks are self-contained.

## What the certificates establish

The ten results below separate analytic arguments from their finite
arithmetic checks. [The algebra checks](laws.py) and the
[comparison checker](dominance.py) clear denominators and verify polynomial
identities. If the degree in each variable is at most $d_j$, a grid of
$d_j+1$ distinct rational values per axis suffices by successive application
of the univariate root bound. The degree bounds follow by counting the
factors of each variable in the displayed products. The comparison record
also supplies sparse polynomial coefficients, checked against the quotient
rule and the differential equations.

The sign arguments, integration and limits are given here. The executable
checks use exact arithmetic for the identities, rational interval endpoints
and individual examples. The examples illustrate the theorems. The proofs
of the universal claims do not depend on how finely the examples are spaced.

## 1. Energy balance and the outlet criterion

Let $e$ denote effectiveness. Conservation on each side gives

$$
Q=C_h(T_{h,i}-T_{h,o})=C_c(T_{c,o}-T_{c,i})=e C_{\min}D.
$$

Subtracting the two outlet temperatures gives
$T_{h,o}-T_{c,o}=D[1-(1+r)e]$, since
$C_{\min}/C_h+C_{\min}/C_c=1+r$ in either ordering. The cold outlet is
hotter precisely when $e>1/(1+r)$. The [designs](certificates/designs.json)
check both heat balances and both capacity orderings.

## 2. Balanced counter-flow

With equal rates $C$, the two counter-flow end differences are both
$D-Q/C$. Along the hot stream, each temperature falls by $dq/C$ for an
increment $dq$ of duty, so this difference is constant. Integrating
$dq=(T_h-T_c)\,dG$ gives $Q=G(D-Q/C)$. Hence

$$
c(N,1)=\frac{N}{1+N},\qquad
c(M,1)-c(N,1)=\frac{M-N}{(1+M)(1+N)}.
$$

For positive rational $N$ the first expression is rational and strictly
between zero and one. The second is positive for $M>N$. The remaining
deficit $1/(1+N)$ tends to zero. No exponential evaluation is needed.

## 3. Parallel-flow ceiling and no temperature cross

In parallel flow the local gap $\Delta$ decreases by
$(1/C_h+1/C_c)dq$. Integration gives
$\Delta_o/D=E=\exp[-(1+r)N]$. By the outlet criterion,

$$
p(N,r)=\frac{1-E}{1+r},\qquad \frac{1}{1+r}-p(N,r)=\frac{E}{1+r}.
$$

At every finite positive $N$, $0<E<1$, so the outlet gap is $DE>0$.
As $N$ grows without bound, $E$ tends to zero. The limiting ceiling is
attained only in the limit, and equals $1/2$ at $r=1$.

## 4. Counter-flow crossing with positive local differences

In counter-flow the gap changes along the hot stream by
$(1/C_c-1/C_h)dq$. At $r<1$ the smaller and larger end differences
are $D(1-c)$ and $D(1-rc)$, respectively. Integrating the gap equation
therefore gives

$$
X=\exp[-(1-r)N]=\frac{1-c}{1-rc},\qquad c=\frac{1-X}{1-rX}.
$$

The two normalised gaps are $X(1-r)/(1-rX)$ and $(1-r)/(1-rX)$,
both positive. Since $(1+r)c-1=(r-X)/(1-rX)$, an outlet cross occurs
exactly for $X<r$. At $r=1$ the equivalent condition is $N>1$. The two
outlet temperatures belong to different ends of the exchanger.

## 5. Strict dominance at the same number of transfer units

Differentiate the two effectiveness laws with respect to $N$, including
the balanced branch separately. Their derivatives and the equation for
$d=c-p$ are

$$
c'=(1-c)(1-rc),\qquad p'=1-(1+r)p,\qquad d'+(1+r)d=rc^2.
$$

Both arrangements start at zero. Multiplication by the integrating factor
and integration give

$$
d(N)=r\int_0^N \exp[-(1+r)(N-t)]\,c(t,r)^2\,dt.
$$

The integrand is strictly positive for $t>0$. Thus $d(N)>0$ whenever
$N>0$ and $0<r\le1$. Equality holds for $r=0$ or $N=0$.

For an exact comparison of exponential factors, take $r=n/m<1$ in lowest
terms and rational $0<s<1$. Set $N=-m\log s$. Then
$X=s^{m-n}$ and $E=s^{m+n}$. The [comparison table](certificates/dominance.json)
contains 55 strict comparisons of this form and five equality cases.
It checks $XE=s^{2m}$ and $E/X=s^{2n}$ to enforce the same $N$.
The parameterisation makes the factors rational. It requires no assumption
that the logarithm or $N$ is rational.

Five more comparisons take $r=1$ and $N=-\log s$. The function
$-\log s-2(1-s)/(1+s)$ vanishes at one and has derivative
$-(1-s)^2/[s(1+s)^2]$. Consequently

$$
c(N,1)>\frac{2(1-s)}{3-s},\qquad
\frac{2(1-s)}{3-s}-p(N,1)=\frac{(1-s)^3}{2(3-s)}>0.
$$

## 6. Logarithmic mean and the arithmetic duty error

For terminal gaps $a>b>0$ set $t=a/b$ and $u=\sqrt t$.
The functions $\log t-2(t-1)/(t+1)$ and $u-1/u-2\log u$ vanish at
one. Their derivatives are $(t-1)^2/[t(t+1)^2]$ and $(u-1)^2/u^2$.
Both are positive above one. Rearrangement gives

$$
\sqrt{ab}<L=\frac{a-b}{\log(a/b)}<\frac{a+b}{2}.
$$

Exchanging the ends leaves $L$ unchanged. At equality the continuous
value is $a=b$. The local gap is affine in cumulative duty, so integrating
$dG=dq/\Delta(q)$ gives $Q=GL$. Using the arithmetic mean strictly
overstates the duty for fixed positive $G$ and unequal positive gaps.
For each non-constant design, the verifier also cancels the common
logarithm in $C_{\min}NL$ and recovers $Q$ exactly.

### Rational logarithm enclosures

For $x\ge1$ write $x=2^k v$ with $1\le v\le2$. For $v$ and for $2$ use
$z=(v-1)/(v+1)\in[0,1/3]$. Integrating the finite geometric expansion
of $2/(1-w^2)$ from zero to $z$ gives

$$
0\le\log v-2\sum_{j=0}^{9}\frac{z^{2j+1}}{2j+1}
\le\frac{2z^{21}}{21(1-z^2)}.
$$

The remainder integrand is $2w^{20}/(1-w^2)$, bounded above by
$2w^{20}/(1-z^2)$. Combine the two enclosures as $k\log 2+\log v$.
For ratios below one, negate the enclosure of the reciprocal and exchange
its endpoints. The [generator](generate.py) uses repeated halving and a
power recurrence. The [verifier](verify.py) uses integer bit lengths and
direct odd powers. It checks the tighter inequalities
$ab<L_{\rm lo}^2$ and $2L_{\rm hi}<a+b$ with a positive lower bound.
The [15 cases](certificates/means.json) include equality, both orders,
a ratio of 4,096 and a difference of $10^{-30}$ K.

## 7. Fouling and effectiveness loss

Let $R_f\ge0$ be the added **total** resistance in K/kW at the original
area. Put $\alpha=G R_f$. Adding resistances in series gives

$$
\frac1{G_f}=\frac1G+R_f,\qquad
G_f=\frac G{1+\alpha},\qquad N_f=\frac N{1+\alpha}.
$$

At equal rates the exact effectiveness loss in counter-flow is

$$
c(N,1)-c(N_f,1)=\frac{N\alpha}{(1+N)(1+N+\alpha)}.
$$

The [balanced cases](certificates/fouling.json) include zero resistance.
For positive resistance both arrangements lose effectiveness since both
derivatives in the comparison proof are positive. If $r<1$ and $X<Y$
are the clean and fouled counter-flow factors, the loss is
$(Y-X)(1-r)/[(1-rX)(1-rY)]$. The parallel-flow loss is
$(E_f-E)/(1+r)$. For [twelve paired examples](certificates/losses.json)
choose $r=n/m$, $p>q>0$ integers and a rational base $s$ in $(0,1)$.
Use $N=-mp\log s$, $N_f=-mq\log s$ and $\alpha=p/q-1$.
Both losses are then rational even though the two NTUs involve logarithms.

## 8. Minimum area for the original duty

Hold the clean coefficient, inlet conditions and capacity rates fixed.
Strict increase of effectiveness means that restoring the same duty
requires restoring conductance $G$. If the new area is $kA$ there are
two distinct conventions.

| Assumption as area changes | Total resistance after enlargement | Minimum factor $k$ |
|---|---|---|
| Fixed total $R_f$ | $1/(kG)+R_f$ | $1/(1-\alpha)$ for $\alpha<1$ |
| Fixed area-specific resistance $A R_f$ | $1/(kG)+R_f/k$ | $1+\alpha$ |

In each row the resistance decreases strictly with $k$. Equate it to $1/G$
to obtain the factor. In the first row no finite area suffices when
$\alpha\ge1$. At equality the target is approached only as area tends to
infinity.

## 9. Local pinch feasibility

Assume matching positive duties and strictly positive temperatures.
Pair hot inlet with cold inlet in parallel flow and with cold outlet in
counter-flow. Let $a$ be that end difference and $b$ the difference at the
other end. At fraction $w\in[0,1]$ of total duty the gap is
$(1-w)a+wb$. A strictly positive gap throughout is equivalent to
$\min(a,b)>0$. It gives a finite positive conductance by integration.
A gap tending to zero at one end makes the conductance integral diverge.
For a specified positive minimum approach $d$, the practical test is
$\min(a,b)\ge d$.

## 10. Entropy generation

For each positive duty increment, the local entropy change is
$dq(1/T_c-1/T_h)=dq\,\Delta/(T_h T_c)$. Feasible positive gaps give
positive entropy generation throughout. Integration of the two stream
contributions gives the entropy generation rate in kW/K,

$$
\dot S_{\rm gen}=C_h\log(T_{h,o}/T_{h,i})+C_c\log(T_{c,o}/T_{c,i}).
$$

The same log enclosures certify a strictly positive lower bound for each
of the 43 designs. A proposed set of terminal temperatures can pass this
overall sign test and still fail the local test.

## Four counterexamples

For the [three impossible duties](certificates/violations.json), the
inlets are 400 K and 300 K. All three conserve energy exactly.

| Flow | $C_h,C_c$ | $Q$ | End differences in K | Overall entropy change |
|---|---|---:|---|---|
| Parallel | 2, 2 | 125 | 100, −25 | Positive |
| Counter | 1, 2 | 110 | 45, −10 | Positive |
| Counter | 4, 5 | 600 | −20, −50 | Negative |

The first two have opposite signs at the ends, so a real logarithm of
the ratio is undefined. In the third the signed expression equals
$-30/\log(5/2)$ K. With positive conductance this cannot yield positive
duty. Each of these specifications is therefore infeasible.

The [fourth example](certificates/rounding.json) tests direct binary32
evaluation. Take $C_h=1$, $C_c=40/(40-\delta)$,
$\delta=2^{-21}$ K in numerical kelvin units, inlets of 360 K and 300 K,
and $Q=40$ kW. The counter-flow gaps are $20+\delta$ and $20$ K.
Here $X=20/(20+\delta)$, $N=(40/\delta)\log(1/X)$ and $c=2/3$.
The [rounding proof](rounding.py) encodes the inputs with nearest rounding
and ties to even, then checks their rounding cells independently.

The spacing at 20 K is $2^{-19}$ K. Both gaps round to `0x41a00000`.
Their rounded difference is zero, the ratio is one and its logarithm
is zero. Division of zero by zero gives NaN under default non-trapping
arithmetic. The exact unequal mean lies strictly between the gaps, inside
the same rounding cell. Its correctly rounded value is 20 K. Setting
$\delta=0$ gives the balanced control $N=2$ with $L=20$ K exactly.

## Reproducing the checks

The portable checks require Python 3.10 or later with its standard library,
Make and a SHA-256 checksum utility. The complete check also needs an
x86-64 system supporting AVX2 and AVX-512F, a C11 compiler with the indicated
intrinsics and flags, and the address and undefined behaviour sanitiser
runtimes. No network access is required.

```sh
make proofs mutations
OMP_NUM_THREADS=1 make check
make clean
```

The default target runs both generator and verifier under `python3 -I -B`,
`python3 -I -O -B` and `python3 -I -B -W error`. It compares the generated
files and [manifest](SHA256SUMS) byte for byte without overwriting them.
Only `make regenerate` replaces those files. Rational fields are canonical
strings, and exponents and polynomial coefficients are integers. The
semantic checks reject duplicate keys and floating-point JSON numbers.

The [mutation suite](mutate.py) alters 33 formulae in temporary source
copies and each of 22 rounding fields in turn. Every changed generator
must run successfully and produce a different record. The independent
verifier must reject it without consulting a checksum.
The [native checks](native/README.md) use a separate integer scale,
compare fourteen output words per state and time only the kernel calls.
