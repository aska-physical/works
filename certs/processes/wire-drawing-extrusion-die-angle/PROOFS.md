# Derivations and verification

Lengths within a calculation have a common unit. The material is incompressible, perfectly plastic and has constant flow stress $\bar Y>0$. Divide stresses and work per unit volume by $\bar Y$. Tension and the magnitude of compressive contact pressure are positive. A draw requires **strictly** positive tensile reserve $1-s$, where $s=\sigma_d/\bar Y$. Equality exhausts the reserve.

## The ideal obstruction

For entry and exit diameters $D>F>0$ put $q=A_f/A_0=(F/D)^2$. The reduction is $r=1-q$. Integrating the ideal work per unit volume gives

$$
s=\varepsilon=\int_{A_f}^{A_0}\frac{dA}{A}=-\log q,\qquad
s=1\iff q=e^{-1}.
$$

Since $ds/dr=1/(1-r)>0$, the limiting reduction is $1-e^{-1}$. For **every** $r>1-e^{-1}$ the required exit force exceeds the available tensile force. In fact their difference is

$$
A_f\bar Y\log(e^{-1}/q)>0.
$$

A rational lower bound on this excess, in units of $A_f\bar Y$, is the lower strain endpoint minus one. Thus each obstructed pass provides its own witness. The `--pass` calculation accepts integer diameters. Any pair of positive rational diameters can first be multiplied by a common denominator.

### Certifying the two sides independently

For even $n\ge40$ write $T_n=\sum_{j=0}^n(-1)^j/j!$. The alternating remainder gives $T_{n+1}<e^{-1}<T_n$, a gap of $1/(n+1)!$. Already at 40 the endpoints lie strictly between

$$
\frac{3678794411714423215955237701614608674458}{10^{40}}
\quad\text{and}\quad
\frac{3678794411714423215955237701614608674459}{10^{40}}.
$$

For the strain, write $1/q=2^k y$ with $1\le y<2$. Compute $k\log 2+\log y$ by applying the following expansion at both 2 and $y$. With $z=(y-1)/(y+1)$,

$$
\log y=2\sum_{j=0}^{n-1}\frac{z^{2j+1}}{2j+1}+R,\qquad
0\le R\le\frac{2z^{2n+1}}{(2n+1)(1-z^2)}.
$$

This follows by integrating the geometric expansion of $1/(1-z^2)$. The last denominator contributes a factor at most $9/8$. Each power and division in [the producer](limits.py) is rounded outwards on the grid $10^{-n}$. Multiplication by $z^2\le1/9$ contracts previous errors. The resulting width tends to zero even after summing $n$ terms. [The checker](verify_limits.py) also verifies containment by an unrounded series evaluated directly on the diameter ratio.

Double $n$ whenever a decision remains open or the strain interval has width at least $10^{-32}$. A rational $q$ cannot equal $e^{-1}$. Indeed, if $e$ were rational then for sufficiently large $m$ both $m!e$ and $m!\sum_{j=0}^m 1/j!$ would be integers, but their difference lies strictly between zero and one by the geometric tail bound. Refinement therefore terminates. Two adjacent exit diameters at entry diameter $10^{40}$ exercise the second iteration.

## Half-angle and redundant work

The angle calculation uses an additive approximation. It keeps the first-order wall contribution in a small-angle description and assigns redundant shear a cost $k\alpha$. For positive $\varepsilon,\mu,k$ and a half-angle in radians,

$$
w(\alpha)=\varepsilon+\frac{\varepsilon\mu}{\alpha}+k\alpha,\qquad
a=\sqrt{\frac{\varepsilon\mu}{k}},\qquad
w(a)=\varepsilon+2ka.
$$

The wall slope at $a$ is $-\varepsilon\mu/a^2=-k$, cancelling the shear slope. The [coefficient check](mechanics.py) establishes the identity

$$
\alpha\big(w(\alpha)-w(a)\big)=k(\alpha-a)^2
$$

for the whole positive domain. It proves uniqueness and strict minimality. A bounded die interval has this interior minimum whenever it contains $a$ strictly. The example $\varepsilon=1/2,\ \mu=1/32,\ k=1$ prescribes strain directly. Its implied area ratio is $e^{-1/2}$. The shallow and steep angles in the [certificate](certificates/mechanics.json) increase the stress by $49/64$ and $9/32$ respectively. Their dominant extra costs are friction and internal shear. The steep case is an extrapolation of the angle law.

For $D/F=9/7$, use $\varepsilon=4\operatorname{atanh}(1/8)$. Summing through the 27th power and bounding the remaining geometric tail yields $u<\varepsilon<v$. On a grid of spacing $10^{-18}$, integer square roots give consecutive endpoints $a_-,a_+$ with
$ka_-^2\le\mu u<\mu v<ka_+^2$. Substituting each endpoint in $\varepsilon+2ka$ bounds the minimum. The lower strain bound alone already rules out both extreme angles.

## Back tension and die pressure

For contact pressure we integrate the [Sachs slab balance](https://doi.org/10.1017/CBO9780511811111.008). This calculation uses the actual pressure along the die. It omits redundant shear. Write $x=A/A_0$, $b=\sigma_b/\bar Y$ with $0\le b<1$, $B=\mu\cot\alpha>0$, and $p=p_n/\bar Y$. The yield relation gives $p=1-s$. Balancing the change in axial force against the axial components of normal and frictional tractions gives

$$
\frac{d(xs)}{dx}=-(1+B)(1-s),\qquad s(1)=b.
$$

Hence $xs'=Bs-(1+B)$ and

$$
s_b(x)=\frac{1+B}{B}(1-x^B)+b x^B,\qquad
p_b(x)=1-s_b(x).
$$

At every station $s_b-s_0=p_0-p_b=b x^B>0$ for $b>0$. A conical wall has surface element proportional to $-dx$ along the pass, so the mean relief is positive too. For $B=1$ the pressure is affine in $x$. The mean is the endpoint average, and the checker independently recovers it from $qs_b(q)-b=(1+B)(1-q)\bar p_b$.

The first point where $s_b=1$ gives

$$
r_{\max}(b)=1-[1+B(1-b)]^{-1/B},\qquad
r'_{\max}(b)=-[1+B(1-b)]^{-1/B-1}<0.
$$

At $B=1$, raising $b$ from 0 to $1/4$ changes the limiting reduction from $1/2$ to $3/7$. For $q=9/16$, $s$ rises from $7/8$ to $65/64$. A negative value of $1-s$ flags failure of the tensile condition. A compressive contact solution cannot continue past that point. Lower pressure can reduce wear, but the balance contains no wear or fracture law.

### Consecutive passes

Set $B=1/2$, so $x^B=F/D$ at the exit and $3-s_{\rm out}=(3-b)F/D$. Carry each exit tension into the next die without a drive between them. Both the diameter ratios and their squares telescope. At constant volume flux $Q$ and material volume $V$, each station has $Av=Q$ and $A\ell=V$. Its pull is $As$ in the chosen units. A pass therefore consumes net power $Q(s_{\rm out}-b)$ and work $V(s_{\rm out}-b)$. Intermediate terms cancel exactly.

For diameters $10,9,8,7$ and initial tension $1/10$, the successive exit stresses are $39/100,17/25,97/100$. Omitting the common area factor $\pi/4$, $Q=200$ gives total power 174 and $V=500$ gives work 435. On each admissible pass, $t=F/D$ satisfies $(3-b)t>2$. Consequently $(3-b)(1-t)>2(1-t)/t>-2\log t$, a check that the net work covers ideal deformation.

## Extrusion

The same slab equation with entry stress $-P$ and free exit gives the common die load $P=(1+B)(q^{-B}-1)/B$. At $B=1/2$ and $q=4/9$ this is $3/2$. Hold $P>0$, the billet diameter $D$ and the die geometry fixed. Set $u=L/D$. The indirect case assumes zero relative sliding at the container, so $P_i=P$ for every $u$.

* Under [constant wall shear](https://www.idc-online.com/technical_references/pdfs/mechanical_engineering/Analysis_of_extrusion.pdf#page=4), divide $\pi DL\tau_c$ by $\pi D^2/4$. This gives $P_d=P+4\tau_c u$. For $\tau_c=\mu_c P$ the slope is $4\mu_c P$.
* If instead the local wall shear is proportional to the local axial pressure, a slice gives $dP_d/du=4\mu_c P_d$. With $P_d(0)=P$ the result is $P_d=P\exp(4\mu_c u)$.

For either assumption, $P_d>P_i$ whenever $\mu_c>0$ and $L>0$, with equality at zero friction or length. In the example $\mu_c=1/12$. For $0\le x=4\mu_c u\le1$ the degree-20 exponential sum has remainder bounded above by $x^{21}/(21!(1-x/22))$. [The independent checker](verify_mechanics.py) evaluates the endpoints in Horner form. The batch uses a coarser bound valid over its full length range.

## The binary32 reversal

Use round-to-nearest with ties to even, including a correctly rounded logarithm. The inputs 17,793 and 10,792 are represented exactly. Round after each operation in $u=D/F$, $v=u^2$, $s=\log v$, $K=1/s$. The first row gives the counterexample. Its two neighbours determine the entire decision boundary.

| Ratio word | Squared ratio | Stress | Safety factor | Sign of $K-1$ |
| --- | --- | --- | --- | --- |
| `3fd3094c` | `402df854` | `3f7fffff` | `3f800001` | positive |
| `3fd3094d` | `402df855` | `3f800000` | `3f800000` | zero |
| `3fd3094e` | `402df857` | `3f800002` | `3f7ffffc` | negative |

The exact strain exceeds one by more than $5/10^9$. Its reciprocal is strictly below one. The first rounded factor exceeds one by $2^{-23}$. The producer divides a rational by the spacing of adjacent representable numbers and rounds the integer quotient using the remainder. Both log endpoints round to the same word. The checker decodes adjacent words independently and tests membership in their midpoint intervals.

Squaring and taking logarithms preserve order here, nearest rounding is monotone and the reciprocal reverses order. The middle ratio word has an odd significand and loses both ties. Thus the rounded factor exceeds one for $D/F\le27660953/2^{24}$, falls below one for $D/F\ge27660955/2^{24}$ and equals one in between. The sign reversal concerns this specified operation order. A different evaluation of the area ratio can give another result.

### Exact comparisons inside a 32-bit lane

The [table producer](batch.py) compares the area ratio with a positive Taylor enclosure for $e$ and uses both binary midpoints directly. [The checker](verify_batch.py) uses the alternating series for $e^{-1}$ and reconstructs rational neighbours by mediant search. The native kernels use the three smaller comparisons below.

| Cut | Left neighbour | Right neighbour | Least interior numerator |
| --- | ---: | ---: | ---: |
| $\sqrt e$ | 16568/10049 | 17793/10792 | 34361 |
| Lower midpoint | 17793/10792 | 19018/11535 | 36811 |
| Upper midpoint | 32493/19708 | 1225/743 | 33718 |

For neighbours $p/q<r/s$, the [cut certificate](certificates/batch.json) checks $rq-ps=1$ and strict enclosure, squaring both sides for the first cut. If $D/F$ lay strictly between them, both $rF-sD$ and $qD-pF$ would be positive integers. But $D=p(rF-sD)+r(qD-pF)\ge p+r>32767$. Hence testing whether $D/F$ exceeds the left neighbour is exact throughout the permitted domain, even at either neighbour.

## Batch format

The headerless file has 30 consecutive columns of 131,071 little-endian unsigned 32-bit words each. It stores nine inputs followed by 21 outputs. A row groups independent experiments. In particular the prescribed rational strain in the angle experiment is independent of the diameter pair used for the ideal and slab calculations.

| Input index | Symbol | Inclusive range | Meaning |
| --- | --- | --- | --- |
| 0, 1 | $D,F$ | $1\le F<D\le32767$ | Entry and exit diameters |
| 2 | $E$ | 1 to 512 | $256\varepsilon$ |
| 3 | $M$ | 1 to 64 | $256\mu$ |
| 4 | $A$ | 1 to 192 | $256\alpha$ |
| 5 | $b$ | 0 to 255 | 256 times normalised back tension |
| 6 | $P$ | 1 to 1024 | 256 times normalised die pressure |
| 7 | $C$ | 0 to 128 | 256 times normalised container shear at the die |
| 8 | $L$ | 0 to 32767 | Billet length in the same units as $D$ |

Use $H=\lfloor(D+F)/2\rfloor$, $U=768(D-F)$, $T=U+bF$, $Y=PD$, $R=4CL$. The slab has $B=1/2$ and the angle calculation has $k=1$.

| Output indices | Values in order |
| --- | --- |
| 0 | Domain membership, required to be 1 |
| 1–4 | $D^2,F^2,D^2-F^2,DF$ |
| 5–8 | $EM,A^2,EA+EM+A^2,\lfloor\sqrt{EM}\rfloor$ |
| 9–12 | $U,bF,T,256D-T$ |
| 13–15 | $Y,Y+R,Y+R+4C$ |
| 16 | Decision bits below |
| 17–18 | $768(D-H)+bH,(768-b)(H-F)$ |
| 19–20 | $S,2S-R$ for the exponential bound |

Divide the work terms in columns 5–7 by $256A$, and the slab, extrusion and split-pass quantities in 9–15 and 17–18 by $256D$. The fourth slab value is signed pressure encoded modulo $2^{32}$. The split gives the intermediate stress and the net specific work in the second segment. For a unit diameter difference $H=F$ and the second segment is an identity. Beyond the tensile limit the balance is only a formal calculation.

For the exponential law $\mu_c=C/P$. Choose the smallest power of two $N\ge1$ such that $S=NY\ge R$. The upper denominator $2S-R$ is positive. With $z=R/S\le1$, the Taylor series and $2\operatorname{atanh}(z/2)\ge z$ give the rational bounds

$$
\left(\frac{S+R}{S}\right)^N\le\exp(R/Y)
\le\left(\frac{2S+R}{2S-R}\right)^N.
$$

Both inequalities are strict for positive $R$. Multiply by $Y/(256D)$ to obtain the pressure interval. Keeping powers in factored form avoids materialising enormous integers. The checker confirms that $S/Y$ is a power of two and that halving it would violate the bound whenever $N>1$.

| Bits | Meaning in ascending order |
| --- | --- |
| 0–3 | Ideal obstruction, rounded factor above one, rounded factor below one, strict sign reversal |
| 4–5 | Negative slope, positive slope |
| 6–8 | Trial work at least one, minimum work at least one, optimum exactly representable in units of 1/256 radian |
| 9–11 | Stress at least one without back tension, stress at least one with back tension, strict pressure relief |
| 12–14 | Positive container loss, loaded draw exactly one, trial angle work exactly one |
| 15–31 | Zero |

The minimum-work test compares $E+2\sqrt{EM}$ with 256. For $E<256$ this reduces to $4EM\ge(256-E)^2$. The native square root takes eight trial bits because $EM\le32768$. Geometry and cut products are below $2^{30}$, work numerators below $2^{18}$ and slab numerators below $2^{25}$. Also $Y<2^{25}$ and $R<2^{24}$, so $S\le\max(Y,2R)<2^{25}$. The kernels test shifts against the right-shifted rise before retaining a larger scale. The vector implementation uses unsigned lane arithmetic, including modular squaring for $256-E$ and the signed reserve encoding.

## Reproduction

The exact checks use Python 3.10 or newer with its standard library, GNU Make and the SHA-256 and byte comparison utilities. The native build targets little-endian x86-64 with AVX2 and AVX-512F, a C11 compiler supporting the flags in the [Makefile](Makefile), and the address and undefined behaviour sanitiser runtimes. No download is needed.

```sh
OMP_NUM_THREADS=1 make check
```

* `make exact` runs the producers, independent checkers and fault tests in isolated, isolated optimised and isolated warnings-as-errors modes. It compares every regenerated certificate and the full manifest byte for byte. `make regenerate` deliberately replaces the published files.
* `make native` creates the table, checks its digest and every row, then tests both builds. `make bench` repeats just the table checks and optimised benchmark. `make clean` removes the build directory.
* For a single ideal pass or a sequence of decreasing diameters, the second example below takes the numerator and denominator of the initial tension before the diameters. An inadmissible schedule exits with status 2. An overloaded ideal pass returns its obstruction.

```sh
python3 -I -B limits.py --pass 17793 10792
python3 -I -B mechanics.py --draft 1 10 10 9 8 7
```

The native driver compares all fields for the full table and misaligned suffixes of every length from 0 to 65. Short inputs end at the allocation boundary. Complemented expected words expose missed stores and guards detect stray writes. The vector loops handle eight or sixteen rows at a time and pass any remaining rows to the scalar loop. A malformed size or invalid input returns 2. An incorrect result returns 1.

[Source and certificate tests](tests.py) require 23 executable source changes and 28 altered certificates to be caught, plus 36 malformed certificates and invalid arguments. [Native tests](native/faults.py) inject 11 changes per implementation in each build and require a diagnostic for the intended implementation and field or validity failure. A failed compilation, crash or sanitiser report fails the suite. Each build also rejects 51 malformed tables. These counts apply to the listed mutations.

The benchmark uses one thread and process CPU time. Each of seven trials rotates the order of the three implementations. A warm-up precedes 32 timed calls over the same full table with the same field strides. File handling, allocation and output comparison are outside the timed region. The driver checks the result of every trial and divides the scalar median by each vector median. A reference run measured 23.189, 6.802 and 3.238 ns per row respectively, giving 3.41× for AVX2 and 7.16× for AVX-512F. Timings depend on the processor and build.
