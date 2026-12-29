# Exact circuit and material laws

Use the $e^{j\omega t}$ convention with $\omega>0$. Write $c=C_m$, $p=C_0$, $L=L_m$, $r=R_m$ and $\ell=C_L$. Each capacitance and $L$ is strictly positive, and $r\geq0$. The assumptions describe one linear mode in coherent units. A real component may have other modes and frequency-dependent loss. The [single-crystal circuit with series loading](https://pmc.ncbi.nlm.nih.gov/articles/PMC3894535/) gives context for this choice of port.

The [coefficient certificates](data/laws.json) follow the twelve headings below. [The polynomial checker](laws.py) expands identities over the integers after clearing denominators. Each key lists the factors of a monomial, with repetition for powers. The key "1" denotes a constant and an empty object denotes zero. On a positive coordinate chart a non-empty expansion whose coefficients all have one strict sign has that sign everywhere on the chart. The domain splits, non-negativity of squares and deductions from these identities are given here.

Use $s=\omega^2$, $S=\omega_s^2$, $P=\omega_p^2$, $t=sLc$ and $x=t-1$. Thus $-1<x<\infty$.

## Lossless impedance

The motional reactance is $X=\omega L-1/(\omega c)=x/(\omega c)$. At $r=0$, adding the shunt admittance gives $Y=j\omega(p-c/x)$ wherever the arm is finite and non-zero. Inverting gives

$$
Z=\frac{jx}{\omega(c-px)}
=\frac{1}{j\omega(p+c)}\,
  \frac{1-\omega^2 Lc}{1-\omega^2 Lpc/(p+c)}.
$$

At low frequency the two capacitances add. Replacing $p+c$ by $p$ in the **prefactor alone** computes the rescaled impedance $\widehat Z=(1+c/p)Z$. This preserves the sign but changes a series cancellation. For $L=c=p=\ell=1$ and $s=3/2$, $\omega\operatorname{Im} Z=1$ cancels the load exactly. The rescaled value is 2.

## Series zero and parallel pole

At $x=0$ the motional arm shorts the terminals. At $x=c/p$ the two admittances cancel. These are distinct because $c,p>0$. In squared frequency,

$$
S=\frac{1}{Lc},\qquad P=\frac{p+c}{Lcp}=S+\frac{1}{Lp}.
$$

Both roots are simple. At $S$ the impedance is zero and the admittance is undefined. At $P$ the admittance is zero and the impedance is undefined.

## Lossless inductive band

Off the pole, multiplication by the positive factor $p(c-px)^2$ reduces the sign of $\omega\operatorname{Im} Z$ to the sign of $y(c-y)$ with $y=px$. This product is negative below zero, positive for $0<y<c$ and negative above $c$. The positive chart sets $c=y+g$ with $g>0$. Consequently

$$
\operatorname{Im} Z>0\quad\Longleftrightarrow\quad S<s<P.
$$

## Effective coupling

The two squared frequencies have the common denominator $Lcp$. Their numerators are $p$ and $p+c$. The gap has numerator $c$, so

$$
k_{\rm eff}^2=\frac{P-S}{P}=\frac{c}{p+c},\qquad
1-k_{\rm eff}^2=\frac{p}{p+c}.
$$

Both quantities are strictly positive.

## Series load cancellation

For a lossless arm the scaled imaginary part with an external series capacitor is

$$
\omega\operatorname{Im}\left(Z+\frac{1}{j\omega\ell}\right)
=\frac{(\ell+p)x-c}{\ell(c-px)}.
$$

The numerator has positive slope. Its unique zero is $x=c/(p+\ell)$, strictly between $0$ and $c/p$. The denominator is positive there. The cancellation point is therefore

$$
W(\ell)=\omega_L^2=S\left(1+\frac{c}{p+\ell}\right),\qquad
\frac{W(\ell)-S}{P-S}=\frac{p}{p+\ell}.
$$

## Monotone pulling and limits

For every increment $u>0$,

$$
W(\ell)-W(\ell+u)=\frac{Scu}{(p+\ell)(p+\ell+u)}>0.
$$

The following bounds give the two limits directly.

$$
0<P-W(\ell)=\frac{Sc\ell}{p(p+\ell)}<\frac{Sc\ell}{p^2},
\qquad
0<W(\ell)-S=\frac{Sc}{p+\ell}<\frac{Sc}{\ell}.
$$

The first upper bound vanishes as $\ell$ tends to zero from above. The second vanishes as $\ell$ grows without bound. Continuity of the positive square root gives the same limits for angular frequency.

## Cleared lossy port

For $r>0$ begin with $Y=j\omega p+1/(r+jX)$. Define

$$
\lambda=s r^2 c^2,\quad D=x^2+\lambda,\quad
H=(c-px)^2+p^2\lambda,\quad B=cx-pD,\quad G=rc^2.
$$

The two port quantities are

$$
Y=\frac{sG-j\omega B}{D},\qquad Z=\frac{G+jB/\omega}{H}.
$$

Multiplying $Y-j\omega p$ by $r+jX$ gives unity. The identity $sG^2+B^2=DH$ then proves $YZ=1$. Both denominators are positive since $\lambda>0$. The four rational outputs are $\operatorname{Re}Y$, $\operatorname{Im}Y/\omega$, $\operatorname{Re}Z$ and $\omega\operatorname{Im}Z$. These formulae also cover the lossless circuit wherever their individual denominators are non-zero.

Set $a=c/p$ and $h=r^2c/L$. Since $\lambda=h(1+x)$, the sign of the reactance equals the sign of

$$
F(x)=B/p=x(a-x)-h(1+x).
$$

## Shunt merit and motional quality

For positive resistance the motional quality factor and the shunt figure of merit satisfy

$$
Q_m=\frac{\omega_s L}{r},\qquad Q_m^2=\frac1h,\qquad
M=\frac{1}{\omega_s p r}=aQ_m,\qquad M^2=\frac{Lc}{p^2r^2}.
$$

Hence $Q_m k_{\rm eff}^2=M/(1+a)$. Writing $M=Q k_{\rm eff}^2$ would require the rescaled convention $Q=(1+a)Q_m$.

The distinction affects a design decision. With $L=c=p=1$ and $r=1/3$, $Q_m k_{\rm eff}^2=3/2$ while $M=3$. At $s=3/2$ the scaled terminal reactance is $1/5>0$. Applying the barrier below to the smaller product would reject a working inductive point.

## Damping barrier

For $-1<x\leq0$ the term $x(a-x)$ is non-positive and $-h(1+x)$ is strictly negative. For $x>0$,

$$
-4F(x)=(2x-a)^2+(4h-a^2)+4hx.
$$

If $M\leq2$, then $a^2\leq4h$ and the last summand is strictly positive. The reactance is therefore strictly negative at **every** positive frequency, including at the merit boundary. Equivalently, $4p^2r^2\geq Lc$ rules out the inductive mode.

## Sharp lossy band criterion

Write $b=a-h$. Then $F=-x^2+bx-h$. If $b\leq0$ this is negative for positive $x$. Otherwise the maximum on $x>0$ occurs at $x=b/2$ because

$$
4F(x)=b^2-4h-(2x-b)^2.
$$

An open band exists precisely when $b>0$ and $b^2>4h$. Equality at a positive vertex gives only tangency. In the open case $s=S(1+b/2)$ witnesses positive reactance. The entire band lies inside $S<s<P$ since $F>0$ requires $x(a-x)>0$.

Equivalently $a>h+2\sqrt h$, or $M>2+\sqrt h$. Substituting $\sqrt h=a/M$ yields $M>1+\sqrt{1+a}$. The implementation uses the rational vertex test. For $L=c=p=1$ and $r=4/9$ one obtains $M=9/4>2$ but $b^2-4h=-959/6561$. This disproves the converse of the simple barrier.

## Static shunt obstruction

At fixed frequency adding shunt capacitance $u>0$ decreases $B$ by exactly $uD$. When $r>0$ and $x>0$, the critical total shunt at this frequency is $cx/D$. At or above it the port ceases to be inductive. For the whole positive frequency axis the sharp condition above gives

$$
p\geq\frac{c}{h+2\sqrt h}\quad\Longrightarrow\quad
\operatorname{Im}Z\leq0\text{ everywhere}.
$$

A larger shunt also reduces $M^2$ and contracts the lossless gap $P-S=1/(Lp)$. Without loss the gap remains positive for every finite shunt.

## Strict constitutive energy

Take a scalar reciprocal constitutive law with compliance $q=s^E>0$, permittivity $e=\varepsilon^T>0$ and signed coefficient $d$. For stress $T$ and field $E$, put $2U=qT^2+2dTE+eE^2$. Completing the square gives

$$
2qU=(qT+dE)^2+(qe-d^2)E^2.
$$

This is positive in every non-zero direction exactly when $qe-d^2>0$. Indeed, the direction $(T,E)=(-d,q)$ gives $2U=q(qe-d^2)$, detecting loss of strict positivity even at equality. Thus the scalar [material coupling](https://eprints.whiterose.ac.uk/id/eprint/92706/1/1.4937135.pdf) obeys $k^2=d^2/(s^E\varepsilon^T)<1$ under strict stability. The proof makes no identification of this material coefficient with the effective coupling of a particular resonator.

## Rounding evidence

The fourth [counterexample](data/counterexamples.json) uses SI values
$L=2623537/2^{24}$, $c=2^{-49}$, $p=2^{-38}$, $r=75$, $\ell=2^{-36}$ and $\omega=60000004$. All seven initial words, including unity, are exact. The two motional terms round to 9,382,500 Ω and 9,382,499 Ω. Their difference is 1 Ω, whereas the exact difference is $93347406971825/62914564194304$ Ω.

[The transcript](quartz.py) rounds each arithmetic operation separately to nearest, breaking ties towards the even significand. It computes the branch conductance and susceptance, adds the shunt and inverts the resulting admittance. The verifier checks every word using the two adjacent midpoints and obtains the exact sign independently by dividing the motional impedance by $1+j\omega p(r+jX)$. All words here are finite normal values. The result concerns this evaluation order. It makes no claim about fused or rearranged computations.
