# Exact thermoelectric bounds

## Assumptions and method

Let $t=T_c>0$, $h=T_h>t$, $d=h-t$ and $\bar T=(t+h)/2$.
Take $S,R,K>0$ and orient the leads so that a positive drive current cools
by the Peltier effect. Temperatures are absolute. The junctions are ideal,
transport coefficients are constant, each end receives half the Joule
heat and there are no additional thermal paths or contact losses. These
are steady-state device equations. They do not describe transients or the
temperature dependence of a real module.

For background on these assumptions see the [constant-property generator
analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC4500231/) and the
[heat balance for a thermoelectric cooler](https://pmc.ncbi.nlm.nih.gov/articles/PMC12195178/).

Define $Z=S^2/(RK)$ in inverse kelvin and $m=\sqrt{1+Z\bar T}>1$.
The identities below apply to the positive real root. The tables choose
$m=p/q$ and check its square and sign directly. No square root needs to
be approximated.

[The algebra checker](identities.py) clears denominators and expands each
difference in a polynomial ring over the integers. A zero coefficient for
every monomial proves the identity. The inequalities follow from the signs
and equality conditions given below. The [table verifier](verify.py)
checks individual examples by substitution into the physical equations.
It does not import the generator.

## Peltier cooling

### Energy balance

For positive drive current $I$, the cold junction absorbs heat $Q_c$ and
the hot junction rejects heat $Q_h$, with a negative value reversing the
indicated direction. Write $W$ for the electrical input power.

$$
Q_c=StI-\tfrac12 RI^2-Kd,\qquad
Q_h=ShI+\tfrac12 RI^2-Kd,\qquad
Q_h-Q_c=I(Sd+RI)=W>0.
$$

### Peak cooling and limiting span

Completing the square gives

$$
2R Q_c=S^2 t^2-2RKd-(RI-St)^2.
$$

The unique maximum is at $I_{\max}=St/R$, with
$Q_{c,\max}=S^2t^2/(2R)-Kd=K(d_{\max}-d)$.
Thus **at fixed cold temperature** the zero-load limit is
$d_{\max}=Zt^2/2$. At equality only the peak current breaks even.
For $d>d_{\max}$ every current leads to net heating. If the hot
temperature is held fixed instead, $t=h-d$ must be substituted before
solving for the limiting span.

### Joule heating above the optimum

Put $e=RI-St$ and increase the current by $j/R$, with $j>0$. The fall
in $2R Q_c$ is $j(2e+j)>0$ whenever $e\ge0$. If
$D=S^2t^2-2RKd\ge0$, the zeros are

$$
I_\pm=\frac{St\pm\sqrt D}{R},\qquad
2Q_c=R(I-I_-)(I_+-I).
$$

Above the upper zero $I_{\rm zero}=I_+$ the cold junction gains heat.
Below the lower zero conduction also dominates. To construct examples
with rational roots the generator chooses $0\le v<1/(m+1)$, then sets

$$
a=(m^2-1)v^2,\quad h/t=m(1-a)/(1+a),\quad
u=2mv/(1+a).
$$

This gives $(h/t)^2+(m^2-1)u^2=m^2$, hence $D=(St u)^2$ and
$I_\pm=I_{\max}(1\pm u)$.

### Maximum coefficient of performance

Use the signed ratio $C=Q_c/W$ to retain failed cooling points.
Only $C>0$ represents useful refrigeration. Let
$x=RI/S$, $I_*=Sd/[R(m-1)]$ and $C_*=(mt-h)/[d(m+1)]$.
Substituting $Z(t+h)=2(m^2-1)$ gives

$$
2x(d+x)d(m^2-1)(C_*-C)=(t+h)((m-1)x-d)^2.
$$

The multiplier is positive. Equality requires $I=I_*$.
Furthermore $(mt-h)(mt+h)=(t+h)(d_{\max}-d)$, so the best ratio is
positive exactly when the span is feasible for positive cooling.

## Seebeck generation

### Energy balance

Let $\ell=R_L/R>0$. In generation mode current flows in the opposite
direction with magnitude $I=Sd/[R(1+\ell)]$. The hot junction absorbs
$Q_h=ShI-RI^2/2+Kd$ and the cold junction rejects
$Q_c=StI+RI^2/2+Kd$. Thus

$$
Q_h-Q_c=I(Sd-RI)=I^2R_L=P>0.
$$

### Maximum power transfer

Substitution of the load current gives

$$
P=\frac{(Sd)^2}{R}\frac{\ell}{(1+\ell)^2},\qquad
\frac{P_{\max}-P}{P_{\max}}=\frac{(\ell-1)^2}{(1+\ell)^2},
\qquad P_{\max}=\frac{(Sd)^2}{4R}.
$$

The power gap vanishes only at the matched load $R_L=R$.

### Maximum conversion efficiency

Dividing $Q_h$ by $Kd$ and multiplying by $(1+\ell)^2$ yields

$$
B(\ell)=(1+\ell)^2+Z(h(1+\ell)-d/2)
=\ell^2+(2+Zh)\ell+m^2>0.
$$

Consequently $\eta(\ell)=P/Q_h=Zd\ell/B(\ell)$. Since
$B(\ell)-\ell(2m+2+Zh)=(\ell-m)^2$,

$$
\eta_{\max}=\frac{Zd}{2m+2+Zh},\qquad
\eta_{\max}-\eta(\ell)=\eta_{\max}\frac{(\ell-m)^2}{B(\ell)}.
$$

The unique optimal ratio is $m>1$, so matching for power sacrifices
efficiency. Eliminating $Z$ gives $\eta_{\max}=d(m-1)/(mh+t)$.

### Strict Carnot ceiling

With $\eta_C=1-t/h$, the gap has an explicitly positive numerator.

$$
\eta_{\max}=\eta_C\frac{m-1}{m+t/h},\qquad
\eta_C-\eta_{\max}=\frac{d(h+t)}{h(mh+t)}>0.
$$

This holds for every finite positive $Z\bar T$, including values with
irrational $m$. The limiting case $Z=0$ has zero output and efficiency.

## Material and geometry limits

### Optimum p-type and n-type leg ratio

Let $g_i=A_i/L_i>0$, with positive resistivity $\rho_i$ and thermal
conductivity $\kappa_i$ for each leg. Conductances add in parallel and
resistances in series. Write $p=\kappa_p g_p$, $n=\kappa_n g_n$,
$a=\sqrt{\kappa_p\rho_p}$ and $b=\sqrt{\kappa_n\rho_n}$. Then

$$
KR=(p+n)(a^2/p+b^2/n),\qquad
KR-(a+b)^2=\frac{(an-bp)^2}{pn}.
$$

The minimum is $(\sqrt{\kappa_p\rho_p}+\sqrt{\kappa_n\rho_n})^2$.
The square vanishes only when

$$
\frac{A_p/L_p}{A_n/L_n}=\sqrt{\frac{\rho_p\kappa_n}{\rho_n\kappa_p}}.
$$

The ratio is unique, though an overall scale remains free. For fixed,
non-zero couple thermopower $S_p-S_n$, every other ratio strictly reduces
$Z=(S_p-S_n)^2/(KR)$. The examples choose rational $a,b$ first.
The verifier checks the square of the cross term in the minimum and
requires its positive sign.

### Wiedemann–Franz obstruction

Assume $\kappa_e=L_0\sigma T$ with $L_0,\sigma,T>0$ and a lattice
contribution $\kappa_L\ge0$. For a uniform leg,

$$
ZT=\frac{S^2\sigma T}{\kappa_e+\kappa_L}
=\frac{S^2}{L_0(1+\kappa_L/\kappa_e)},\qquad
\frac{S^2}{L_0}-ZT=\frac{S^2\kappa_L}{L_0(\kappa_e+\kappa_L)}.
$$

The gap is strict for non-zero $S$ and positive $\kappa_L$. At zero
lattice conductivity the electronic bound is attained. Even then,
$S^2<L_0$ rules out $ZT\ge1$ regardless of electrical conductivity.
The examples take $L_0=244/10^{10}$ V²/K² as an exact input to the
assumed law. The law need not hold with that value in all materials.

## One binary32 counterexample

The [record](certificates/binary32.json) uses an optimal current of 10 A,
$t=300$ K and $h=360$ K. The span exceeds $d_{\max}$ by exactly
$10/1747671$ K. The peak cooling power is therefore negative.

The chosen order is `((S × t) × I − ((I × I) × R) / 2) − K × (h − t)`.
Round after every operation, with no contraction or reassociation.
All inputs and all rounded intermediates here are positive normal
binary32 values. The first product lies exactly halfway between two
neighbours and rounds upwards to the even significand. Just before
the final subtraction the two words are `429600fa` and `429600f9` in
hexadecimal. Their difference is one unit in the last place, giving
$+1/131072$ W instead of $-15/2097152$ W.

The encoder uses integer division with remainder. Independently, the
verifier decodes each candidate word and its two neighbours and checks
the unrounded rational against the two midpoints. An odd significand
excludes both endpoints. The sign reversal concerns this evaluation
order and these inputs.

## Running the checks

The complete run needs Python 3.10 or later, a compatible build utility
and SHA-256 checker, and an x86-64 system with AVX2 and AVX-512F enabled.
The C11 compiler must support the corresponding intrinsics, CPU feature
checks, address sanitisation and undefined behaviour sanitisation. A
Linux installation with GCC, GNU Make, coreutils and diffutils suffices
when the sanitiser runtimes are installed. No network access is needed.

```sh
OMP_NUM_THREADS=1 make check
```

The default target runs the generator and verifier in three isolated
modes, with bytecode disabled throughout. It repeats with optimisation
and with warnings treated as errors. It also checks that all three
generations of the native reference table are byte-identical.

On a system without the vector extensions, run `make proofs mutations`
for the portable checks. The full run fails if the required paths cannot
be exercised. See the [integer ranges and timing protocol](native/README.md)
for the native contract.

Use `make regenerate` to replace the four certificate tables and
`SHA256SUMS` after deliberate changes. Ordinary verification leaves
these files untouched. Use `make clean` to remove native build products.
