# Derivations and verification

The examples use constant properties and a steady translating heat source. The welding calculations use metres, seconds, watts and kelvin for temperature differences. Temperatures may be given in degrees Celsius. The powder-bed examples use millimetres, seconds and watts. All energies, lengths, speeds, transport coefficients and limits are positive. Efficiencies lie in $(0,1]$. A crossing requires $T_c>T_0$, and the full 800 to 500 °C interval requires $T_0<500$ °C.

[Symbolic verification](identities.py) expands products into maps from integer exponent vectors to rational coefficients. Negative exponents allow division by non-zero monomials. The checker subtracts both sides of each identity and requires an empty coefficient map. Strict sign checks use positive coefficients on positive variables. [Numerical verification](verify.py) checks the separate worked examples, including units, input values, strict signs and reduced fraction strings.

## Bounding π

The exponential cancels on the trailing axis. The factor π remains irrational. The welding records store $\pi (T-T_0)$, $\pi r$, $\pi t$ or $R/\pi$ as appropriate. These quantities are rational for the given inputs.

For $d>1$, define $S_m(d)=\sum_{j=0}^{m-1}(-1)^j/((2j+1)d^{2j+1})$. The alternating series bounds $\arctan(1/d)$ between each even partial sum and its odd successor. With $a=\arctan(1/5)$ and $b=\arctan(1/239)$, the double-angle formula gives $\tan(2a)=5/12$ and $\tan(4a)=120/119$. Both doublings stay below $\pi/2$. Thus $0<4a-b<\pi/2$, and its tangent is one. Consequently $\pi=16a-4b$.

Taking the lower bound on the positive term and the upper bound on the subtracted term gives $16S_{16}(5)-4S_5(239)$. Reversing the choices gives $16S_{17}(5)-4S_4(239)$. Exact comparison of the two sums proves

$$
\frac{103993}{33102} <
\frac{3141592653589793238}{10^{18}} <
\pi <
\frac{3141592653589793239}{10^{18}} <
\frac{104348}{33215} <
\frac{355}{113}.
$$

The oracle uses the inner interval. The native paths use the outer interval with smaller integers. Each decision bit varies monotonically with the coefficient, so agreement at both ends suffices. Any ambiguity fails verification. The separate rational calculation uses $\pi_\ast=355/113$. In the second schedule $t_{8/5}=5$ s with $\pi_\ast$. The actual time is $5\pi_\ast/\pi>5$ s. This is the only changed bit between the two coefficient choices in the batch.

## Trailing isotherms and cooling

Write $Q=\eta P$ for net power, $H=Q/v$ for net heat per unit length and $B=2\pi k$. For a point source on a semi-infinite body the [three-dimensional temperature field](https://escholarship.org/content/qt8sx939v4/qt8sx939v4.pdf#page=46) is

$$
T-T_0=\frac{Q}{Br}\exp\left(-\frac{v(r+\xi)}{2\alpha}\right).
$$

On the trailing centreline $\xi=-r$ with $r>0$. The exponential is exactly one for any positive diffusivity $\alpha$. Hence $r(T-T_0)=Q/B$. The trailing distance for a specified rise $\Delta=T_c-T_0$ is $r_c=Q/(B\Delta)$. This gives the trailing intersection of an isotherm. The source point is singular, and the same cancellation does not apply away from the axis.

A fixed point on the track is $r=vt$ behind the source at time $t>0$ after passage. Differentiation at that point gives the Adams–Rosenthal centreline law

$$
T-T_0=\frac{H}{Bt},\qquad
t_c=\frac{H}{B\Delta},\qquad
R_3=-\frac{dT}{dt}\bigg|_{t_c}
=\frac{H}{Bt_c^2}=\frac{B\Delta^2}{H}.
$$

Subtracting the earlier crossing time from the later one gives

$$
t_{8/5}=\frac{300H}{B(800-T_0)(500-T_0)}.
$$

The time window includes both endpoints. For the three preheats 50, 200 and 350 °C the values of $\pi t_{8/5}$ in seconds are $160/21$, $100/7$ and $800/21$. They put the three durations below, inside and above the illustrative 3 to 8 s window.

## Preheat and the cooling limit

Let the new rise be $x>0$ after increasing the preheat by $u>0$. The rate ratio is $x^2/(x+u)^2$. The decrease is $Bu(2x+u)/H>0$. With a supplied critical rate $R_{\rm mart}>0$, define $H_{\rm crit}=B\Delta^2/R_{\rm mart}$. Then

$$
R_3-R_{\rm mart}=\frac{R_{\rm mart}}{H}(H_{\rm crit}-H).
$$

This proves that the limit is exceeded exactly when $H<H_{\rm crit}$. The sign is a screening result under a specified transformation criterion. Actual phase fractions depend on composition and the thermal cycle. [Hydrogen cracking in steels](https://www.twi-global.com/technical-knowledge/job-knowledge/defects-hydrogen-cracks-in-steels-prevention-and-best-practice-046) also requires a susceptible structure, hydrogen and tensile stress.

## Comparing plate thicknesses

For thickness $h$ and volumetric heat capacity $C_v=\rho c$, take the [thin-sheet and thick-plate cooling laws](https://s3.us-east-1.amazonaws.com/WJ-www.aws.org/supplement/WJ_2003_01_s10.pdf#page=6) as the two limiting descriptions. Their ratio eliminates π completely.

$$
R_2=\frac{B C_v h^2\Delta^3}{H^2},\qquad
\frac{R_2}{R_3}=\tau^2=\frac{h^2 C_v\Delta}{H},\qquad
h_{\rm crit}^2=\frac{H}{C_v\Delta}.
$$

The rates coincide at $\tau=1$. With $H=600000$ J/m, $C_v=4000000$ J/(m³ K) and $\Delta=375$ K, the crossover thickness is exactly 20 mm. At 2 mm the thick-plate law gives a rate 100 times the sheet value. The two answers straddle 35 K/s. The equality of the limiting formulae gives no universal transition rule for a finite plate. Boundary conditions and heat losses can affect the applicable regime.

## Powder-bed process window

Use $h$ here for hatch spacing, $t$ for layer thickness and $v$ for scan speed. For melt-pool width $W$ and depth $D$, the three lack-of-fusion flags are

$$
P<E_{\rm LoF}vht,\qquad W<h,\qquad D<t.
$$

The first follows by clearing the denominator in $E_v=P/(vht)$. The other two check simple geometric shortfalls. Curved tracks can still leave gaps even when both projections overlap.

One [normalised enthalpy convention](https://pmc.ncbi.nlm.nih.gov/articles/PMC8897468/) uses $N=AP/(h_s\sqrt{\pi\alpha v r_b^3})$ with absorptivity $A$, volumetric melting enthalpy $h_s$, thermal diffusivity $\alpha$ and beam radius $r_b$. Fix the material, optical convention and beam size. The examples supply a positive rational calibration $C$ in $N^2=CP^2/v$. They do not infer an exact calibration from measured properties. The keyhole flag $N>K$ is equivalent to $CP^2>K^2 v$ for positive inputs. The native format absorbs $\sqrt{C}$ into the supplied threshold. A positive flag identifies a risk regime. Dynamics of a depression and the fate of bubbles require further information.

The four independent Boolean tests partition the input domain into disjoint decision words. At $h=0.1$ mm, $t=0.05$ mm, $C=9$, $E_{\rm LoF}=100$ J/mm³ and $K=30$, the energy and enthalpy tests reduce to $2P<v$ and $P^2>100v$. Four power and speed combinations realise all four possibilities. Combining these with two widths and two depths realises all sixteen words.

## Equal VED counterexample

Under $(P,v)\mapsto(sP,sv)$ for $s>0$, both $P/v$ and VED are invariant. The square $N^2$ scales by $s$, hence $N$ scales by $\sqrt{s}$. With $s=2$ the worked pair satisfies $900<36^2<1800$. That crossing alone disproves the sufficiency of VED for the specified process window.

Two additional assumptions make the geometry and local cooling comparison reproducible.

* Take $2D/W=(N/\Phi)^2$ with $\Phi=30$ and width 120 µm. This illustrative [track shape relation](https://www.nature.com/articles/s43246-025-00862-8) uses a shape factor in the same convention as $N$. It gives depths 60 and 120 µm. The shape factor and the keyhole threshold have separate roles.
* Take a translating thermal profile at the interface with fixed projected gradient $G=1000$ K/mm along the scan. The chain rule gives a cooling magnitude $Gv$, consistent with the [gradient and solidification velocity formulation](https://pmc.ncbi.nlm.nih.gov/articles/PMC9572416/). The two rates are 400,000 and 800,000 K/s. In the trailing point-source solution the gradient at a fixed temperature changes with power and $R_3$ remains invariant at fixed $H,k,\Delta$.

The extra assumptions supply quantities that VED leaves undetermined. Neither relation claims to predict every track under simultaneous scaling.

## Exact binary32 witnesses

[Rounding checks](rounding.py) cover positive normal values well inside the exponent limits. Conversion and every indicated arithmetic operation round individually to nearest with ties to even. The encoder divides by the spacing in the current binade and compares twice the remainder with the divisor. An independent test reconstructs each stored word and its two neighbours as fractions. The input to each rounding step must lie between the exact midpoints, with ties allowed only for an even low bit.

The 2 mm wall has $\tau^2=2828/50375$. Its exact rate with $\pi_\ast$ is $401454724048/11470135625$ K/s. Subtracting 35 after clearing the denominator leaves $-22827$. Replacing $\pi_\ast$ with π only lowers the rate. Stepwise binary32 arithmetic instead gives `420c0002`, or $35+1/131072$ K/s, above `420c0000`. Rounding π directly produces `40490fdb`, one word below the rounded surrogate. The second trace checks both ends of the π enclosure against that same rounding cell. Both traces finish at `420c0002`.

The powder example uses 368 W, 1583 mm/s, 123 µm hatch and 30 µm layer. The exact VED is $36800000/584127$ J/mm³. The cleared difference from 63 is $-1$. Binary32 gives `427c0000`, equal to 63. The strict low-energy flag is lost. Different evaluation orders may round differently.

## Reproduction

Run from the repository root. The exact checks need Python 3.10 or later with its standard library, GNU Make and `sha256sum`. Full verification also needs x86-64 with AVX2 and AVX-512F enabled, a C11 compiler with the intrinsics and flags in [the native build](native/Makefile), and the address and undefined behaviour sanitiser runtimes.

```sh
OMP_NUM_THREADS=1 make check
```

The build sets the thread count to one. The `exact` target runs generation, verification, domain tests, the schedule oracle, mutation tests and manifest comparison in each of these modes.

```text
python3 -I -B
python3 -I -O -B
python3 -I -B -W error
```

The native stage builds optimised and sanitised binaries. Both must run all three paths. A missing instruction set ends the full check with a diagnostic. The [kernel notes](native/README.md) describe coverage, bounds and timing.

Python source mutations must produce complete changed certificates before the unmodified checker rejects them. Field mutations change one leaf at a time. Native mutants must compile and fail on the intended path. A crash, a compilation error or a surviving change fails the suite. The reported kill fraction applies only to the specified edits.

`make check` leaves the committed inputs untouched. After a deliberate source or data change, `make regenerate` rewrites the certificates and `SHA256SUMS`. Review the changes before running the checks again. `make clean` removes native build products.
