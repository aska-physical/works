# From current balance to metal loss

The examples use positive magnitudes for partial currents. Potentials within
one calculation share a reference electrode. Charges are in coulombs unless
a capacity is given in ampere-hours. Areas are exposed, electrochemically
active areas. All examples assume steady conditions.

## Tafel branches and mixed potential

Let $i_{0,a}, i_{0,c}$ be the two positive exchange current densities.
For positive rational factors $E_a,E_c$, the two branches satisfy

$$
i_a=i_{0,a}E_a,\qquad i_c E_c=i_{0,c}.
$$

For example, factors $17/3$ and $5/13$ with exchange densities $1/1000$
and $1/4000$ A/m² give $17/3000$ and $13/20000$ A/m² respectively.
These are supplied factors. The method makes no assumption that an
exponential at an arbitrary rational voltage is rational.

For the [diagram](evans.svg), take
$E_j=10^{(E-E_{0,j})/\beta_j}$ with positive slope magnitudes.
The anodic equilibrium potential and slope are −480 mV and 60 mV per
decade. The cathodic values are −120 mV and 120 mV per decade.
The samples use whole decades, so the factors are exact. The Tafel
branches here are idealised extrapolations.

| Potential (mV) | $E_a$ | $E_c$ | $A_a i_a$ (µA) | $A_c i_c$ (µA) |
| ---: | ---: | ---: | ---: | ---: |
| −480 | 1 | 1/1,000 | 1/10 | 100 |
| −360 | 100 | 1/100 | 10 | 10 |
| −240 | 10,000 | 1/10 | 1,000 | 1 |

The total anodic current increases strictly with potential, while the
cathodic magnitude decreases strictly. Their difference is therefore
strictly increasing. Its zero at −360 mV is unique. With no external
current, charge conservation gives

$$
I_{\rm corr}=A_a i_a=A_c i_c.
$$

Equating **densities** would miss the crossing. With areas of 1 and 4 cm²,
the respective densities are $1/10$ and $1/40$ A/m². On the anodic area
basis, $i_{\rm corr}=I_{\rm corr}/A_a=1/10$ A/m². Scaling the cathodic
branch to that same area supplies the [Stern–Geary tangent](stern.md).

## Faraday mass loss and penetration

At unit current efficiency each mole of dissolved metal carries $nF$
coulombs. The [SI defining constants](https://www.bipm.org/en/measurement-units/si-defining-constants)
give $F=eN_A=96485.3321233100184$ C/mol exactly. For molar mass $M$ in
kg/mol and density $\rho$ in kg/m³, division by the mass per unit depth
gives

$$
\dot m=\frac{I_{\rm corr}M}{nF},\qquad
\mathrm{CR}=\frac{\dot m}{\rho A_a}
=\frac{i_{\rm corr}M}{nF\rho}.
$$

The [mass and depth record](../certificates/evans.json) uses a divalent
metal with $M=0.055845$ kg/mol and $\rho=7870$ kg/m³. The checker
multiplies the reported loss by $nF$ to recover $I_{\rm corr}M$, then
recovers the same mass loss from volume and density. Uniform thinning
assumes that the loss is spread over the full anode.

## A small anode on a diffusion plateau

In this separate regime, diffusion fixes $i_c=i_L$ throughout the exposed
cathode. With no other source or sink of current and $A_a>0$,

$$
A_a i_a=A_c i_L\quad\Longrightarrow\quad
i_a=i_L\frac{A_c}{A_a}.
$$

For the same material, the ratio of penetration rates to the equal-area
case is therefore $r=A_c/A_a$. The time to remove a given thickness $h$
is $h/\mathrm{CR}$ and scales as $1/r$. At $i_L=1/10$ A/m² the
[galvanic record](../certificates/galvanic.json) gives the following results.

| Anode (cm²) | Cathode (cm²) | Anodic density (A/m²) | Relative time to lose 1 mm |
| ---: | ---: | ---: | ---: |
| 1 | 1 | 1/10 | 1 |
| 1 | 100 | 10 | 1/100 |
| 100 | 1 | 1/1,000 | 100 |
| 3 | 7 | 7/30 | 3/7 |

The second row disproves a local anodic cap of $i_L$. Reversing the first
unequal pair reduces the rate by a factor of 10,000. The favourable area
ratio alone cannot establish safety. Potential shifts, current crowding,
solution resistance and changes in transport can invalidate the plateau
assumption. See the [discussion of galvanic area effects](https://ampp.org/technical-research/impact/corrosion-basics/group-1/galvanic-corrosion).

## Passive window and breakdown

Under the chosen threshold rule, both margins $E_{\rm corr}-E_{\rm pp}$
and $E_{\rm pit}-E_{\rm corr}$ must be positive. This is equivalent to
$E_{\rm pp}<E_{\rm corr}<E_{\rm pit}$. Equality at the lower end fails
the passivation test. Equality at the upper end trips the pitting test.
An inverted interval admits no passive point.

* **Chloride shift.** Hold $E_{\rm corr}$ at 100 mV and $E_{\rm pp}$
  at −200 mV. Lowering the assumed pitting potential from 300 to 101,
  100 and 75 mV changes the margin from 200 to 1, 0 and −25 mV.
  The final two cases fail the test despite meeting the lower bound.
* **Earlier transpassive onset.** An independent upper limit
  $E_{\rm trans}$ can intervene while the pitting margin is positive.
  At 100 mV with a 300 mV pitting potential and 100 mV transpassive
  threshold, the first upper limit has already been reached. The scalar
  rational function reports whichever upper threshold comes first and
  gives pitting priority on a tie. The native three-potential interface
  tests only the pitting limit.

The [threshold sweep](../certificates/passivation.json) takes these shifts
as inputs. It does not infer them from chloride concentration or predict
whether a pit will grow. The [overview of localised corrosion](https://ampp.org/technical-research/what-is-corrosion/forms-of-corrosion)
describes the role of the environment.

## Sacrificial anode budget and hydrogen risk

Take $C_{\rm eff}$ in Ah/kg after electrochemical efficiency, with a separate
usable mass fraction $0<u\le1$. At constant demand $I_{\rm prot}>0$ the
available charge is $m C_{\rm eff}u$. Comparing it with the required
charge gives two equivalent criteria,

$$
m\ge m_{\rm req}=\frac{I_{\rm prot}t_{\rm design}}{C_{\rm eff}u},
\qquad
t_{\rm life}=\frac{m C_{\rm eff}u}{I_{\rm prot}}\ge t_{\rm design}.
$$

The [budget](../certificates/protection.json) requires 43,800 Ah.
With $C_{\rm eff}=2000$ Ah/kg and $u=4/5$, each installed kilogram
provides 1,600 Ah. The minimum is $219/8$ kg.

* Sizing against nominal capacity alone gives $219/10$ kg. At 0.5 A
  that lasts 70,080 hours, a shortfall of 17,520 hours.
* A 28 kg anode supplies 89,600 hours, yet the protected surface could
  still be too negative. On a signed potential scale the example trips
  the overprotection flag at −1,101 mV against an assumed hydrogen
  threshold of −1,100 mV. Equality is recorded separately. Increasing
  cathodic polarisation means decreasing signed potential.

These thresholds serve only to illustrate the inequality. The charge
budget cannot establish current delivery or potential distribution.
[Hydrogen embrittlement](https://www.ampp.org/technical-research/impact/corrosion-basics/group-3/hydrogen-embrittlement)
also depends on hydrogen uptake, material susceptibility and stress.
The flag identifies a risk for review.
