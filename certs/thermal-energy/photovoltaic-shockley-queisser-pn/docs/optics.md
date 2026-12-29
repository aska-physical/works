# Spectral losses, tandem connections and partial shading

## How much energy can a single gap retain?

The example uses eight synthetic photon bins. Energies are in eV and the flux
column gives $f_i=q\Phi_i$ in mA/cm². With these units $E_i f_i$ is incident
power density in mW/cm². Each absorbed photon supplies one electron–hole pair.
The calculation stops before radiative recombination and voltage losses.
The [distinction between ultimate and detailed-balance efficiency](https://doi.org/10.1002/wene.430)
matters when comparing this ceiling with an electrical measurement.

| Energy | 3/5 | 4/5 | 11/10 | 7/5 | 17/10 | 2 | 5/2 | 3 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Charge flux | 5 | 15/2 | 12 | 8 | 8 | 6 | 4 | 2 |

**Power partition.** A photon below the gap $g$ passes through. An absorbed
photon leaves $g$ for extraction and releases $E_i-g$ as heat. Adding the two
cases gives

$$
P_{\rm in}=\sum_i E_i f_i =
\underbrace{\sum_{E_i<g} E_i f_i}_{\rm transmitted}
+ \underbrace{\sum_{E_i\ge g} (E_i-g) f_i}_{\rm thermalised}
+ \underbrace{g \sum_{E_i\ge g} f_i}_{\rm useful}.
$$

The [Shockley–Queisser](https://doi.org/10.1063/1.1736034) ultimate
efficiency for this discrete spectrum is
$\eta_{\rm ult}(g)=g\sum_{E_i\ge g}f_i/P_{\rm in}$.
All three terms are non-negative for $g\ge0$. The useful share is at most one
and reaches one precisely when every occupied bin lies at the gap. For
example, a single 2 eV bin with charge flux 6 at a 2 eV gap retains all 12
units of incident power. Two distinct occupied energies guarantee a strict
inequality for every gap.

**Limits.** For any finite spectrum with positive energies and fluxes,
$P_{\rm in}>0$. Below the first bin the useful share is exactly
$g\sum_i f_i/P_{\rm in}$, so it tends to zero with the gap. It vanishes
identically above the last bin. Here the initial slope is 7/10 per eV and
the last occupied energy is 3 eV.

**Maximum.** Between an occupied energy and the next, excluding the lower
endpoint and including the upper, the absorbed flux is constant. The useful
power therefore increases linearly to the upper endpoint. This also holds
from zero to the first bin. Checking every occupied energy proves the global
maximum. At **11/10 eV** the partition is $75=9+22+44$, giving the unique
peak efficiency **44/75**. The verifier removes bins in increasing energy
order, after checking each endpoint. It obtains the heat by energy balance.

## What does current matching recover?

The top cell absorbs energies at or above its gap. The bottom cell receives
only the remaining photons at or above its own lower gap. The sum of the
two current limits therefore equals the charge flux above or at the bottom
gap. As a simple approximation each subcell can deliver any current from zero
to its limit at a fixed positive voltage. We set the numerical voltage in V
to the gap in eV less 2/5. A full [tandem analysis](https://www.osti.gov/biblio/1413633)
would allow both voltages to vary with operating current.

**Series current.** Both subcells must supply the same current. Their feasible
intervals intersect in $[0,\min(J_t,J_b)]$. Power rises with slope $V_t+V_b$,
so $J_*=\min(J_t,J_b)$ is the maximiser and $P_2=(V_t+V_b)J_*$.

**Mismatch and independent extraction.** The stack-voltage measure
$M=(V_t+V_b)|J_t-J_b|$ values the entire current difference at the full
stack voltage. It is the shortfall from a hypothetical stack in which both
cells could supply the larger current. Four terminals instead yield
$P_4=V_tJ_t+V_bJ_b$. Only the cell with surplus current can contribute extra
power, giving

$$
P_4-P_2=V_t(J_t-J_*)+V_b(J_b-J_*).
$$

When the currents differ, the gain is positive and strictly smaller than
$M$. At a match both vanish. All 28 ordered high-gap and low-gap choices are
checked. These three use a bottom gap of 11/10 eV.

| Top gap (eV) | Top current | Bottom current | $P_2$ | $P_4$ | $M$ | Gain |
| --- | --- | --- | --- | --- | --- | --- |
| 7/5 | 28 | 12 | 102/5 | 182/5 | 136/5 | 16 |
| 17/10 | 20 | 20 | 40 | 40 | 0 | 0 |
| 2 | 12 | 28 | 138/5 | 194/5 | 184/5 | 56/5 |

## When does a bypass diode help?

**Reverse dissipation.** Consider $N$ equal-area cells with imposed string
current density $J>0$. The $N-1$ illuminated cells each supply voltage $V_L$.
Over the tested range the shaded cell follows the linear law
$V_0=R(J_s-J)/1000$, with $R$ in Ω cm² and shaded short-circuit density
$J_s$ in mA/cm². The factor 1000 converts milliamperes to amperes.
The cell absorbs electrical power $-JV_0>0$ precisely when $J>J_s$.
At $J<J_s$ it still contributes power. The calculation quantifies the
electrical input to a [possible hot spot](https://www.osti.gov/biblio/1545000).
Temperature and breakdown depend on local material and cooling conditions.

**Conduction and recovery.** Place a constant-drop diode across the shaded
cell alone. Its drop $D>0$ bounds the cell voltage below by $-D$.
With diode current $J_d\ge0$ and cell current $J_c=J-J_d$, the conditions
$V=R(J_s-J_c)/1000$ and $J_d(V+D)=0$ give

$$
J_c=\min(J,J_s+1000D/R),\qquad V=\max(V_0,-D).
$$

Subtracting the unprotected string power $J[(N-1)V_L+V_0]$ from the protected
power $J[(N-1)V_L+V]$ gives $J\max(0,-V_0-D)$. Positive recovery thus requires
$D<-V_0$, equivalently $J>J_s+1000D/R$. At equality the bypass current is zero.

For $N=36$, $V_L=1/2$, $R=200$, $J_s=10$ and $D=2/5$, the threshold is 12
mA/cm². At 8 mA/cm² the shaded cell still supplies 2/5 V. At 30 mA/cm² the
unprotected voltage is −4 V and the cell absorbs 120 mW/cm². With the
diode, the cell carries 12 mA/cm² and the diode carries 18 mA/cm². Together
they dissipate $24/5+36/5=12$ mW/cm². String output rises from 405 to 513
mW per cm² of **one cell**, recovering 108. Dividing by 36 gives the gain
per unit total cell area.
