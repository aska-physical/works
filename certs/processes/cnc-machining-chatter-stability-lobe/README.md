# Chatter stability lobes for CNC machining

A cut can be stable at one spindle speed and unstable at another, even when the depth of cut stays the same. These certificates answer two questions for a single oriented mode with a constant cutting coefficient and one tooth delay.

* How deep can the tool cut while retaining linear stability at **every** speed?
* Above that depth, which **spindle speeds** lie between the unstable lobes?

## A window between two lobes

Consider a four-flute tool with two equally loaded cutting edges in contact. Take a natural frequency of 1,000 Hz, stiffness of 16,384 N/mm, damping ratio of $401/80400$ and cutting coefficient of 2,048 N/mm² per active edge. At a depth of **0.8 mm**, the following results hold at the speeds shown.

| Spindle speed | Linear stability | Reason |
| --- | --- | --- |
| $60300/7$ rpm | Unstable | The second phase branch has crossed its limit. |
| **12,000–15,000 rpm** | **Stable** | No phase branch can reach its limit at this depth. |
| 20,100 rpm | Unstable | The first phase branch has crossed its limit. |

![Depth of cut against spindle speed, with the certified window marked at 0.8 mm.](data/lobes.svg)

The depth is nearly twenty times the all-speed floor. At 15,000 rpm each tooth arrives one natural period after its predecessor. The [window proof](PROOFS.md#a-complete-speed-interval) covers every speed down to 12,000 rpm. The [edge certificates](data/pocket.json) locate both neighbouring boundaries more closely.

These are illustrative parameters. The proof assumes a fixed direction of cutting force, linear viscous damping and equally spaced teeth. Changes in engagement, further structural modes, run-out and process damping can move the boundaries. A real cut also has force, power and tool limits.

## Reading the limits

Let $k$ be the stiffness, $\zeta$ the damping ratio, $K_s$ the cutting coefficient and $m$ the number of equally contributing edges. With $0<\zeta<1$, the sharp all-speed floor is

$$
b_{\min}=\frac{2k\zeta(1+\zeta)}{m K_s}.
$$

Strictly below this depth the delay equation is stable at any spindle speed. At equality a pair of roots can lie on the imaginary axis. The worst frequency satisfies $(\omega/\omega_n)^2=1+2\zeta$. At and below resonance the real part of the receptance is non-negative, which rules out a positive-depth regenerative crossing. Without structural damping the floor falls to zero.

Above the floor, the phase of the returning surface matters. A single frequency test gives the limit for one branch. The fixed-speed calculation considers every branch that could destabilise the cut and keeps unresolved boundary cases separate.

## Evidence and reproduction

* The [derivations](PROOFS.md) cover eight results. Nineteen polynomial identities are checked coefficient by coefficient. The phase bounds use two independent rational series.
* Two [binary32 counterexamples](data/binary32.json) reverse the strict depth decision in opposite directions. In each case rounding the denominator alone is sufficient.
* The [integer kernels](native/README.md) evaluate the receptance and both depth margins. The checks compare five 32-bit words per point across the scalar, AVX2 and AVX-512F paths and the exact reference.
* The [reproduction guide](REPRODUCE.md) includes a worked calculation, the full check and the timing procedure. The grid covers 34,510 points, of which 32,712 are linked to 3,072 spindle-speed enclosures.

The calculations use integers and rational numbers throughout. All inputs and checks are included.

`WEIGHTS=0` · [Apache-2.0 licence](LICENSE)
