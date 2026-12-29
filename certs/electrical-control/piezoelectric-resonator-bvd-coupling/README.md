# Piezoelectric resonators and the inductive band

A quartz crystal can have a well separated series zero and parallel pole in a lossless calculation yet offer no inductive reactance once motional resistance is included. These certificates decide whether a single Butterworth–Van Dyke mode has an inductive band, locate a point inside it when one exists and bound the frequency shift caused by a series capacitor.

[Reproduce the checks](CHECKING.md) · [Read the proofs](THEORY.md) · [Use the integer kernels](native/README.md)

## A design test

Take a motional arm $R_m,L_m,C_m$ in parallel with a static capacitance $C_0$. All capacitances, the inductance and the angular frequency are positive. For positive resistance define

$$
a=\frac{C_m}{C_0},\qquad h=\frac{R_m^2 C_m}{L_m},\qquad b=a-h.
$$

**An inductive band exists exactly when $b>0$ and $b^2>4h$.** A certified operating point is $\omega^2=(1+b/2)/(L_m C_m)$. The test needs only rational arithmetic, even when the band edges are irrational.

For a quick rejection, $M=1/(\omega_s C_0 R_m)\leq 2$ rules out positive reactance at every positive frequency. This excludes any Pierce or Colpitts mode which needs the resonator to supply that reactance. Oscillator start-up also depends on the active circuit.

## Coupling and load pulling

With zero motional resistance the impedance is inductive strictly between the series zero and the parallel pole. The squared frequencies and effective coupling are

$$
\omega_s^2=\frac{1}{L_m C_m},\qquad
\omega_p^2=\omega_s^2\left(1+\frac{C_m}{C_0}\right),\qquad
k_{\rm eff}^2=\frac{\omega_p^2-\omega_s^2}{\omega_p^2}=\frac{C_m}{C_0+C_m}.
$$

A series load $C_L$ places the cancellation point a fraction $C_0/(C_0+C_L)$ of the way across the **squared** frequency interval. Increasing the load pulls the frequency down towards series resonance. The [proofs](THEORY.md) also distinguish this circuit coupling from the material coefficient that governs strict energy positivity.

## A quartz sign reversal

At $60\,000\,004$ rad/s the [quartz example](data/counterexamples.json) has $C_0/C_m=2048$ and motional quality factor above 125,000. Every input is exactly representable in binary32. Rounding the two motional reactances before subtraction changes the sign at the terminals.

| Quantity | Exact calculation, shown to six decimal places | Separate binary32 operations |
| --- | ---: | ---: |
| Motional reactance | +1.483717 Ω | +1.000000 Ω |
| Terminal reactance | +0.255516 Ω | −0.228075 Ω |

The [rounding check](quartz.py) tests each word against both neighbouring midpoints with integer and rational arithmetic. The lossless load point for the same components lies one fifth of the way across the squared interval.

## Evidence

The repository contains [12 theorems](data/laws.json), four counterexamples, [ten circuit designs](data/designs.json) and [six material cases](data/energy.json). The C11 engine compares 15 integer fields at 26,931 points across scalar, AVX2 and AVX-512F implementations and an independent rational calculation. The [verification guide](CHECKING.md) covers the input limits, mutation tests and seven-trial timings.

[Apache-2.0](LICENSE) · `WEIGHTS=0`
