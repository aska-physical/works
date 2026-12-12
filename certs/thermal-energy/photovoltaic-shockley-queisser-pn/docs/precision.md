# Losing a picoampere in subtraction

Take a cell with photocurrent density $J_{ph}=1/25$ A/cm², saturation
current density $J_0=10^{-12}$ A/cm², zero series resistance and a shunt of
1000 Ω cm². Choose $n k_B T/q=18\,\mathrm{mV}/\ln 2$. Every 18 mV step
then doubles the exponential $E$. This fixes one temperature scale across
the whole trace.

## Where rounding hides the signal

A positive normal [binary32 number](https://docs.oracle.com/cd/E19957-01/800-7895/800-7895.pdf#page=23)
with biased exponent $b$ and fraction
field $f$ has value $(2^{23}+f)2^{b-150}$. Adjacent positive normal codes
are ordered by value. For any such value $a$ with normal predecessor $a_-$,
a positive loss $d<(a-a_-)/2$ leaves $a-d$ nearer to $a$ than to any other
code. Rounding to nearest returns $a$. Equality returns $a$ exactly when
its last significand bit is even. This uses the **lower** spacing, which
also handles a change in spacing at a power of two.

Rounding the two currents separately gives the following codes.

| Quantity | Binary32 bits in hexadecimal |
| --- | --- |
| Photocurrent $a$ | `3d23d70a` |
| Saturation current $b_0$ | `2b8cbccc` |
| Rounded difference $a-b_0$ | `3d23d70a` |
| Predecessor of $a$ | `3d23d709` |

Here the half-spacing is $2^{-29}$ A/cm². The rounded products
$b_0(E-1)$ for $E=2$ and $E=4$ are both below it. In fact at an integer
multiplier of 1862 the rounded loss still disappears. At 1863 the current
moves down one code. Rounded multiplication by a fixed positive factor is
monotone, so the adjacent trials locate the first change. These last two
multipliers probe the arithmetic independently of the three voltage samples.

## What remains in the exact current

The shunt is included **after** the subtraction tested above. With current
density in pA/cm² and voltage in mV, the exact balance is
$J=40\,000\,000\,000-(E-1)-10^6 V$.

| Voltage (mV) | $E$ | Current (pA/cm²) | Drop over 18 mV (pA/cm²) |
| --- | --- | --- | --- |
| 0 | 1 | 40,000,000,000 | — |
| 18 | 2 | 39,981,999,999 | 18,000,001 |
| 36 | 4 | 39,963,999,997 | 18,000,002 |

The shunt contributes 18,000,000 to each drop. The diode contributes
one and then two. The exact secant slopes therefore differ even at this
voltage scale. A calculation that loses the diode term before subtracting
the shunt cannot recover that difference from the subtraction.

[The generator](../precision.py) rounds a scaled integer quotient using
the remainder. The checker decodes the proposed bits and compares twice
the exact operand with the sums of adjacent values. It checks both
neighbours, including the tie rule, using only integers and fractions.
The encoder covers the positive normal range used in this
[certificate](../certificates/precision.json).
