# When two Tafel currents round to the same value

The voltage step alone cannot predict cancellation. At the same step of
$\eta=10^{-4}$ V and $i_{\rm corr}=1/1024$ A m⁻², consider two choices of
the exponential coefficients in

$$
i(\eta)=i_{\rm corr}\left(\exp(a\eta)-\exp(-c\eta)\right).
$$

| Case | $a$ (V⁻¹) | $c$ (V⁻¹) | Anodic factor | Cathodic factor | Net current density |
|---|---:|---:|---|---|---|
| Cancellation | 1/2048 | 1/4096 | `0x3f800000` | `0x3f800000` | `0x00000000` |
| Control | 32 | 16 | `0x3f806907` | `0x3f7f973a` | `0x369d6a00` |

Each hexadecimal word represents a binary32 result. The first row uses
deliberately small coefficients. Its Tafel slopes
$\beta_a=\ln(10)/a$ and $\beta_c=\ln(10)/c$ would be thousands of volts
per decade. This is a numerical stress test. The control corresponds to
roughly 72 and 144 mV per decade and retains a positive current.

## Why the first subtraction gives zero

Assume round to nearest with ties to even at each step, including the
exponentials. The proof concerns correctly rounded arithmetic. A particular
implementation of the exponential function may have a different error bound.

The step rounds to `0x38d1b717`. The multiplications by powers of two are
exact on this rounded input. Their signed results are `0x3351b717` and
`0xb2d1b717`. The adjacent binary32 values below and above one are
$1-2^{-24}$ and $1+2^{-23}$. Both exponentials lie strictly between the
midpoints $1-2^{-25}$ and $1+2^{-24}$, so both round to one. Subtraction
gives positive zero and multiplication by $i_{\rm corr}$ preserves it.
With non-trapping division, the apparent secant resistance $\eta/i(\eta)$
then becomes positive infinity (`0x7f800000`).

[The generator and verifier](../binary32.py) use integer ratios throughout.
The generator rounds by quotient and remainder. For $|x|<1$ it encloses
the exponential using the cubic Taylor sum with absolute remainder at most
$|x|^4/(24(1-|x|))$. The verifier instead sums through degree four at
$t=|x|$. Starting with the fifth term, successive ratios are at most
$t/6$, so the remaining sum is bounded by $t^5/(120(1-t/6))$.
Reciprocation reverses the endpoints for negative arguments. The verifier
checks the interval against the midpoints of the recorded word and its
neighbours.

## What polarisation resistance measures

Differentiation at zero gives the exact Stern–Geary slope and resistance

$$
i'(0)=i_{\rm corr}(a+c)=\frac{3}{4194304}\ {\rm A\,m^{-2}\,V^{-1}},
\qquad R_p=\frac{4194304}{3}\ {\rm \Omega\,m^2}.
$$

An integer calculation gives the same slope. In units of $2^{-10}$ A m⁻²,
the current density has value 1. In units of $2^{-12}$ V⁻¹, the two
coefficients have values 2 and 1. The product $1(2+1)=3$ therefore
represents the slope in units of $2^{-22}$ A m⁻² V⁻¹.

The linearised current density is exactly $3/41943040000$ A m⁻².
At the original rational voltage, the nonlinear value in A m⁻² satisfies

$$
\frac{7152557460}{10^{20}} < i(10^{-4}) < \frac{7152557461}{10^{20}}.
$$

Both values are positive. The infinite reading comes from separately
rounding the two branches before subtraction. For a numerical calculation
near zero, evaluating the two exponential increments with `expm1` avoids
subtracting two numbers close to one.
