# From polarisation slope to corrosion current

Take the overpotential $\eta$ in volts relative to the free corrosion potential.
The two activation-controlled branches have positive Tafel slope magnitudes
$\beta_a,\beta_c$ in volts per decade. Express both partial currents on the same
reference area. At zero overpotential their magnitudes agree at
$i_{\mathrm{corr}}>0$ in A/m². In this section $R_p$ is area-normalised
and has units of Ω m².

## Three identities

Write $L=\ln(10)$. On this basis the net current density is

$$
i(\eta)=i_{\mathrm{corr}}
\left(e^{L\eta/\beta_a}-e^{-L\eta/\beta_c}\right).
$$

1. **Slope at zero overpotential.** Differentiating both exponentials at zero adds
   the two positive contributions. The coefficient of $L$ in $i'(0)$ is
   $d=i_{\mathrm{corr}}(1/\beta_a+1/\beta_c)$.
2. **Inverse law.** This derivative is positive, so the local inverse exists.
   Write $R_p=r/L$ and $B=b/L$. Then $dr=1$ and
   $i_{\mathrm{corr}}r=b=\beta_a\beta_c/(\beta_a+\beta_c)$, giving
   $i_{\mathrm{corr}}R_p=B$ exactly.
3. **Slope symmetry.** The harmonic mean $H$ satisfies
   $H/\beta_a+H/\beta_c=2$, so $H=2b$. Swapping the slopes preserves
   $B$, $R_p$ and the derivative. This symmetry concerns the tangent at
   zero overpotential. The two sides of a finite polarisation curve can differ.

The verifier checks these equations by rational cross-products. The common
factor $L$ remains symbolic throughout. The result assumes the local
activation-controlled law above. A branch already at a transport plateau
requires its own derivative.

## An example

For 60 and 120 mV per decade at $i_{\mathrm{corr}}=1/100$ A/m², the
coefficients are $d=1/4$, $b=1/25$ and $r=4$. Thus $R_p=4/\ln(10)$ Ω m².
Increasing the current density tenfold divides this resistance by ten.
The six stored cases cover both current densities for these slopes, their
reverse and a symmetric pair at 90 mV per decade.

## Bounding the common logarithmic factor

For $0<y<1$, integrate the geometric expansion of $2/(1-y^2)$ from zero
to $y$. After $N$ terms each remaining denominator is at least $2N+1$,
which gives

$$
0 < \ln\frac{1+y}{1-y}
-2\sum_{k=0}^{N-1}\frac{y^{2k+1}}{2k+1}
< \frac{2y^{2N+1}}{(2N+1)(1-y^2)}.
$$

The generator factors $10=2^3(5/4)$ and uses $y=1/3,1/9$ with $N=28$.
It rounds the combined lower bound down and the upper bound up to the
nearest multiples of $10^{-24}$. The resulting interval is

$$
2.302585092994045684017991 < L < 2.302585092994045684017992.
$$

The verifier factors $10=3^2(10/9)$ instead and evaluates 48 terms by
Horner's rule at $y=1/2,1/19$. It replaces all omitted denominators by
one to get a looser bound on each tail. Both new bounds must lie strictly
inside the recorded interval, whose endpoints must be adjacent grid points.

If the recorded endpoints are $l,u$, the derivative lies between $dl$
and $du$. Taking reciprocals reverses the endpoints for $R_p$.
Multiplication by the positive current density then bounds $B$.
Each pair in the certificate is ordered from lower to upper.
