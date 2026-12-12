# Inspection records

The native calculation retains the irrational factor π symbolically. A squared stress intensity is represented by its integer coefficient of π. The Paris result is a rational multiple of $1/\pi^2$. Only the three comparisons against toughness and fracture energy use bounds for π.

## Interface

The verifier reads consecutive records from standard input. Each contains nine little-endian unsigned 32-bit integers, with no header or padding. It accepts between one and one million records. The following fields appear in order.

| Input | Meaning | Inclusive bounds |
| --- | --- | --- |
| $a$ | Initial flaw half-length | 1 to $a_c$ |
| $a_c$ | Prescribed end of integration | $a$ to 255 |
| $t$ | Wall thickness | 1 to 255 |
| $s$ | $Y\sigma_{\max}$ | 1 to 200 |
| $d$ | $Y\Delta\sigma_{\rm eff}$ | 1 to the lesser of 16 and $s$ |
| $y$ | Yield strength | 1 to 255 |
| $k$ | $K_{Ic}^2$ | 1 to 38,000,000 |
| $g$ | $2E'\gamma_s$ | 1 to 38,000,000 |
| $b$ | Plane stress (0) or plane strain (1) | 0 or 1 |

Use consistent stress and length units. Both capacities $k,g$ have units of stress squared times length. The caller must supply the corresponding effective modulus through $g$, account for crack closure in $d$ and establish that the growth law applies throughout the interval. The numerical value of $C$ is fixed at $10^{-7}$ in those units for $m=4$. An inspection whose scaled inputs cannot be represented exactly requires a separate calculation.

The geometry factor and loading are constant. The native calculation evaluates each expression independently. It neither derives $a_c$ from toughness nor truncates the integral at fracture. A failed screen warrants separate assessment before interpreting the cycle count.

Each output record consists of eleven words of the same type. Write $q=s^2a$ and $w=s^2t$. For a capacity $c$, the status $H(x,c)$ counts how many endpoints $p$ of the closed interval $[333/106,355/113]$ satisfy $px<c$. A count of 2 certifies strict clearance, 0 rules it out and 1 leaves it unresolved at this precision. Equality at the upper endpoint therefore gives 1.

| Words | Values in order | Interpretation |
| --- | --- | --- |
| 1–2 | $q, k$ | Squared toughness margin $k/(\pi q)$ |
| 3–4 | $H(q,k), H(q,g)$ | Toughness and Griffith screens |
| 5–6 | $10s^2, (2+4b)y^2$ | Ratio of these words is $10r_p/a$ |
| 7–8 | $10^7(a_c-a), d^4aa_c$ | Ratio of these words is $N\pi^2$ |
| 9–10 | $w, H(w,k)$ | Squared margin $k/(\pi w)$ and screen at $a=t$ |
| 11 | 1 if word 5 is at most word 6, else 0 | Chosen small-zone screen $r_p/a\leq 1/10$ |

The small-zone cut-off is illustrative. The wall calculation tests subcriticality alone. No leak rate or detection time enters these records.

After building, the executable `build/native/verify` accepts one of `scalar`, `avx2`, `avx512` and `compare`. The last mode checks both vector results against the scalar result before writing each block. Discard the output on any non-zero exit. Invalid inputs fail before the first output block. Unavailable instruction sets cause an explicit failure.

Here is a single synthetic inspection, run from the repository root.

```python
from struct import pack, unpack
from subprocess import run

row = (2, 5, 8, 40, 2, 100, 30000, 28000, 0)
result = run(["build/native/verify", "compare"], input=pack("<9I", *row),
             capture_output=True, check=True)
print(unpack("<11I", result.stdout))
```

The result is `(3200, 30000, 2, 2, 16000, 20000, 30000000, 160, 12800, 0, 1)`. The initial flaw clears both fracture screens. At the wall thickness the squared stress intensity has risen to $12800\pi$, above the toughness capacity of 30,000. The integral to the earlier endpoint $a_c=5$ gives $187500/\pi^2$ cycles.

## Arithmetic and timing

The largest coefficient is $200^2\times255=10{,}200{,}000$. Clearing the denominators of the π bounds gives products no larger than 3,621,000,000 on the loading side and 4,294,000,000 on the capacity side. Neither small-zone product exceeds 400,000. The life numerator lies between 0 and 2,540,000,000. The denominator lies between 1 and $16^4\times255^2=4{,}261{,}478{,}400$. All factors are non-negative and every intermediate fits in one unsigned 32-bit lane. AVX2 biases both operands by toggling their sign bit for unsigned comparisons. AVX-512F compares the unsigned operands directly.

The scalar translation unit disables automatic vectorisation. Each vector loop handles complete groups of eight or sixteen inspections and passes the remainder to the scalar loop. The benchmark times 4,096 calls on one prepared block of 4,096 inspections in each trial. It rotates the path order, warms each path before timing and checks its final block afterwards. Reported speedups divide the scalar median by each path's median over seven trials of process CPU time. These measure the arithmetic on resident column arrays, excluding input validation, record conversion and stream I/O.
