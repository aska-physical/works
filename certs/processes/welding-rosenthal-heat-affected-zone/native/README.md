# Integer verification kernels

Each schedule pairs a thick-plate weld with an independent powder-bed scan.
The verifier reads 32,771 lines of unsigned decimal integers separated by
spaces or tabs. The last two fields hold the expected decision words
from the rational oracle. A row must end with a line feed. Bounds are inclusive.

| Column | Quantity | Unit | Range |
| --- | --- | --- | --- |
| 1 | Welding power P | W | 1–10,000 |
| 2 | Efficiency e | per cent | 1–100 |
| 3 | Travel speed u | mm/s | 1–100 |
| 4 | Conductivity k | W/(m K) | 1–100 |
| 5 | Preheat T₀ | °C | 0–499 |
| 6 | Critical temperature Tc | °C | T₀ + 1 to 1,200 |
| 7 | Rate limit R | K/s | 1–20,000 |
| 8 | Lower cooling time L | s | 1–1,200 |
| 9 | Upper cooling time U | s | L to 1,200 |
| 10 | Laser power p | W | 1–2,000 |
| 11 | Scan speed v | mm/s | 1–5,000 |
| 12 | Hatch spacing h | µm | 1–400 |
| 13 | Layer thickness t | µm | 1–400 |
| 14 | Pool width W | µm | 1–2,000 |
| 15 | Pool depth D | µm | 1–2,000 |
| 16 | Energy floor E | J/mm³ | 1–1,000 |
| 17 | Effective keyhole threshold K | W / √(mm/s) | 1–1,000 |
| 18 | Expected word for 355/113 | bits | 0–127 |
| 19 | Expected word for π | bits | 0–127 |

These ranges specify arithmetic limits. They carry no recommendation about
process settings. For a normalised enthalpy of a p / √v with a positive
calibration factor a, divide the dimensionless threshold by a to obtain K.
The caller supplies this scaled threshold and both pool dimensions.

## Decision word

Let π′ be one of the three rational values below. Each kernel receives
the reduced fraction n/q = π′/5. The net linear heat input in J/m is
10 e P / u. Thus 2π′ k divided by this input is A/B with
A = n k u and B = q e P. Write x = Tc − T₀ and
y = (800 − T₀)(500 − T₀). The rate is A x² / B and the elapsed time
from 800 °C to 500 °C is 300 B / (A y). The kernels compare these
fractions by clearing positive denominators. The factor 10⁶ in the energy
test converts two lengths from micrometres to millimetres.

| Bit | Set when | Integer comparison |
| --- | --- | --- |
| 0 | Cooling exceeds limit | A x² > B R |
| 1 | Time below window | A y L > 300 B |
| 2 | Time above window | 300 B > A y U |
| 3 | Energy below floor | v h t E > 10⁶ p |
| 4 | Insufficient width | h > W |
| 5 | Insufficient depth | t > D |
| 6 | Enthalpy above threshold | p² > K² v |

Equality leaves the corresponding bit clear. Several flags may apply at
once. Only bits 1 and 2 exclude one another. The fixture exercises all
96 possible words, including exact boundaries and nearby integer inputs.

## Certifying the comparisons at π

| Pass | π′ | n | q | Expected column |
| --- | --- | --- | --- | --- |
| Rational approximation | 355/113 | 71 | 113 | 18 |
| Lower bound | 103993/33102 | 103993 | 165510 | 19 |
| Upper bound | 104348/33215 | 104348 | 166075 | 19 |

The rate increases with π′ and the elapsed time decreases. The powder-bed
tests are independent of π′. Each decision bit is therefore monotone over
the interval between the two bounds. Both endpoint words must match the
same oracle word. This certifies every decision at π for these schedules.
If an interval straddles a decision boundary the verifier fails. Column
18 is checked separately because the approximation can change a decision.

## Arithmetic and coverage

The scalar kernel forms B in 64 bits. To keep the vector inputs to widening
multiplication within 32 bits, the vector paths factor B R as (e P)(q R)
and 300 B as (e P)(300 q). The maximum unsigned lane values are
1,043,480,000 for A, 1,000,000 for e P, 3,321,500,000 for q R and
49,822,500 for 300 q. The remaining products x², y times either time
bound, v h t and K² are bounded by 1,440,000, 480,000,000, 800,000,000
and 1,000,000 respectively. In particular q R can exceed the signed
32-bit limit, so widening multiplication treats the lanes as unsigned.
The largest final product A y U is at most 500,870,400,000,000,000.
This fits in 63 value bits, so signed 64-bit comparisons preserve order.

The scalar path widens before forming final products. The vector paths
process eight or sixteen rows at a time. They multiply even lanes into
64-bit products, shift each pair to repeat the operation on the odd lanes
and interleave the resulting masks. This works with AVX2 or AVX-512F
alone within each vector translation unit. The driver requires both
instruction sets for the comparison. Its parser checks the ranges before
calling any kernel. Direct callers must meet the same bounds, use a
listed coefficient pair and supply a disjoint output array with
0 ≤ begin ≤ end ≤ 32,771.

The driver checks every word against the oracle, then exercises lengths
0 through 33 at the start, one row in and against the end of the batch.
Sentinels detect skipped writes and writes across a short tail. The same
tests run under address and undefined behaviour sanitisation. A further
18 malformed inputs test rejection. Each of 36 source mutations must
compile and produce a mismatch on the intended path. Six of these edits
affect a single endpoint. Compilation errors and crashes fail the suite.

The timing run uses 355/113 on one thread and rotates the order of the
three paths.
Each trial measures 512 complete passes with the process CPU clock.
Parsing, compilation and result checks fall outside the timed region.
The reported speed-up divides the median scalar time by each median
over seven trials. The measurements depend on the processor and build.
