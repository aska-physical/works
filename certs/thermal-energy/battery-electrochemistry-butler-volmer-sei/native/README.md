# Integer kernels

Each row of `data/points.tsv` contains 15 inputs followed by seven reference
words. All are signed decimal integers. The loader accepts 32 to 65,536 rows
and validates each input before calling any kernel. The ranges describe
arithmetic limits. Use a consistent set of scales within each equation.

| Column | Input | Inclusive range | Example unit |
| --- | --- | --- | --- |
| 1–2 | Numerator and denominator $p,q$ of $u$ | 1–1,000 | dimensionless |
| 3 | Exchange current density $j_0$ | 0–2,000 | mA/cm² |
| 4–5 | Usable negative and positive capacities $N,P$ | 1–1,000,000 | mAh |
| 6 | Equilibrium potential $U$ | 0–1,000,000 | mV |
| 7 | Charge current magnitude $I$ | 0–1,000 | A |
| 8 | Anode resistance $R_a$ | 1–2,000 | mΩ |
| 9 | Charge-transfer loss $\eta$ | 0–1,000,000 | mV |
| 10–11 | Final and initial thicknesses $L,L_0$ | 0–30,000 | nm |
| 12 | Growth coefficient $k$ | 0–1,000 | nm²/s |
| 13 | Elapsed time $t$ | 0–500,000 | s |
| 14 | Internal resistance $R$ | 1–2,000 | mΩ |
| 15 | Available cooling $H=hA(T_{\max}-T_{\rm amb})$ | 0–2,000,000,000 | mW |

The first two outputs are the unreduced numerator $j_0(p^2-q^2)$ and positive
denominator $pq$ of the polarisation current density. Four signed values follow.

| Output | Value | Condition for setting the indicated bit in output 7 |
| --- | --- | --- |
| 3 | $N-P$ | bit 0 if non-negative |
| 4 | $U-I R_a-\eta$ | bit 1 if strictly positive |
| 5 | $L^2-L_0^2-2kt$ | bit 2 if zero |
| 6 | $H-I^2R$ | bit 3 if non-negative |

The numerator has magnitude at most 1,999,998,000 and the denominator is at
most 1,000,000. The capacity difference has magnitude below 1,000,000. The
combined voltage loss is at most 3,000,000. The squared lengths are at most
900,000,000 and $2kt$ is at most 1,000,000,000, so the growth residual lies
between −1,900,000,000 and 900,000,000. Cooling and heating each lie between
zero and 2,000,000,000. These bounds keep every intermediate and result in
the signed 32-bit range, including the packed low-word products.

## Verification and timing

The scalar loop and the two explicit packed loops are separate translation
units. The packed loops process eight or sixteen points per iteration, then
pass any remainder to the scalar loop. The driver requires both instruction
sets. It compares all 32 bits of every word with the independent rational
reference. It also exercises intervals of length zero to 31 starting at
index one, checking the prefix and a full vector of guard words for stray
writes. The same checks run with address and undefined behaviour sanitisation.
Each build must also reject two invalid rows per input, one unit below and one
unit above its permitted range.

The mutation test recompiles one edited kernel at a time and links it against
the unchanged driver and the two remaining kernels. Only an output mismatch
from the edited implementation counts as a kill. Compilation failures, crashes
and input errors fail the suite.

The benchmark times complete sweeps of the data in memory on one thread.
Each of seven trials rotates the order of the implementations. Every timed
block follows a warm-up and contains the same number of full sweeps. The
driver checks the final results after stopping the CPU clock. It reports
the median CPU time per point and the scalar median divided by each median.
