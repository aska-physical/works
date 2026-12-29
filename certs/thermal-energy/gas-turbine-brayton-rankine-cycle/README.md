# Brayton and Rankine cycle certificates

A higher compressor pressure ratio can raise ideal thermal efficiency while
leaving less shaft work for the load. Consider a turbine inlet at 1,500 K and
a compressor inlet at 240 K. The temperature ratio is 25/4. With compressor
and turbine isentropic efficiencies of 4/5, the maximum work falls from 9/4
to 5/4 in units of $c_p T_1$.

| Cycle at the same inlet temperatures | Isentropic temperature ratio at peak work | Ratio at zero net work |
|---|---:|---:|
| Ideal | 5/2 | 25/4 |
| Irreversible | 2 | 4 |

The ratios in this table are $t=r_p^{(\gamma-1)/\gamma}$. They increase
monotonically with the pressure ratio $r_p$ for fixed $\gamma>1$.
The [twelve theorems](PROOFS.md) give exact limits on work, heat input,
efficiency and back work for the stated cycle assumptions.

## What the certificates show

- **Shaft balance.** Put $h=T_3/T_1$ and $A=\eta_c\eta_t h$. Positive work
  requires $1<t<A$. The optimum is $\sqrt{A}$ when $A>1$. If $A\leq1$,
  every pressure ratio above unity consumes shaft work. In the ideal cycle
  at $t=h$, heat input and work both vanish, so efficiency is undefined.
- **Regeneration.** A heat exchanger in circuit improves efficiency only
  when the turbine exhaust is hotter than the compressor discharge. With
  $h=4$, $t=3$ and ideal machinery, an effectiveness of 3/4 reduces efficiency
  from 2/3 to 8/27. A bypass would prevent this reverse heat flow.
- **Back work.** The examples pair gas compression using 35–65% of turbine
  work with liquid pumping using 1.30–1.75%. Those intervals give a sharp
  factor of 20–50 between the two shares. The factor depends on the duties
  chosen for comparison.
- **Cancellation.** For four exactly representable inputs, the true net
  work is $-4667/71419822080$. Rounding each operation to binary32 gives
  $+1/8388608$, incorrectly classifying a shaft that needs external power.

The [certificate file](data/certificates.json) contains ten operating cases,
three back-work comparisons and four counterexamples. The latter cover
reverse heat flow in both ideal and irreversible Brayton cycles, recovery
beyond the ideal crossover and the binary32 sign reversal.

## Reproduction

The [check target](Makefile) runs the full verification offline. The
[reproduction guide](VERIFICATION.md) also shows how to run the exact
calculations alone. The [cycle calculator](cycles.py) uses integers and
rational numbers throughout. [Polynomial identities](proofs.py)
establish the general results. A separate calculation verifies all 25,228
[design points](data/maps.txt) against the energy balances.

The scalar, AVX2 and AVX-512F kernels return eight signed words per point.
The check demands zero differing bits against the rational calculation and
between each pair of kernels. It also tests arithmetic mutations, checks
array bounds and reports seven-trial median CPU times.

[Apache-2.0](LICENSE) · `WEIGHTS=0`
