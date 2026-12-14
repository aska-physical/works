# Power-Grid Voltage-Collapse and Kuramoto Swing-Equation Wilkinson-Tube Guard

Near the saddle-node bifurcation ("nose point") of an AC power-flow $P\text{–}V$ curve, or as a coupled oscillator network approaches loss of synchronism across a stressed tie corridor, the algebraic margin separating a stable operating point from collapse vanishes continuously: the AC power-flow Jacobian $J_{\mathrm{PF}}$, its Kron-reduced reactive Jacobian $J_R = J_{QV} - J_{Q\theta} J_{P\theta}^{-1} J_{PV}$, and the reduced Kuramoto swing-equation Hessian $H_{\mathrm{swing}}$ cross $\det = 0$ or $\lambda_{\min} = 0$. Inside the Wilkinson tube $T_\varepsilon(\Sigma)$ surrounding that singular hypersurface, IEEE 754 `binary64` factorisations do not merely lose digits; they can flip the algebraic sign of $\det(J_{\mathrm{PF}})$ or complete a Cholesky factorisation on an indefinite Hessian, reporting a collapsed or unstable operating point as `STABLE` with no warning. That failure mode is a silent false-safe blackout or desynchronisation miss.

This package pairs two exact algebraic structures into a single self-contained guard for IEEE 14/30/57/118-bus AC power-flow Jacobians and coupled Kuramoto swing-equation Hessians:

1. **Dyadic Graded Diagonal Congruence ($M \mapsto D M D$, $D = \operatorname{diag}(2^{e_i})$):** multi-voltage transmission corridors mix high-voltage trunks, transformer tap ratios, and distribution feeders across many orders of magnitude. Left-and-right scaling by exact powers of two alters only floating-point exponents (zero rounding error) and preserves both exact determinant sign ($\det(D M D) = (\det D)^2 \det M$) and exact symmetric Sylvester inertia identically, while collapsing multi-voltage condition numbers before `binary64` screening and cutting exact Bareiss intermediate bit-widths by roughly $8\times$.
2. **Certified Wilkinson-Tube Adaptive Guard with Zero-Float Exact Fallback:** well-conditioned operating points stay on a fast `binary64` path certified by Higham's componentwise LU backward-error Neumann bound (for $J_{\mathrm{PF}}$) or Rump's shifted-Cholesky and negative Rayleigh-quotient bounds (for $H_{\mathrm{swing}}$ and $H_a = H + a I$). Whenever a matrix enters the uncertified Wilkinson tube, execution escalates automatically to a zero-float, zero-heap ISO C11 fraction-free Bareiss / Sylvester / Schur oracle — cross-checked bit-for-bit against an independent zero-float Python `fractions.Fraction` oracle and backed by 35 machine-checked pure-`Init` Lean `4.36.0` theorems.

No external datasets or third-party numerical packages are required; every benchmark matrix, test case, statistical test, C11 build, and Lean proof builds offline from the files in this directory.

---

## Algebraic Formulation and Prior Art

The stability criteria and numerical building blocks implemented here rest on established power-systems and numerical linear algebra literature:

- **AC Voltage Collapse & Kron Reduction:** Chiang, Dobson, Thomas, Thorp & Fekih-Ahmed (1990) characterised static voltage collapse as a saddle-node bifurcation where the load-flow Jacobian $J_{\mathrm{PF}} = \begin{pmatrix} J_{P\theta} & J_{PV} \\ J_{Q\theta} & J_{QV} \end{pmatrix}$ becomes singular; Gao, Morison & Kundur (1992) and Kundur (1994) showed that modal voltage stability at constant real power is governed by the Schur / Kron-reduced reactive Jacobian $J_R = J_{QV} - J_{Q\theta} J_{P\theta}^{-1} J_{PV}$.
- **Coupled Kuramoto Swing-Equation Synchronisation:** Dörfler, Chertkov & Bullo (2013) and Dörfler & Bullo (2014) formulated local phase-cohesiveness stability of lossless coupled swing-equation networks via the weighted graph Laplacian Hessian $H_{\mathrm{swing}}$ with off-diagonal couplings $H_{ij} = -B_{ij} V_i V_j \cos(\theta_i - \theta_j)$, whose positive definiteness on the orthogonal complement of $\mathbf{1}$ guarantees local asymptotic stability and breaks down across stressed corridors ($\theta_i - \theta_j > \pi/2$) or Braess-like parallel paths.
- **Exact Inertia, Fraction-Free Elimination & Verified Bounds:** Haynsworth (1968) established symmetric Schur-complement inertia additivity $\operatorname{In}(M) = \operatorname{In}(A) + \operatorname{In}(M/A)$; Bareiss (1968) introduced multistep fraction-free integer Gaussian elimination; Higham (2002) derived componentwise LU backward error bounds; Rump (2006) gave shifted-Cholesky verification of positive definiteness.
- **IEEE Bus Network Topologies:** Based on the IEEE 14-, 30-, 57-, and 118-bus power-flow benchmark family (Christie, University of Washington Power Systems Test Case Archive, 1993). In `python/grid_models.py`, the 14-bus (20-branch) and 30-bus (41-branch) graphs use the canonical IEEE branch connectivity directly, whereas the 57-bus (80-branch) and 118-bus (186-branch) graphs are deterministic multi-voltage benchmark topologies matching IEEE 57/118 bus counts, branch counts, and realistic rational line admittance spreads without requiring external MATPOWER files.

---

## Benchmark Results (4,000 Exact-Input Instances)

The deterministic verification suite evaluates **4,000 exact-integer matrices** (`3,000` adversarial near-bifurcation cliffs and `1,000` well-conditioned matched controls). Every entry across all 4,000 matrices satisfies $|M_{ij}| \le 5{,}066{,}549{,}580{,}792{,}029 < 2^{52}$, which means every input converts into IEEE 754 `binary64` with **zero input rounding error**. Every classification failure below arises strictly inside floating-point factorisation or eigendecomposition within the Wilkinson tube.

Across all 4,000 instances, the exact Python (`fractions.Fraction`) oracle, the C11 strict (`-O2 -ffp-contract=off`), C11 FMA (`-O2 -ffp-contract=fast`), and C11 sanitised (`ASan+UBSan`) exact oracles, and the Adaptive Guard agree on **4,000 / 4,000** classifications (deterministic stream SHA-256 `6a3bb1746c617e54adfe52326eb1982394385a4db682d53d9f10ef4790caa470`), with **0 errors**, **0 silent false-safe misses**, **0 false alarms**, and **0% escalations on all 1,000 matched controls**.

### Family G1 — AC Power-Flow Jacobian ($J_{\mathrm{PF}}$ / $J_R$) Saddle-Node Cliffs

`1,000` near-bifurcation cliffs (`500` unstable, `100` exact $\det = 0$ boundary, `400` stable) plus `334` matched controls. Dyadic diagonal congruence reduces cliff conditioning from mean $\log_{10}\kappa = 26.221$ to $16.368$ (`-9.853` decades).

| Method | Cliff Errors (`N=1,000`) | Silent False-Safe Misses | False Alarms | Control Errors (`N=334`) | Exact McNemar $p$ | Exact Fisher $p$ | Holm-Adjusted $p_{\mathrm{Holm}}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Adaptive Guard (this work)** | **0 (0.0%)** | **0** | **0** | **0** | — | — | — |
| `binary64` Strict LU | 402 (40.2%) | 214 | 143 | 0 | $1.94 \times 10^{-121}$ | $1.42 \times 10^{-143}$ | $1.55 \times 10^{-120}$ |
| `binary64` FMA LU | 402 (40.2%) | 214 | 143 | 0 | $1.94 \times 10^{-121}$ | $1.42 \times 10^{-143}$ | $1.55 \times 10^{-120}$ |
| `binary64` Jacobi SVD (tol) | 900 (90.0%) | 0 | 400 | 0 | $2.37 \times 10^{-271}$ | $1.39 \times 10^{-456}$ | $2.84 \times 10^{-270}$ |

### Family G2 — Kuramoto Swing-Equation Reduced Hessian ($H_{\mathrm{swing}}$) Synchronisation Cliffs

`1,000` near-loss-of-synchronism cliffs (`600` unstable, `100` exact boundary, `300` stable; mean $\log_{10}\kappa$: `15.491 -> 15.146`) plus `333` matched controls. Adaptive Guard escalation rate: `67.1%` on cliffs, `0.0%` on controls.

| Method | Cliff Errors (`N=1,000`) | Silent False-Safe Misses | False Alarms | Control Errors (`N=333`) | Exact McNemar $p$ | Exact Fisher $p$ | Holm-Adjusted $p_{\mathrm{Holm}}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Adaptive Guard (this work)** | **0 (0.0%)** | **0** | **0** | **0** | — | — | — |
| `binary64` Cholesky | 102 (10.2%) | 32 | 1 | 0 | $3.94 \times 10^{-31}$ | $2.61 \times 10^{-32}$ | $7.88 \times 10^{-31}$ |
| `binary64` FMA Cholesky | 102 (10.2%) | 32 | 1 | 0 | $3.94 \times 10^{-31}$ | $2.61 \times 10^{-32}$ | $7.88 \times 10^{-31}$ |
| `binary64` `eigvalsh` (raw 0) | 150 (15.0%) | 69 | 17 | 0 | $1.40 \times 10^{-45}$ | $3.32 \times 10^{-48}$ | $7.00 \times 10^{-45}$ |
| `binary64` `eigvalsh` (tol) | 793 (79.3%) | 0 | 273 | 0 | $3.84 \times 10^{-239}$ | $4.88 \times 10^{-362}$ | $3.84 \times 10^{-238}$ |

### Family G3 — Shunt-Damping Ejection ($H_a = H + a I$) and Haynsworth Schur-Complement Additivity

`1,000` near-boundary ejection cliffs (`600` under-compensated, `100` exact boundary, `300` strictly ejected; dyadic congruence reduces mean $\log_{10}\kappa$ from `23.545` to `16.300`, `-7.245` decades) plus `333` matched controls. Adaptive Guard escalation rate: `98.1%` on cliffs, `0.0%` on controls.

| Method | Cliff Errors (`N=1,000`) | Silent False-Safe Misses | False Alarms | Control Errors (`N=333`) | Exact McNemar $p$ | Exact Fisher $p$ | Holm-Adjusted $p_{\mathrm{Holm}}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Adaptive Guard (this work)** | **0 (0.0%)** | **0** | **0** | **0** | — | — | — |
| `binary64` Cholesky | 143 (14.3%) | 53 | 18 | 0 | $1.79 \times 10^{-43}$ | $7.54 \times 10^{-46}$ | $7.16 \times 10^{-43}$ |
| `binary64` FMA Cholesky | 143 (14.3%) | 53 | 18 | 0 | $1.79 \times 10^{-43}$ | $7.54 \times 10^{-46}$ | $7.16 \times 10^{-43}$ |
| `binary64` `eigvalsh` (raw 0) | 527 (52.7%) | 329 | 141 | 0 | $4.55 \times 10^{-159}$ | $7.77 \times 10^{-201}$ | $4.10 \times 10^{-158}$ |
| `binary64` `eigvalsh` (tol) | 900 (90.0%) | 0 | 300 | 0 | $2.37 \times 10^{-271}$ | $1.39 \times 10^{-456}$ | $2.84 \times 10^{-270}$ |

Across the same `1,000` G3 block matrices, exact Haynsworth Schur-complement inertia additivity $\operatorname{In}(J_{\mathrm{PF}}) = \operatorname{In}(J_{P\theta}) + \operatorname{In}(J_R)$ holds on **1,000 / 1,000** cliffs (`1,333 / 1,333` including controls) with zero drift, whereas naive `binary64` Schur elimination drifts on **164 / 1,000** cliffs (`836 / 1,000` agreement; exact McNemar $p = 8.55 \times 10^{-50}$, $p_{\mathrm{Holm}} = 5.13 \times 10^{-49}$). Across all 12 Holm-adjusted cliff comparisons, the largest adjusted $p$-value is $7.88 \times 10^{-31}$.

---

## Dyadic Bareiss Bit-Width Compression and 50,000-Matrix C11 Throughput

### Dyadic Graded Congruence vs Global-LCM Bareiss (60 Multi-Voltage Rational Grids × 25 Reps, C11 `-O2`)

Clearing denominators of multi-voltage rational grids via per-bus dyadic congruence $D M D$ instead of a single global scalar LCM preserves exact determinant sign and symmetric inertia on **60 / 60** grids while sharply compressing intermediate Bareiss bigints:

| Workload | Avg Peak Bits (Global LCM) | Avg Peak Bits (Dyadic $D M D$) | Bit-Width Ratio | Max Peak Bits | Wall-Clock Speedup (`-O2`) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Determinant (`30` grids) | 1,022.73 | 125.47 | **8.15×** | 1,388 → 156 | **3.65×** |
| Symmetric Inertia (`30` grids) | 916.33 | 114.53 | **8.00×** | 1,297 → 156 | **3.19×** |
| **Combined (`60` grids)** | **969.53** | **120.00** | **8.08×** | **1,388 → 156** | **3.49×** |

### Well-Conditioned Steady-State Throughput (`N = 50,000` Calls, `10×10`, C11 `-O2`)

Outside the Wilkinson tube, the Adaptive Guard incurs **0 / 50,000 escalations** and **0 errors** while remaining roughly an order of magnitude faster than full spectral/singular-value baselines:

| Task | Bare Fast Path | Adaptive Guard (this work) | Guard / Bare | Spectral / SVD Baseline | Speedup vs Baseline | Escalations |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Determinant (`J_PF`) | 272.94 ns (LU) | **704.46 ns** | 2.58× | 10,483.33 ns (Jacobi SVD) | **14.88×** | 0 / 50,000 |
| Symmetric PSD (`H_swing`) | 116.48 ns (Chol) | **413.50 ns** | 3.55× | 4,084.27 ns (Householder–QL) | **9.88×** | 0 / 50,000 |

*(Timing numbers are representative local C11 `-O2` measurements recorded in `results/suite_summary.json`; exact wall-clock nanoseconds vary across CPU microarchitectures while escalation counts, error counts, and Bareiss bit-widths are deterministic.)*

---

## Pure-`Init` Lean `4.36.0` Certificates

`lean/PowerGridKuramotoCerts.lean` contains **35 exported theorems** proved directly over Lean's core `Init` library with zero Mathlib imports, zero `sorry`, zero custom `axiom`, zero `omega`, zero `native_decide`, zero `unsafe`/`partial`/`implemented_by`, and zero build warnings. `lean/VerifyAxioms.lean` audits every exported theorem to depend only on axioms $\subseteq \{\texttt{propext}\}$, and `leanchecker --fresh` replays both modules from scratch with exit code `0`.

The formalised results cover five structural blocks:
1. **Kron-Reduction Schur-Complement & Sylvester Criteria (8 theorems):** $2\times 2$ quadratic-form completion, Sylvester PSD/PD/indefinite characterisations, exact $3\times 3$ and $4\times 4$ block Kron-Schur determinant identities ($\det(J_{\mathrm{PF}}) = \det(J_{P\theta})\det(J_R)$), and sign transfer when $\det(J_{P\theta}) > 0$.
2. **Kuramoto Swing-Equation Weighted-Laplacian SOS & Braess Thresholds (7 theorems):** edgewise sum-of-squares non-negativity, global phase-shift invariance, 3-bus Laplacian SOS identity and strict positive definiteness on the grounded reduced subspace when all edge cosines are positive, exact single-corridor negative-cosine instability witness, and exact parallel-corridor Braess PD vs instability witness.
3. **Arbitrary-Dimension Dyadic Diagonal Congruence $D M D$ (7 theorems):** strict positivity of $2^e$, $2\times 2$ and $3\times 3$ determinant scaling, strict positive-multiplier sign invariance, and arbitrary-dimension (`Fin n`) congruence quadratic-form identity, PSD equivalence, and strict PD equivalence.
4. **Arbitrary-Dimension Diagonal-Shift Ejection $H_a = H + a I$ (6 theorems):** norm-squared non-negativity and strict positivity, arbitrary-dimension diagonal-shift quadratic-form identity $v^\top(H + a I)v = v^\top H v + a\|v\|_2^2$, monotonicity in $a$, strict stability ejection whenever $v^\top H v + a\|v\|_2^2 > 0$, and monotone preservation of under-compensation.
5. **Wilkinson-Tube Guard Soundness & Sharpness (7 theorems):** strict sign sufficiency outside the Wilkinson tube, sign agreement between exact and approximate values, end-to-end adaptive guard exactness whenever Tier-1 matches the exact oracle, an explicit false-safe sharpness witness inside the tube ($|\hat{\Delta} - \Delta| = \varepsilon$ flipping $\Delta = -1$ to $\hat{\Delta} = +1$), Rump shifted-Cholesky PD soundness, and certified negative Rayleigh-quotient instability soundness.

---

## Reproducible Verification

Run the complete end-to-end verification suite (integrity checksums, zero-float / zero-assert static hygiene, three GCC builds including `ASan+UBSan`, 5-way bit-exact parity across all 4,000 instances, 12 edge-case tests, 20 strict source mutations across C11 and Python under `-I -B`, `-I -O -B`, and `-I -B -W error`, plus optional 50k throughput benchmarks and Lean `4.36.0` + `leanchecker --fresh`):

```bash
bash check.sh --with-bench --with-lean
```

For fast local checks without Lean installed:

```bash
bash check.sh --with-bench
```

### Directory Layout

- `c/exact_bigint.h`, `c/exact_oracle.h`, `c/exact_oracle.c` — zero-float, zero-heap ISO C11 signed bigint and fraction-free Bareiss / Sylvester / Schur exact oracle.
- `c/wilkinson_guard.h`, `c/wilkinson_guard.c` — dyadic congruence equilibration, Higham–Neumann LU tube guard, Rump shifted-Cholesky & Rayleigh witness guard, and Tier-1 exact fallback.
- `c/powergrid_cli.c` — deterministic CLI harness (`--batch-eval`, `--bench-dyadic-bareiss`, `--bench-50k`).
- `python/exact_oracle.py` — independent zero-float Python `fractions.Fraction` oracle (LU determinant, 1×1/2×2 Bunch–Kaufman inertia, Gauss–Jordan Schur/Haynsworth, dyadic congruence clearing).
- `python/grid_models.py` — deterministic IEEE 14/30/57/118-bus and Kuramoto swing-equation operating-point generator.
- `python/run_suite.py` — 4,000-instance 5-way parity driver and pure-stdlib exact McNemar / Fisher / Holm–Bonferroni evaluator.
- `tests/test_mutations.py` — 12 edge-case tests and 20 strict source mutations (14 C11 + 6 Python).
- `lean/PowerGridKuramotoCerts.lean`, `lean/VerifyAxioms.lean` — 35 pure-`Init` Lean `4.36.0` theorems and axiom audit.
- `results/parity_stream_digest.json`, `results/suite_summary.json` — deterministic parity digest and summary metrics.
- `check.sh`, `SHA256SUMS`, `LICENSE` — reproducible verification driver, integrity manifest, and Apache-2.0 licence.

---

## Scope and Physical Modelling Limits

This package certifies the **exact algebraic sign, inertia, and definiteness** of the supplied rational/integer AC power-flow Jacobian $J_{\mathrm{PF}}$, Kron-reduced reactive Jacobian $J_R$, Kuramoto reduced Hessian $H_{\mathrm{swing}}$, and shifted operator $H_a = H + a I$. Eliminating floating-point misclassification inside the Wilkinson tube does not by itself certify physical grid survival. External physical assumptions sit outside the algebraic certificate and remain the responsibility of the surrounding power-system model:

- **Dynamic load and generator physics:** static $P\text{–}V$ Jacobian singularity and lossless second-order Kuramoto Hessians omit voltage-dependent dynamic loads (induction-motor stalling), automatic voltage regulator saturation, over-excitation limiters, and governor deadbands.
- **Discrete control and protection delays:** under-load tap-changer (ULTC/OLTC) discrete stepping, capacitor-bank switching delays, and distance/under-voltage protection relay tripping can trigger cascading outages before a static Jacobian reaches $\det = 0$.
- **Unmodeled transients and parameter uncertainty:** fast electromagnetic transients, line-outage switching dynamics, and telemetry/PMU estimation error in bus admittances or phase angles perturb the true physical operating matrix relative to the supplied rational model.
- **Matrix-dimension budget of the static C11 engine:** `c/exact_bigint.h` and `c/exact_oracle.h` use fixed stack/static storage (`EXACT_MAX_N = 24`, `BIGINT_MAX_LIMBS = 160`, i.e. 5,120 magnitude bits) suited to reduced critical corridors, modal sub-blocks, and exact small-to-medium test grids; certifying full-scale sparse 1,000+ bus grids directly requires sparse Schur reduction onto critical modal buses or dynamic arbitrary-precision storage.
