# FMA-Equivariant Dekker & Wilkinson-Tube Guards for CAD Geometry, CNC Gouge Detection, and Structural Truss Buckling

Three physical pipelines that look unrelated on the surface fail from the exact same arithmetic defect: a polynomial sign decision evaluated inside a narrow cancellation tube where IEEE-754 binary64 loses both its sign and its permutation symmetry.

1. **Architectural blueprint takeoff and 2D CNC offsets (`orient2d`).** When wall corners sit on $15^\circ$, $30^\circ$, $45^\circ$, or 3-4-5 roof-pitch lines, a single flipped orientation turns a simple polygon into a self-intersecting bow-tie, breaks shared-wall winding partitions, and skews quoted takeoff area by $33\%$ to $67\%$.
2. **3D STL miter-joint coplanarity and CNC tool-clearance checks (`orient3d`).** Near-coplanar facets and graze-level tool-clearance tetrahedra flip silently; under `-O3 -mfma -ffp-contract=fast`, fused multiply-add breaks `orient(a, b, c) = -orient(a, c, b)` because $x y - z w$ contracts asymmetrically as $\operatorname{fma}(x, y, -z w)$.
3. **Structural truss and shallow-arch buckling (`K_T` tangent-stiffness inertia).** As axial load approaches the snap-through or bifurcation load $\lambda \to \lambda_{\mathrm{crit}}$, floating-point $LDL^\top$ factorisation reports both silent *false-safe* verdicts (declaring an unstable structure positive-definite) and silent *false-collapse* verdicts.

This certificate packages a zero-heap C11 three-tier guard (`c/equivariant_dekker_guard.{h,c}`), two independent zero-shared-code exact oracles (pure Python `Fraction`/`int` and zero-float, zero-`<math.h>`, zero-`-lm` C11 multi-word integers), a 4,000-instance empirical evaluation with matched well-conditioned controls, a 15-mutant adversarial test suite, and 35 Pure-`Init` Lean `4.36.0` soundness certificates verified under `leanchecker --fresh` with axioms restricted to `{propext}`.

---

## Prior Art and Scope Boundary

Getting novelty accounting straight matters here, because adaptive geometric arithmetic has a deep literature:

- **Established prior art (`N0`).** Adaptive exact geometric predicates (`orient2d`, `orient3d`) and floating-point expansion arithmetic are due to Shewchuk (1997). Error-free transformations (`TwoProd`, `TwoSum`) and compensated summation/dot products go back to Dekker (1971), Knuth (1997), and Ogita–Rump–Oishi (2005). Static and semi-static bounding-box orientation filters are established in Meyer–Pion (2008). Floating-point failure modes in planar geometric algorithms are analysed in Kettner, Mehlhorn, Pion, Schirra, and Yap (2008). Backward error bounds for Cholesky and $LDL^\top$ factorisation follow Higham (2002), and fraction-free exact elimination follows Bareiss (1968).
- **What is new in this certificate (`N1`).** One unified three-tier Wilkinson-tube operator and canonical-order FMA-equivariant Dekker implementation spanning all three physical settings — 2D blueprint takeoff/winding, 3D CNC/STL coplanarity, and symmetric truss tangent-stiffness inertia — with:
  1. explicit canonical lexicographic input sorting before Dekker `fma`-based double-double evaluation so exact permutation antisymmetry holds under both `-ffp-contract=off` and `-mfma -ffp-contract=fast`;
  2. fail-closed Tier-0 semi-static bounding-box guards rejecting non-finite determinants, overflowed `±inf`, and negative/`NaN` thresholds;
  3. a stack-allocated exact Bareiss symmetric congruence oracle (handling singular and zero-diagonal $2\times 2$ blocks via unimodular congruence) paired with a Weyl-perturbation SPD fast path and Rayleigh-quotient buckling witness; and
  4. 35 Pure-`Init` Lean `4.36.0` soundness certificates covering determinant equivariance, canonical-order antisymmetry, sharp Wilkinson-tube sign sufficiency, and exact $2\times 2$ / $3\times 3$ Sylvester-Bareiss stiffness inertia, audited to `axioms ⊆ {propext}` with `leanchecker --fresh`.

---

## Architecture of the Three-Tier Guard

Each predicate routes through the cheapest tier that carries a rigorous sign certificate, failing closed on `NaN`, `±inf`, or malformed inputs:

| Tier | Operation | Cost / Memory | Exact Guarantee |
|---|---|---|---|
| **Tier 0a** (semi-static bbox) | Raw binary64 `det` checked against precomputed `bbox_eps(L_max)` with fail-closed `0 <= bbox_eps < |det| < +inf` and out-of-line `EDG_COLD` fallback | 1–2 compares on `|det|`; zero heap | Exact sign outside static tube; falls back on non-finite or overflowed `det` |
| **Tier 0b** (dynamic Wilkinson tube) | Dynamic permanent error bound (`5u`, `10u`, `4u`) for `orient2d`/`orient3d`/`det2x2`; Weyl $LDL^\top$ residual margin + negative Rayleigh witness for $K_T$ | Zero heap; zero sorting outside tube | Exact sign / SPD / buckling verdict whenever residual strictly beats backward error |
| **Tier 1** (FMA-equivariant Dekker) | Canonical lexicographic vertex sorting with permutation parity + hardware `fma` `TwoProd` / Knuth `TwoSum` double-double evaluation | ~106-bit significand; zero heap | Exact $S_3$ / $S_4$ permutation antisymmetry even under `-O3 -mfma -ffp-contract=fast` |
| **Tier 2** (exact multi-word integer) | Exact IEEE-754 dyadic mantissa/exponent decoding into fixed stack-allocated multi-word integers; fraction-free Bareiss symmetric congruence for $K_T$ (`n <= 8`) | Zero heap; zero `-lm` dependency in oracle | Exact sign over $\mathbb{R}$ for the given binary64 inputs; exact Sylvester inertia `(n_pos, n_zero, n_neg)` |

---

## Empirical Results (`N = 4,000` Instances + Controls)

Every instance is evaluated against two completely separate exact oracles (`python/exact_oracle.py` using `fractions.Fraction`/`int` and `c/exact_oracle.c` using zero floats, zero `<math.h>`, and zero `-lm`), plus the C11 guard compiled under `-ffp-contract=off`, `-mfma -ffp-contract=fast`, and `-fsanitize=address,undefined`. All five verdict streams agree byte-for-byte across all 4,000 records:

- Exact oracle stream SHA-256 (Python, C11 `-O2`, C11 ASan/UBSan): `297c122ba71703c13a49ebb97e981af8ce51d9daf93cd0ebf7fa73dd8f08331c`
- Guard verdict stream SHA-256 (Expected, C11 strict, C11 FMA, C11 ASan/UBSan): `887eb1da1d9353312d704a092aa70cceced7b3cb8890558a80e4a91c4a380883`

### Domain 1: Architectural Blueprint & 2D CNC Polygon Takeoff (`orient2d`, `1,200` cliffs + `300` controls)

Coordinates span three drafting families (`400` near-collinear cliffs + `100` matched well-conditioned controls each): integer Pythagorean roof pitches ($\mathbb{Z}$), $45^\circ$ rotations in $\mathbb{Q}(\sqrt{2})$, and $15^\circ$/$30^\circ$ rotations in $\mathbb{Q}(\sqrt{2}, \sqrt{3})$.

| Method | Cliff Sign Flips (`/1200`) | Cliff Antisym Breaks (`/1200`) | Self-Int / Clip Err | Ear-Clip Folds | Winding Err | Shared-Wall Defect | Area Err (`mean / med / max`) | Controls (`/300`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Raw binary64 (`-ffp-contract=off`) | 204 | 217 | 106 / 106 | 204 | 289 | 281 | 27.2% / 33.3% / 66.7% | 0 |
| Raw binary64 (`-mfma -ffp-contract=fast`) | 204 | **332** | 106 / 106 | 204 | 258 | 181 | 27.2% / 33.3% / 66.7% | 0 |
| **Equivariant Dekker Guard** (strict & FMA) | **0** | **0** | **0 / 0** | **0** | **0** | **0** | **0.0% / 0.0% / 0.0%** | **0** |

Turning on FMA contraction increases permutation-antisymmetry failures by **53%** (`217 -> 332`, jumping from `65` to `180` on the integer Pythagorean subfamily alone). Guard tier usage: `300/300` Tier 0 on well-conditioned controls; `[375, 762, 63]` across Tiers `[0, 1, 2]` on cliffs.

### Domain 2: 3D STL Miter-Joint Coplanarity & CNC Gouge Detection (`orient3d`, `1,200` cliffs + `300` controls)

Six hundred near-coplanar STL miter facets plus 600 graze-level CNC tool-clearance tetrahedra (`300` true gouges, `300` safe clearances) and `300` well-conditioned controls.

| Method | Cliff Sign Flips (`/1200`) | Cliff Antisym Breaks (`/1200`) | CNC Gouge False-Neg (`/300`) | CNC Gouge False-Pos (`/300`) | Controls (`/300`) |
|---|---:|---:|---:|---:|---:|
| Raw binary64 (`-ffp-contract=off`) | 122 | 210 | 8 | 9 | 0 |
| Raw binary64 (`-mfma -ffp-contract=fast`) | 93 | 114 | 5 | 11 | 0 |
| **Equivariant Dekker Guard** (strict & FMA) | **0** | **0** | **0** | **0** | **0** |

In CNC toolpath verification, a gouge false-negative means the software clears a toolpath that cuts into the part (`8/300` strict, `5/300` FMA, `0/300` guarded). Guard tier usage: `300/300` Tier 0 on controls; `[0, 1186, 14]` across Tiers `[0, 1, 2]` on cliffs.

### Domain 3: Structural Truss & Shallow-Arch Buckling (`K_T` Inertia, `800` cliffs + `200` controls)

Four structural families (`200` near-critical cliffs + `50` controls each; `410` true stable, `390` true unstable): 2D shallow von Mises snap-through arch ($2\times 2$), 3D von Mises tripod ($3\times 3$), Pratt roof truss ($4\times 4$), and Howe roof truss ($6\times 6$).

| Method | Silent False-Safe (Dangerous) | Silent False-Collapse | False-Critical | Total SPD-Decision Errors (`/800`) | Controls (`/200`) |
|---|---:|---:|---:|---:|---:|
| Raw binary64 $LDL^\top$ (`-ffp-contract=off`) | 18 (`2/5/8/3`) | 49 (`11/13/20/5`) | 22 | 67 (`89` ternary) | 0 |
| Raw binary64 $LDL^\top$ (`-mfma -ffp-contract=fast`) | **28** (`10/5/9/4`) | 38 (`4/13/17/4`) | 3 | 66 (`69` ternary) | 0 |
| **Equivariant Dekker Guard** (strict & FMA) | **0** | **0** | **0** | **0** | **0** |

Per-family breakdown `(2D arch / 3D tripod / 4x4 Pratt / 6x6 Howe)` shows FMA shifting 2D shallow-arch errors heavily toward silent false-safe verdicts (`2 -> 10`). Guard tier usage: `200/200` Tier 0 on controls; `14` Tier 0 and `786` Tier 2 on near-critical cliffs.

### Exact Holm-Bonferroni Significance Across All Three Domains

All 11 preregistered exact two-sided McNemar and Fisher tests clear $p_{\mathrm{Holm}} < 2.3 \times 10^{-7}$:

| Test | Raw $p$-value | Holm-adjusted $p$-value |
|---|---:|---:|
| D1 FMA antisymmetry breaks vs Guard (McNemar) | $1.14 \times 10^{-100}$ | $1.26 \times 10^{-99}$ |
| D1 strict / FMA flips vs Guard (McNemar) | $3.89 \times 10^{-62}$ | $3.89 \times 10^{-61}$ |
| D1 cliff vs control failure rate, FMA (Fisher) | $3.62 \times 10^{-22}$ | $1.81 \times 10^{-21}$ |
| D2 strict flips vs Guard (McNemar) | $1.88 \times 10^{-37}$ | $1.50 \times 10^{-36}$ |
| D2 FMA antisymmetry breaks vs Guard (McNemar) | $4.81 \times 10^{-35}$ | $3.37 \times 10^{-34}$ |
| D2 FMA flips vs Guard (McNemar) | $1.01 \times 10^{-28}$ | $6.06 \times 10^{-28}$ |
| D2 cliff vs control failure rate, FMA (Fisher) | $4.60 \times 10^{-10}$ | $9.20 \times 10^{-10}$ |
| D3 strict SPD errors vs Guard (McNemar) | $6.78 \times 10^{-21}$ | $2.71 \times 10^{-20}$ |
| D3 FMA SPD errors vs Guard (McNemar) | $1.36 \times 10^{-20}$ | $4.07 \times 10^{-20}$ |
| D3 cliff vs control error rate, FMA (Fisher) | $2.29 \times 10^{-7}$ | $2.29 \times 10^{-7}$ |

---

## C11 Production Kernel Latency (`100,000` Indexed CAD/STL Predicates)

Measured over `25` interleaved order-rotated passes against a branchless raw IEEE-754 baseline on `32,768`-vertex indexed CAD/STL buffers (`0` flips, `0` antisymmetry breaks, `0.000%` escalation across all `100,000` predicates):

| Predicate & Build | Raw binary64 (ns) | Semi-Static BBox Guard (ns) | Median BBox Overhead (IQR) | Dynamic Tier-0 Guard (ns) | Median Dynamic Overhead |
|---|---:|---:|---:|---:|---:|
| `orient3d` (`-O3 -mfma -ffp-contract=fast`) | 4.696 | 4.798 | **+1.48%** (`-0.74%..+2.55%`) | 6.556 | +38.70% |
| `orient3d` (`-O3 -ffp-contract=off`) | 4.557 | 4.720 | **+3.77%** (`+2.81%..+5.03%`) | 6.410 | +40.23% |
| `orient2d` (`-O3 -mfma -ffp-contract=fast`) | 2.393 | 2.636 | **+10.41%** (`+7.66%..+13.53%`) | 2.930 | +23.03% |
| `orient2d` (`-O3 -ffp-contract=off`) | 2.389 | 2.685 | **+12.42%** (`+10.65%..+14.45%`) | 2.859 | +19.14% |

Notice the genuine trade-off exposed by our mutation tests: `orient3d` sits well under $4\%$ overhead (`+1.48%` FMA, `+3.77%` strict), while `orient2d` sits right at `+10.41%` FMA / `+12.42%` strict — an absolute delta of `0.24–0.30 ns` per predicate. That extra quarter-nanosecond is the explicit cost of enforcing fail-closed protection against untrusted `±inf` determinants and malformed `bbox_eps` (`!(adet < HUGE_VAL) || !(bbox_eps >= 0.0)`), without which a malicious `±inf` vertex slips past a naive `fabs(det) > bbox_eps` check. On dynamic zero-assumption calls (no mesh bounding box), computing the permanent bound adds `+19%..+40%` while remaining branch-free outside the tube.

---

## Pure-`Init` Lean `4.36.0` Soundness Certificates (`35` Theorems)

`lean/EquivariantDekkerCerts.lean` formalises the exact algebraic core over `Int` with zero external packages (Pure-`Init`), zero warnings, zero `sorry`/`axiom`/`native_decide`, and every exported theorem audited in `lean/VerifyAxioms.lean` to **`axioms ⊆ {propext}`** (33 theorems using only `[propext]`, 2 sharpness witnesses using zero axioms; zero `Quot.sound`, zero `Classical.choice`). Both `EquivariantDekkerCerts` and `VerifyAxioms` pass `leanchecker --fresh` with exit code `0`.

| Section | Exported Theorems (`35` total) | What is Proved |
|---|---|---|
| **1. `det2` & Dekker EFT** (`6`) | `det2_row_swap`, `det2_col_swap`, `det2_transpose`, `det2_row_add`, `dekker_two_prod_det2_exact`, `dekker_two_prod_row_swap` | Exact $2\times 2$ alternating identities and exactness/antisymmetry of error-free `TwoProd` splitting |
| **2. `orient2d` & Canonical Equivariance** (`9`) | `orient2d_swap_ab`, `orient2d_swap_bc`, `orient2d_swap_ac`, `orient2d_cyclic`, `orient2d_translation_invariant`, `canonEval2_swap_ab`, `canonEval2_swap_bc`, `canonEval2_cyclic`, `canonEval2_exact_agrees` | Complete $S_3$ equivariance of canonical-order evaluation (`canonEval2`) for *any* approximate evaluator `eval`, plus exact agreement when `eval` is exact |
| **3. `orient3d` Alternating & Translation** (`4`) | `orient3d_swap_ab`, `orient3d_swap_bc`, `orient3d_swap_cd`, `orient3d_translation_invariant` | Adjacent transpositions generating $S_4$ and rigid-translation invariance of the $3\times 3$ tetrahedral determinant |
| **4. Wilkinson-Tube Sign Sufficiency** (`5`) | `wilkinson_tube_sign_sound`, `wilkinson_tube_sharpness_witness`, `wilkinson_tube_factor2_acceptance`, `wilkinson_tube_factor2_sharpness`, `adaptiveGuard3_sound` | Exact margin sufficiency (`|approx| > err -> sign(approx) = sign(exact)`), tightness of the strict inequality, factor-2 Tier-0 acceptance threshold, and end-to-end 3-tier adaptive guard soundness |
| **5. Sylvester-Bareiss Stiffness & von Mises Snap-Through** (`11`) | `sym2_completion_identity`, `sym2_spd_sufficient`, `sym2_buckling_witness`, `sym2_critical_nullmode`, `bareiss3_sylvester_identity`, `sym3_bareiss_completion_identity`, `sym3_spd_sufficient`, `sym3_buckling_witness`, `sym3_critical_nullmode`, `von_mises_shallow_snap_precedes_sway`, `bar_material_stiffness_psd` | Exact $2\times 2$ and $3\times 3$ fraction-free Bareiss-Sylvester quadratic-form completions, SPD sufficiency, explicit negative-energy buckling witnesses, critical nullmodes, shallow-arch snap-through precedence (`h < L => 2h^2 < 2L^2`), and axial bar material stiffness PSD |

---

## Honest Caveats and Scope Limits

1. **Upstream coordinate rounding drift.** The C11 guard guarantees exact signs for the *IEEE-754 binary64 coordinates it receives*. When drafting vertices are first rounded from irrational algebraic fields ($\mathbb{Q}(\sqrt{2})$ or $\mathbb{Q}(\sqrt{2}, \sqrt{3})$) into `double`, the rounding itself can move a vertex across a line before any predicate runs (`223/400` cliffs in $\mathbb{Q}(\sqrt{2})$ and `226/400` in $\mathbb{Q}(\sqrt{2}, \sqrt{3})$; `0/100` on well-conditioned controls). Eliminating upstream drift requires keeping symbolic or exact rational coordinates through the geometry kernel, not only at predicate evaluation.
2. **Upstream stiffness-matrix assembly drift.** Similarly, rounding a rational stiffness matrix $K_T(\lambda) \in \mathbb{Q}^{n\times n}$ into binary64 entries before inertia checking shifts stability across zero on `64/800` near-critical cliffs (`0/200` controls). For near-critical bifurcation tracking where assembly error itself exceeds $|\lambda - \lambda_{\mathrm{crit}}|$, $K_T$ should be assembled directly in exact integer or rational arithmetic.
3. **Exact Tier-2 dimension bound.** The stack-allocated C11 Bareiss congruence oracle in `equivariant_dekker_guard.c` is intentionally bounded to `EDG_TRUSS_MAX_N = 8` (`256`-word exact integers, zero `malloc`) for small local truss substructures, shallow arches, and element tangent matrices; larger global finite-element meshes require sparse multi-precision exact factorisation or interval-certified inertia.
4. **Lean bridge scope.** The Lean certificates prove the exact integer algebraic identities, canonical-order equivariance, Wilkinson-tube margin soundness, and Sylvester-Bareiss stiffness inertia theorems. Connecting the C11 bit-level floating-point constants directly to IEEE-754 rounding semantics in Lean is not formalised here; C11 constant adequacy is instead tested empirically across 4,000 cliffs, 100,000 benchmark predicates, and 15 source-level mutations (including weakening every Tier-0 error bound and Weyl margin).

---

## Adversarial Mutation Testing and Verification

`tests/test_mutations.py` compiles 15 targeted source-level mutants of `equivariant_dekker_guard.{h,c}` (weakening every Tier-0 bound, disabling canonical sorting, flipping sort parity, breaking `fma` in `TwoProd`, bypassing Tier-2 exact escalation, weakening the truss Weyl margin, flipping the Rayleigh witness, breaking zero-diagonal Bareiss congruence, and dropping the `±inf` bbox check) and runs 8 adversarial edge suites (`E01..E08`: non-finite fail-closed checks, subnormals and `-0.0`, asymmetric $K_T$ rejection, singular/zero-diagonal inertia, exact Pell witnesses in $\mathbb{Q}(\sqrt{2}, \sqrt{3})$, exhaustive $S_3$/$S_4$ equivariance, static hygiene, and SHA-256 tamper detection). All **15/15 mutants are killed** and **8/8 edge suites pass** across `python3 -I -B`, `python3 -I -O -B`, and `python3 -I -B -W error`.

### Reproducing Everything Locally

```bash
# Full C11 + 3-mode Python parity + 15-mutant suite + SHA256SUMS + 100k benchmark
bash certs/structures/cad-truss-equivariant-dekker/check.sh --with-bench

# Add Lean 4.36.0 build, 35-theorem {propext} axiom audit, and leanchecker --fresh
bash certs/structures/cad-truss-equivariant-dekker/check.sh --with-bench --with-lean
```

---

## References

- E. H. Bareiss (1968), *Sylvester's Identity and Multistep Integer-Preserving Gaussian Elimination*, Mathematics of Computation 22(103), 565–578.
- T. J. Dekker (1971), *A Floating-Point Technique for Extending the Available Precision*, Numerische Mathematik 18, 224–242.
- N. J. Higham (2002), *Accuracy and Stability of Numerical Algorithms*, 2nd ed., SIAM.
- L. Kettner, K. Mehlhorn, S. Pion, S. Schirra, and C. Yap (2008), *Classroom Examples of Robustness Problems in Geometric Computations*, Computational Geometry 40(1), 61–78.
- D. E. Knuth (1997), *The Art of Computer Programming, Vol. 2: Seminumerical Algorithms*, 3rd ed., Addison-Wesley.
- A. Meyer and S. Pion (2008), *FPG: A Code Generator for Fast and Certified Geometric Predicates*, Real Numbers and Computers (RNC 8).
- T. Ogita, S. M. Rump, and S. Oishi (2005), *Accurate Sum and Dot Product*, SIAM Journal on Scientific Computing 26(6), 1955–1988.
- J. R. Shewchuk (1997), *Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric Predicates*, Discrete & Computational Geometry 18, 305–363.
