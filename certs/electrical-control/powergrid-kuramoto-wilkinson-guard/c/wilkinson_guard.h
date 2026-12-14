#ifndef POWERGRID_WILKINSON_GUARD_H
#define POWERGRID_WILKINSON_GUARD_H

#include "exact_oracle.h"
#include <stdint.h>

/*
 * Two-Tier Adaptive Wilkinson-Tube Guard for AC Power-Flow Jacobians and
 * Kuramoto Swing-Equation Hessians.
 *
 * Tier 0 (fast IEEE-754 binary64 certified filter):
 *   - Exact Dyadic Diagonal Congruence D M D (D = diag(2^e_i), zero mantissa rounding).
 *   - Determinant sign: Doolittle LU + O(n^2) Higham-Neumann comparison-matrix bound.
 *   - Symmetric PD / stability: exact negative-diagonal check + Rump shifted Cholesky
 *     (strict PD certificate) + partial-Cholesky certified negative Rayleigh witness
 *     (strict indefiniteness certificate).
 *
 * Tier 1 (exact zero-float C11 Bareiss / Sylvester / Schur fallback):
 *   - Invoked ONLY when Tier 0 cannot prove the matrix strictly clear of the
 *     Wilkinson tube. Guarantees zero silent False-Safe blackout/desync misses
 *     and zero false alarms.
 */

/* Exact determinant sign in {-1, 0, +1}; *out_escalated = 1 iff Tier 1 ran. */
int guard_det_sign_i64(
    int n,
    const int64_t *A,
    int *out_sign,
    int *out_escalated,
    int *out_max_bits
);

/* Exact symmetric PD class in {-1: indefinite, 0: singular PSD, +1: strict PD}. */
int guard_sym_pd_class_i64(
    int n,
    const int64_t *H,
    int *out_class,
    int *out_escalated,
    int *out_max_bits
);

/* Exact diagonal-shift PD class for H + (a_num / a_den) * I (a_den > 0). */
int guard_sym_shift_class_i64(
    int n,
    const int64_t *H,
    int64_t a_num,
    int64_t a_den,
    int *out_class,
    int *out_escalated,
    int *out_max_bits
);

/* Apply exact dyadic diagonal equilibration D M D in binary64 (zero mantissa rounding). */
int dyadic_equilibrate_dbl(int n, const double *M, double *M_out, int *e_out);

#endif /* POWERGRID_WILKINSON_GUARD_H */
