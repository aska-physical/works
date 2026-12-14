#ifndef POWERGRID_EXACT_ORACLE_H
#define POWERGRID_EXACT_ORACLE_H

#include "exact_bigint.h"
#include <stdint.h>

/*
 * Strictly zero-float, zero-heap exact linear algebra oracle in ISO C11:
 *   - Fraction-free Bareiss determinant sign with partial pivoting.
 *   - Fraction-free Bareiss/Sylvester symmetric inertia (pos, zero, neg)
 *     with unimodular congruence pivoting for zero-diagonal hyperbolic blocks.
 *   - Exact cleared-integer Kron/Schur complement extraction and Haynsworth
 *     inertia additivity verification In(J_sym) == In(J_Ptheta) + In(J_R).
 *   - Exact rational diagonal-shift PD certification for H + (a_num/a_den)*I.
 *   - Exact dyadic graded diagonal congruence bit-stripping (D M D, D = diag(2^e_i)).
 */

#define EXACT_MAX_N 24

#define EXACT_OK 0
#define EXACT_ERR_DIM (-10)
#define EXACT_ERR_ASYM (-11)
#define EXACT_ERR_DEN (-12)
#define EXACT_ERR_SINGULAR_BLOCK (-13)

typedef struct {
    int pos;
    int zero;
    int neg;
} inertia_t;

/* General matrix exact determinant sign in {-1, 0, +1} (int64_t input). */
int exact_det_sign_i64(int n, const int64_t *A, int *out_sign, int *out_max_bits);

/* General matrix exact determinant sign in {-1, 0, +1} (bigint_t input). */
int exact_det_sign_bi(int n, const bigint_t *A, int *out_sign, int *out_max_bits);

/* Symmetric matrix exact Sylvester inertia (int64_t input). */
int exact_sym_inertia_i64(int n, const int64_t *A, inertia_t *out_in, int *out_max_bits);

/* Symmetric matrix exact Sylvester inertia (bigint_t input). */
int exact_sym_inertia_bi(int n, const bigint_t *A, inertia_t *out_in, int *out_max_bits);

/*
 * Exact symmetric PD / PSD classification in {-1, 0, +1}:
 *   +1: strictly positive definite (pos == n, zero == 0, neg == 0)
 *    0: singular PSD (neg == 0, zero >= 1)
 *   -1: indefinite / negative (neg >= 1)
 */
int exact_sym_pd_class_i64(int n, const int64_t *A, int *out_class, int *out_max_bits);

/*
 * Exact rational diagonal-shift stability certification for H + (a_num / a_den) * I
 * with a_den > 0. Returns PD class in {-1, 0, +1} and full inertia.
 */
int exact_sym_shift_class_i64(
    int n,
    const int64_t *H,
    int64_t a_num,
    int64_t a_den,
    int *out_class,
    inertia_t *out_in,
    int *out_max_bits
);

/*
 * Exact Kron/Schur complement Haynsworth inertia verification for a symmetric
 * block matrix J_sym = [[A, B], [B^T, C]] of size (n1 + n2) x (n1 + n2).
 * Computes exact In(J_sym), In(A), and In(J_R = C - B^T A^{-1} B) without
 * floats, and sets *out_haynsworth_ok = 1 iff In(J_sym) == In(A) + In(J_R).
 */
int exact_schur_haynsworth_i64(
    int n1,
    int n2,
    const int64_t *J_sym,
    inertia_t *out_full,
    inertia_t *out_top,
    inertia_t *out_schur,
    int *out_haynsworth_ok,
    int *out_max_bits
);

/*
 * Exact dyadic graded diagonal congruence bit-stripping on bigint_t matrices:
 * finds maximal non-negative integer shifts s[i] such that 2^(s[i] + s[j]) divides
 * A[i,j] for all nonzero entries, replacing A[i,j] by A[i,j] >> (s[i] + s[j]).
 * Preserves exact determinant sign and full symmetric Sylvester inertia identically.
 */
int exact_dyadic_strip_bi(int n, bigint_t *A, int *out_total_shift_bits);

#endif /* POWERGRID_EXACT_ORACLE_H */
