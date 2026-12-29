#include "exact_oracle.h"

/*
 * Strictly zero-float, zero-heap exact linear algebra oracle in ISO C11.
 * Static BSS scratch matrices keep stack frames tiny and avoid dynamic memory.
 */

static bigint_t g_work_a[EXACT_MAX_N][EXACT_MAX_N];
static bigint_t g_work_b[EXACT_MAX_N][EXACT_MAX_N];
static bigint_t g_work_schur[EXACT_MAX_N][EXACT_MAX_N];

static void track_bits(const bigint_t *v, int *max_bits) {
    if (max_bits != NULL) {
        int b = bi_bitlen(v);
        if (b > *max_bits) {
            *max_bits = b;
        }
    }
}

static int run_det_sign_work(int n, bigint_t M[EXACT_MAX_N][EXACT_MAX_N], int *out_sign, int *out_max_bits) {
    bigint_t prev;
    int k, i, j, p;
    int parity = 1;
    int max_b = 0;

    if (n <= 0 || n > EXACT_MAX_N) {
        return EXACT_ERR_DIM;
    }

    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            track_bits(&M[i][j], &max_b);
        }
    }

    bi_from_i64(&prev, 1);

    for (k = 0; k < n; ++k) {
        p = -1;
        for (i = k; i < n; ++i) {
            if (!bi_is_zero(&M[i][k])) {
                p = i;
                break;
            }
        }
        if (p < 0) {
            *out_sign = 0;
            if (out_max_bits != NULL) {
                *out_max_bits = max_b;
            }
            return EXACT_OK;
        }
        if (p != k) {
            for (j = 0; j < n; ++j) {
                bigint_t tmp;
                bi_copy(&tmp, &M[k][j]);
                bi_copy(&M[k][j], &M[p][j]);
                bi_copy(&M[p][j], &tmp);
            }
            parity = -parity;
        }

        for (i = k + 1; i < n; ++i) {
            for (j = k + 1; j < n; ++j) {
                bigint_t t1, t2, num, q;
                int rc;
                rc = bi_mul(&t1, &M[k][k], &M[i][j]);
                if (rc != BI_OK) { return rc; }
                rc = bi_mul(&t2, &M[i][k], &M[k][j]);
                if (rc != BI_OK) { return rc; }
                rc = bi_sub(&num, &t1, &t2);
                if (rc != BI_OK) { return rc; }
                track_bits(&num, &max_b);
                rc = bi_div_exact(&q, &num, &prev);
                if (rc != BI_OK) { return rc; }
                bi_copy(&M[i][j], &q);
                track_bits(&M[i][j], &max_b);
            }
        }
        bi_copy(&prev, &M[k][k]);
    }

    *out_sign = parity * M[n - 1][n - 1].sign;
    if (out_max_bits != NULL) {
        *out_max_bits = max_b;
    }
    return EXACT_OK;
}

int exact_det_sign_bi(int n, const bigint_t *A, int *out_sign, int *out_max_bits) {
    int i, j;
    if (n <= 0 || n > EXACT_MAX_N) {
        return EXACT_ERR_DIM;
    }
    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            bi_copy(&g_work_a[i][j], &A[i * n + j]);
        }
    }
    return run_det_sign_work(n, g_work_a, out_sign, out_max_bits);
}

int exact_det_sign_i64(int n, const int64_t *A, int *out_sign, int *out_max_bits) {
    int i, j;
    if (n <= 0 || n > EXACT_MAX_N) {
        return EXACT_ERR_DIM;
    }
    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            bi_from_i64(&g_work_a[i][j], A[i * n + j]);
        }
    }
    return run_det_sign_work(n, g_work_a, out_sign, out_max_bits);
}

static void sym_swap_rc(int n, bigint_t M[EXACT_MAX_N][EXACT_MAX_N], int a, int b) {
    int idx;
    if (a == b) {
        return;
    }
    for (idx = 0; idx < n; ++idx) {
        bigint_t tmp;
        bi_copy(&tmp, &M[a][idx]);
        bi_copy(&M[a][idx], &M[b][idx]);
        bi_copy(&M[b][idx], &tmp);
    }
    for (idx = 0; idx < n; ++idx) {
        bigint_t tmp;
        bi_copy(&tmp, &M[idx][a]);
        bi_copy(&M[idx][a], &M[idx][b]);
        bi_copy(&M[idx][b], &tmp);
    }
}

/*
 * Unimodular symmetric congruence on active submatrix [k..n-1]:
 *   row[p] += row[q], then col[p] += col[q].
 * Preserves exact Sylvester inertia AND keeps every 2x2 minor of M[k..n-1]
 * divisible by prev_pivot (equivalent to applying diag(I_k, E) to the original
 * integer matrix before elimination).
 */
static int sym_add_rc_active(int n, int k, bigint_t M[EXACT_MAX_N][EXACT_MAX_N], int p, int q, int *max_b) {
    int idx, rc;
    for (idx = k; idx < n; ++idx) {
        bigint_t sum;
        rc = bi_add(&sum, &M[p][idx], &M[q][idx]);
        if (rc != BI_OK) { return rc; }
        bi_copy(&M[p][idx], &sum);
        track_bits(&M[p][idx], max_b);
    }
    for (idx = k; idx < n; ++idx) {
        bigint_t sum;
        rc = bi_add(&sum, &M[idx][p], &M[idx][q]);
        if (rc != BI_OK) { return rc; }
        bi_copy(&M[idx][p], &sum);
        track_bits(&M[idx][p], max_b);
    }
    return EXACT_OK;
}

static int run_sym_inertia_work(
    int n,
    bigint_t M[EXACT_MAX_N][EXACT_MAX_N],
    inertia_t *out_in,
    int *out_max_bits
) {
    bigint_t prev;
    int k, i, j;
    int pos = 0, zero = 0, neg = 0;
    int max_b = 0;

    if (n <= 0 || n > EXACT_MAX_N) {
        return EXACT_ERR_DIM;
    }

    /* Verify exact symmetry and record initial entry bit-width. */
    for (i = 0; i < n; ++i) {
        track_bits(&M[i][i], &max_b);
        for (j = i + 1; j < n; ++j) {
            if (M[i][j].sign != M[j][i].sign || bi_cmp_abs(&M[i][j], &M[j][i]) != 0) {
                return EXACT_ERR_ASYM;
            }
            track_bits(&M[i][j], &max_b);
        }
    }

    bi_from_i64(&prev, 1);

    for (k = 0; k < n; ++k) {
        int piv = -1;
        for (i = k; i < n; ++i) {
            if (!bi_is_zero(&M[i][i])) {
                piv = i;
                break;
            }
        }
        if (piv < 0) {
            /* All remaining diagonals are zero; search for nonzero off-diagonal. */
            int off_p = -1, off_q = -1;
            for (i = k; i < n && off_p < 0; ++i) {
                for (j = i + 1; j < n; ++j) {
                    if (!bi_is_zero(&M[i][j])) {
                        off_p = i;
                        off_q = j;
                        break;
                    }
                }
            }
            if (off_p < 0) {
                zero += (n - k);
                break;
            }
            /* Unimodular congruence creates nonzero diagonal 2 * M[off_p][off_q]. */
            {
                int rc = sym_add_rc_active(n, k, M, off_p, off_q, &max_b);
                if (rc != EXACT_OK) { return rc; }
            }
            piv = off_p;
        }

        if (piv != k) {
            sym_swap_rc(n, M, k, piv);
        }

        /* True Schur pivot is M[k][k] / prev, whose sign is M[k][k].sign * prev.sign. */
        if (M[k][k].sign * prev.sign > 0) {
            pos++;
        } else {
            neg++;
        }

        for (i = k + 1; i < n; ++i) {
            for (j = i; j < n; ++j) {
                bigint_t t1, t2, num, q;
                int rc;
                rc = bi_mul(&t1, &M[k][k], &M[i][j]);
                if (rc != BI_OK) { return rc; }
                rc = bi_mul(&t2, &M[i][k], &M[k][j]);
                if (rc != BI_OK) { return rc; }
                rc = bi_sub(&num, &t1, &t2);
                if (rc != BI_OK) { return rc; }
                track_bits(&num, &max_b);
                rc = bi_div_exact(&q, &num, &prev);
                if (rc != BI_OK) { return rc; }
                bi_copy(&M[i][j], &q);
                if (i != j) {
                    bi_copy(&M[j][i], &q);
                }
                track_bits(&M[i][j], &max_b);
            }
        }
        bi_copy(&prev, &M[k][k]);
    }

    out_in->pos = pos;
    out_in->zero = zero;
    out_in->neg = neg;
    if (out_max_bits != NULL) {
        *out_max_bits = max_b;
    }
    return EXACT_OK;
}

int exact_sym_inertia_bi(int n, const bigint_t *A, inertia_t *out_in, int *out_max_bits) {
    int i, j;
    if (n <= 0 || n > EXACT_MAX_N) {
        return EXACT_ERR_DIM;
    }
    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            bi_copy(&g_work_a[i][j], &A[i * n + j]);
        }
    }
    return run_sym_inertia_work(n, g_work_a, out_in, out_max_bits);
}

int exact_sym_inertia_i64(int n, const int64_t *A, inertia_t *out_in, int *out_max_bits) {
    int i, j;
    if (n <= 0 || n > EXACT_MAX_N) {
        return EXACT_ERR_DIM;
    }
    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            bi_from_i64(&g_work_a[i][j], A[i * n + j]);
        }
    }
    return run_sym_inertia_work(n, g_work_a, out_in, out_max_bits);
}

int exact_sym_pd_class_i64(int n, const int64_t *A, int *out_class, int *out_max_bits) {
    inertia_t in;
    int rc = exact_sym_inertia_i64(n, A, &in, out_max_bits);
    if (rc != EXACT_OK) {
        return rc;
    }
    if (in.neg > 0) {
        *out_class = -1;
    } else if (in.zero > 0) {
        *out_class = 0;
    } else {
        *out_class = 1;
    }
    return EXACT_OK;
}

int exact_sym_shift_class_i64(
    int n,
    const int64_t *H,
    int64_t a_num,
    int64_t a_den,
    int *out_class,
    inertia_t *out_in,
    int *out_max_bits
) {
    bigint_t b_den, b_num;
    inertia_t in;
    int i, j, rc;

    if (n <= 0 || n > EXACT_MAX_N) {
        return EXACT_ERR_DIM;
    }
    if (a_den <= 0) {
        return EXACT_ERR_DEN;
    }
    bi_from_i64(&b_den, a_den);
    bi_from_i64(&b_num, a_num);

    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            bigint_t hij, scaled;
            bi_from_i64(&hij, H[i * n + j]);
            rc = bi_mul(&scaled, &hij, &b_den);
            if (rc != BI_OK) { return rc; }
            if (i == j) {
                rc = bi_add(&g_work_a[i][j], &scaled, &b_num);
                if (rc != BI_OK) { return rc; }
            } else {
                bi_copy(&g_work_a[i][j], &scaled);
            }
        }
    }

    rc = run_sym_inertia_work(n, g_work_a, &in, out_max_bits);
    if (rc != EXACT_OK) {
        return rc;
    }
    if (out_in != NULL) {
        *out_in = in;
    }
    if (in.neg > 0) {
        *out_class = -1;
    } else if (in.zero > 0) {
        *out_class = 0;
    } else {
        *out_class = 1;
    }
    return EXACT_OK;
}

int exact_schur_haynsworth_i64(
    int n1,
    int n2,
    const int64_t *J_sym,
    inertia_t *out_full,
    inertia_t *out_top,
    inertia_t *out_schur,
    int *out_haynsworth_ok,
    int *out_max_bits
) {
    int n = n1 + n2;
    int i, j, k, rc;
    int max_b = 0, b_tmp = 0;
    bigint_t prev;
    inertia_t in_full, in_top, in_schur;

    if (n1 <= 0 || n2 <= 0 || n > EXACT_MAX_N) {
        return EXACT_ERR_DIM;
    }

    /* 1. Exact inertia of full J_sym */
    rc = exact_sym_inertia_i64(n, J_sym, &in_full, &b_tmp);
    if (rc != EXACT_OK) { return rc; }
    if (b_tmp > max_b) { max_b = b_tmp; }

    /* 2. Eliminate leading n1 x n1 block A symmetrically inside full J_sym */
    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            bi_from_i64(&g_work_b[i][j], J_sym[i * n + j]);
        }
    }

    in_top.pos = 0;
    in_top.zero = 0;
    in_top.neg = 0;
    bi_from_i64(&prev, 1);

    for (k = 0; k < n1; ++k) {
        int piv = -1;
        for (i = k; i < n1; ++i) {
            if (!bi_is_zero(&g_work_b[i][i])) {
                piv = i;
                break;
            }
        }
        if (piv < 0) {
            int off_p = -1, off_q = -1;
            for (i = k; i < n1 && off_p < 0; ++i) {
                for (j = i + 1; j < n1; ++j) {
                    if (!bi_is_zero(&g_work_b[i][j])) {
                        off_p = i;
                        off_q = j;
                        break;
                    }
                }
            }
            if (off_p < 0) {
                return EXACT_ERR_SINGULAR_BLOCK;
            }
            rc = sym_add_rc_active(n, k, g_work_b, off_p, off_q, &max_b);
            if (rc != EXACT_OK) { return rc; }
            piv = off_p;
        }
        if (piv != k) {
            sym_swap_rc(n, g_work_b, k, piv);
        }
        if (g_work_b[k][k].sign * prev.sign > 0) {
            in_top.pos++;
        } else {
            in_top.neg++;
        }
        for (i = k + 1; i < n; ++i) {
            for (j = i; j < n; ++j) {
                bigint_t t1, t2, num, q;
                rc = bi_mul(&t1, &g_work_b[k][k], &g_work_b[i][j]);
                if (rc != BI_OK) { return rc; }
                rc = bi_mul(&t2, &g_work_b[i][k], &g_work_b[k][j]);
                if (rc != BI_OK) { return rc; }
                rc = bi_sub(&num, &t1, &t2);
                if (rc != BI_OK) { return rc; }
                track_bits(&num, &max_b);
                rc = bi_div_exact(&q, &num, &prev);
                if (rc != BI_OK) { return rc; }
                bi_copy(&g_work_b[i][j], &q);
                if (i != j) {
                    bi_copy(&g_work_b[j][i], &q);
                }
                track_bits(&g_work_b[i][j], &max_b);
            }
        }
        bi_copy(&prev, &g_work_b[k][k]);
    }

    /*
     * After n1 steps, g_work_b[n1..n-1][n1..n-1] equals prev * (C - B^T A^{-1} B).
     * Multiplying by prev.sign gives |prev| * J_R, which has identical inertia to J_R.
     */
    for (i = 0; i < n2; ++i) {
        for (j = 0; j < n2; ++j) {
            bi_copy(&g_work_schur[i][j], &g_work_b[n1 + i][n1 + j]);
            if (prev.sign < 0) {
                bi_negate(&g_work_schur[i][j]);
            }
        }
    }

    rc = run_sym_inertia_work(n2, g_work_schur, &in_schur, &b_tmp);
    if (rc != EXACT_OK) { return rc; }
    if (b_tmp > max_b) { max_b = b_tmp; }

    *out_full = in_full;
    *out_top = in_top;
    *out_schur = in_schur;
    *out_haynsworth_ok =
        (in_full.pos == in_top.pos + in_schur.pos) &&
        (in_full.zero == in_top.zero + in_schur.zero) &&
        (in_full.neg == in_top.neg + in_schur.neg);
    if (out_max_bits != NULL) {
        *out_max_bits = max_b;
    }
    return EXACT_OK;
}

int exact_dyadic_strip_bi(int n, bigint_t *A, int *out_total_shift_bits) {
    int s[EXACT_MAX_N];
    int i, j, changed, iter, total = 0;

    if (n <= 0 || n > EXACT_MAX_N) {
        return EXACT_ERR_DIM;
    }

    /* Initialize per-row/col upper bound s[i] from min(v_diag/2, min_j v2(A[i,j])). */
    for (i = 0; i < n; ++i) {
        int bound = -1;
        int v_diag = bi_ctz(&A[i * n + i]);
        if (v_diag >= 0) {
            bound = v_diag / 2;
        }
        for (j = 0; j < n; ++j) {
            int v1 = bi_ctz(&A[i * n + j]);
            int v2 = bi_ctz(&A[j * n + i]);
            if (v1 >= 0 && (bound < 0 || v1 < bound)) {
                bound = v1;
            }
            if (v2 >= 0 && (bound < 0 || v2 < bound)) {
                bound = v2;
            }
        }
        s[i] = (bound > 0) ? bound : 0;
    }

    /* Tighten s[i] so s[i] + s[j] <= v2(A[i,j]) for every nonzero entry. */
    for (iter = 0; iter < 4 * n + 4; ++iter) {
        changed = 0;
        for (i = 0; i < n; ++i) {
            for (j = 0; j < n; ++j) {
                int v = bi_ctz(&A[i * n + j]);
                if (v < 0) {
                    continue;
                }
                if (s[i] + s[j] > v) {
                    int excess = s[i] + s[j] - v;
                    if (i == j) {
                        s[i] = v / 2;
                    } else {
                        int d_i, d_j;
                        if (s[i] >= s[j]) {
                            d_i = (s[i] - s[j] >= excess) ? excess : (excess + 1) / 2;
                            if (d_i > s[i]) { d_i = s[i]; }
                            d_j = excess - d_i;
                            if (d_j > s[j]) { d_j = s[j]; d_i = excess - d_j; }
                        } else {
                            d_j = (s[j] - s[i] >= excess) ? excess : (excess + 1) / 2;
                            if (d_j > s[j]) { d_j = s[j]; }
                            d_i = excess - d_j;
                            if (d_i > s[i]) { d_i = s[i]; d_j = excess - d_i; }
                        }
                        s[i] -= d_i;
                        s[j] -= d_j;
                    }
                    changed = 1;
                }
            }
        }
        if (!changed) {
            break;
        }
    }

    for (i = 0; i < n; ++i) {
        total += s[i];
    }

    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            int sh = s[i] + s[j];
            if (sh > 0 && !bi_is_zero(&A[i * n + j])) {
                int rc = bi_rshift_exact(&A[i * n + j], sh);
                if (rc != BI_OK) {
                    return rc;
                }
            }
        }
    }

    if (out_total_shift_bits != NULL) {
        *out_total_shift_bits = total;
    }
    return EXACT_OK;
}
