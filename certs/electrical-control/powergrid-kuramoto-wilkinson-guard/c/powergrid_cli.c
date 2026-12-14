#define _POSIX_C_SOURCE 200809L

#include "exact_oracle.h"
#include "wilkinson_guard.h"

#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/*
 * Standalone ISO C11 driver for:
 *   --batch-eval          : Evaluate G1/G2/G3 matrices (exact oracle, adaptive guard,
 *                           naive binary64 LU / Cholesky / Householder-QL eigvalsh /
 *                           one-sided Jacobi SVD, and raw vs dyadic log10(kappa)).
 *   --bench-dyadic-bareiss: Exact C11 Bareiss bit-width and wall-clock speedup benchmark
 *                           (Global-LCM unscaled vs Dyadic Graded Diagonal Congruence).
 *   --bench-50k           : 50,000-matrix well-conditioned throughput benchmark
 *                           (Adaptive Guard vs bare LU/Cholesky vs eigvalsh/SVD).
 */

static double monotonic_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1e9 + (double)ts.tv_nsec;
}

/* ---------------- Textbook binary64 naive baselines ---------------- */

static int naive_lu_det_sign_dbl(int n, const double *A) {
    double lu[EXACT_MAX_N * EXACT_MAX_N];
    int i, j, k;
    int parity = 1;
    int u_sign = 1;
    double max_entry = 0.0;

    for (i = 0; i < n * n; ++i) {
        double v = fabs(A[i]);
        lu[i] = A[i];
        if (v > max_entry) { max_entry = v; }
    }
    if (max_entry == 0.0) {
        return 0;
    }

    for (k = 0; k < n; ++k) {
        int piv = k;
        double max_abs = fabs(lu[k * n + k]);
        for (i = k + 1; i < n; ++i) {
            double v = fabs(lu[i * n + k]);
            if (v > max_abs) {
                max_abs = v;
                piv = i;
            }
        }
        if (max_abs == 0.0 || !isfinite(max_abs)) {
            return 0;
        }
        if (piv != k) {
            for (j = 0; j < n; ++j) {
                double tmp = lu[k * n + j];
                lu[k * n + j] = lu[piv * n + j];
                lu[piv * n + j] = tmp;
            }
            parity = -parity;
        }
        {
            double diag = lu[k * n + k];
            u_sign *= (diag > 0.0) ? 1 : -1;
            for (i = k + 1; i < n; ++i) {
                double mult = lu[i * n + k] / diag;
                lu[i * n + k] = mult;
                for (j = k + 1; j < n; ++j) {
                    lu[i * n + j] -= mult * lu[k * n + j];
                }
            }
        }
    }
    return parity * u_sign;
}

/*
 * Textbook one-sided Jacobi SVD (Golub & Van Loan Algorithm 8.6.2).
 * Returns singular values sorted descending in s_out[0..n-1] and
 * reports standard LAPACK/NumPy SVD sign classification:
 *   0 if s_min <= n * DBL_EPSILON * s_max, else LU sign.
 */
static void jacobi_svd_values(int n, const double *A, double *s_out) {
    double B[EXACT_MAX_N * EXACT_MAX_N];
    int i, j, k, sweep;
    int max_sweeps = 40;

    memcpy(B, A, (size_t)(n * n) * sizeof(double));

    for (sweep = 0; sweep < max_sweeps; ++sweep) {
        int rotated = 0;
        for (i = 0; i < n - 1; ++i) {
            for (j = i + 1; j < n; ++j) {
                double a_ii = 0.0, a_jj = 0.0, a_ij = 0.0;
                for (k = 0; k < n; ++k) {
                    double bi = B[k * n + i];
                    double bj = B[k * n + j];
                    a_ii += bi * bi;
                    a_jj += bj * bj;
                    a_ij += bi * bj;
                }
                if (fabs(a_ij) <= 1e-15 * sqrt(a_ii * a_jj) + 1e-300) {
                    continue;
                }
                rotated = 1;
                {
                    double tau = (a_jj - a_ii) / (2.0 * a_ij);
                    double t = (tau >= 0.0) ? (1.0 / (tau + sqrt(1.0 + tau * tau)))
                                            : (-1.0 / (-tau + sqrt(1.0 + tau * tau)));
                    double c = 1.0 / sqrt(1.0 + t * t);
                    double s = t * c;
                    for (k = 0; k < n; ++k) {
                        double bi = B[k * n + i];
                        double bj = B[k * n + j];
                        B[k * n + i] = c * bi - s * bj;
                        B[k * n + j] = s * bi + c * bj;
                    }
                }
            }
        }
        if (!rotated) {
            break;
        }
    }

    for (j = 0; j < n; ++j) {
        double norm2 = 0.0;
        for (k = 0; k < n; ++k) {
            double v = B[k * n + j];
            norm2 += v * v;
        }
        s_out[j] = sqrt(norm2);
    }

    /* Sort descending */
    for (i = 0; i < n - 1; ++i) {
        for (j = i + 1; j < n; ++j) {
            if (s_out[j] > s_out[i]) {
                double tmp = s_out[i];
                s_out[i] = s_out[j];
                s_out[j] = tmp;
            }
        }
    }
}

static int naive_svd_det_sign_and_cond(
    int n,
    const double *A,
    int *out_svd_sign,
    double *out_log10_kappa
) {
    double s[EXACT_MAX_N];
    double s_max, s_min, tol;
    int lu_s;

    jacobi_svd_values(n, A, s);
    s_max = s[0];
    s_min = s[n - 1];
    lu_s = naive_lu_det_sign_dbl(n, A);

    if (s_max <= 0.0 || !isfinite(s_max)) {
        *out_svd_sign = 0;
        *out_log10_kappa = 99.0;
        return 0;
    }
    if (s_min <= 0.0 || !isfinite(s_min)) {
        *out_log10_kappa = 99.0;
    } else {
        double ratio = s_max / s_min;
        *out_log10_kappa = isfinite(ratio) ? log10(ratio) : 99.0;
        if (*out_log10_kappa > 99.0) {
            *out_log10_kappa = 99.0;
        }
    }

    tol = (double)n * DBL_EPSILON * s_max;
    if (s_min <= tol) {
        *out_svd_sign = 0;
    } else {
        *out_svd_sign = lu_s;
    }
    return 0;
}

static int naive_chol_pd_class_dbl(int n, const double *H) {
    double L[EXACT_MAX_N * EXACT_MAX_N];
    int i, j, k;
    memset(L, 0, (size_t)(n * n) * sizeof(double));
    for (i = 0; i < n; ++i) {
        for (j = 0; j < i; ++j) {
            double sum = H[i * n + j];
            for (k = 0; k < j; ++k) {
                sum -= L[i * n + k] * L[j * n + k];
            }
            L[i * n + j] = sum / L[j * n + j];
        }
        {
            double sum = H[i * n + i];
            for (k = 0; k < i; ++k) {
                sum -= L[i * n + k] * L[i * n + k];
            }
            if (!isfinite(sum) || sum <= 0.0) {
                return -1;
            }
            L[i * n + i] = sqrt(sum);
        }
    }
    return 1;
}

/*
 * Textbook Householder tridiagonalization + implicit QL (EISPACK tred1 / tql1,
 * core symmetric eigensolver behind LAPACK dsyev / NumPy eigvalsh).
 * Returns sorted ascending eigenvalues in evals[0..n-1].
 */
static void householder_ql_eigvalsh(int n, const double *H, double *evals) {
    double A[EXACT_MAX_N * EXACT_MAX_N];
    double d[EXACT_MAX_N];
    double e[EXACT_MAX_N];
    int i, j, k, l, m, iter;

    memcpy(A, H, (size_t)(n * n) * sizeof(double));
    memset(e, 0, (size_t)n * sizeof(double));

    /* Householder reduction to symmetric tridiagonal form (tred1) */
    for (i = n - 1; i >= 1; --i) {
        int l_idx = i - 1;
        double h = 0.0;
        double scale = 0.0;
        if (l_idx > 0) {
            for (k = 0; k <= l_idx; ++k) {
                scale += fabs(A[i * n + k]);
            }
            if (scale == 0.0) {
                e[i] = A[i * n + l_idx];
            } else {
                double f, g;
                for (k = 0; k <= l_idx; ++k) {
                    A[i * n + k] /= scale;
                    h += A[i * n + k] * A[i * n + k];
                }
                f = A[i * n + l_idx];
                g = (f >= 0.0) ? -sqrt(h) : sqrt(h);
                e[i] = scale * g;
                h -= f * g;
                A[i * n + l_idx] = f - g;
                f = 0.0;
                for (j = 0; j <= l_idx; ++j) {
                    double gj = 0.0;
                    for (k = 0; k <= j; ++k) {
                        gj += A[j * n + k] * A[i * n + k];
                    }
                    for (k = j + 1; k <= l_idx; ++k) {
                        gj += A[k * n + j] * A[i * n + k];
                    }
                    e[j] = gj / h;
                    f += e[j] * A[i * n + j];
                }
                {
                    double hh = f / (h + h);
                    for (j = 0; j <= l_idx; ++j) {
                        double fj = A[i * n + j];
                        double gj = e[j] - hh * fj;
                        e[j] = gj;
                        for (k = 0; k <= j; ++k) {
                            A[j * n + k] -= (fj * e[k] + gj * A[i * n + k]);
                        }
                    }
                }
            }
        } else {
            e[i] = A[i * n + l_idx];
        }
        d[i] = h;
    }
    d[0] = 0.0;
    e[0] = 0.0;
    for (i = 0; i < n; ++i) {
        d[i] = A[i * n + i];
    }

    /* Shift e[] down for QL iteration (tql1) */
    for (i = 1; i < n; ++i) {
        e[i - 1] = e[i];
    }
    e[n - 1] = 0.0;

    for (l = 0; l < n; ++l) {
        iter = 0;
        do {
            for (m = l; m < n - 1; ++m) {
                double dd = fabs(d[m]) + fabs(d[m + 1]);
                if (fabs(e[m]) + dd == dd) {
                    break;
                }
            }
            if (m != l) {
                double g, r, s, c, p, b;
                if (++iter > 60) {
                    break;
                }
                g = (d[l + 1] - d[l]) / (2.0 * e[l]);
                r = hypot(g, 1.0);
                g = d[m] - d[l] + e[l] / (g + ((g >= 0.0) ? fabs(r) : -fabs(r)));
                s = 1.0;
                c = 1.0;
                p = 0.0;
                for (i = m - 1; i >= l; --i) {
                    double f = s * e[i];
                    b = c * e[i];
                    r = hypot(f, g);
                    e[i + 1] = r;
                    if (r == 0.0) {
                        d[i + 1] -= p;
                        e[m] = 0.0;
                        break;
                    }
                    s = f / r;
                    c = g / r;
                    g = d[i + 1] - p;
                    r = (d[i] - g) * s + 2.0 * c * b;
                    p = s * r;
                    d[i + 1] = g + p;
                    g = c * r - b;
                }
                if (r == 0.0 && i >= l) {
                    continue;
                }
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        } while (m != l);
    }

    /* Sort eigenvalues ascending */
    for (i = 0; i < n; ++i) {
        evals[i] = d[i];
    }
    for (i = 0; i < n - 1; ++i) {
        for (j = i + 1; j < n; ++j) {
            if (evals[j] < evals[i]) {
                double tmp = evals[i];
                evals[i] = evals[j];
                evals[j] = tmp;
            }
        }
    }
}

static void classify_eigvals(
    int n,
    const double *evals,
    int *out_raw_pd_class,
    int *out_tol_pd_class,
    inertia_t *out_tol_in,
    double *out_log10_kappa
) {
    double max_abs = 0.0;
    double min_abs = DBL_MAX;
    double tol;
    int i;
    int pos = 0, zero = 0, neg = 0;

    for (i = 0; i < n; ++i) {
        double a = fabs(evals[i]);
        if (a > max_abs) { max_abs = a; }
        if (a < min_abs) { min_abs = a; }
    }
    tol = (double)n * DBL_EPSILON * max_abs;

    for (i = 0; i < n; ++i) {
        if (evals[i] > tol) {
            pos++;
        } else if (evals[i] < -tol) {
            neg++;
        } else {
            zero++;
        }
    }

    if (out_raw_pd_class != NULL) {
        if (evals[0] > 0.0) {
            *out_raw_pd_class = 1;
        } else if (evals[0] < 0.0) {
            *out_raw_pd_class = -1;
        } else {
            *out_raw_pd_class = 0;
        }
    }
    if (out_tol_pd_class != NULL) {
        if (neg > 0) {
            *out_tol_pd_class = -1;
        } else if (zero > 0) {
            *out_tol_pd_class = 0;
        } else {
            *out_tol_pd_class = 1;
        }
    }
    if (out_tol_in != NULL) {
        out_tol_in->pos = pos;
        out_tol_in->zero = zero;
        out_tol_in->neg = neg;
    }
    if (out_log10_kappa != NULL) {
        if (max_abs <= 0.0 || min_abs <= 0.0 || !isfinite(max_abs) || !isfinite(min_abs)) {
            *out_log10_kappa = 99.0;
        } else {
            double r = max_abs / min_abs;
            *out_log10_kappa = isfinite(r) ? log10(r) : 99.0;
            if (*out_log10_kappa > 99.0) { *out_log10_kappa = 99.0; }
        }
    }
}

/* Naive binary64 Schur complement J_R = C - B^T A^{-1} B via Doolittle LU solve. */
static int naive_fp64_schur_haynsworth(
    int n1,
    int n2,
    const double *J_sym,
    inertia_t *out_full_in,
    inertia_t *out_top_in,
    inertia_t *out_schur_in,
    int *out_haynsworth_ok
) {
    int n = n1 + n2;
    double A[EXACT_MAX_N * EXACT_MAX_N];
    double lu[EXACT_MAX_N * EXACT_MAX_N];
    double JR[EXACT_MAX_N * EXACT_MAX_N];
    double evals[EXACT_MAX_N];
    int perm[EXACT_MAX_N];
    int i, j, k, c;

    householder_ql_eigvalsh(n, J_sym, evals);
    classify_eigvals(n, evals, NULL, NULL, out_full_in, NULL);

    for (i = 0; i < n1; ++i) {
        for (j = 0; j < n1; ++j) {
            A[i * n1 + j] = J_sym[i * n + j];
            lu[i * n1 + j] = J_sym[i * n + j];
        }
        perm[i] = i;
    }
    householder_ql_eigvalsh(n1, A, evals);
    classify_eigvals(n1, evals, NULL, NULL, out_top_in, NULL);

    /* Partial-pivoting LU on A */
    for (k = 0; k < n1; ++k) {
        int piv = k;
        double max_abs = fabs(lu[k * n1 + k]);
        for (i = k + 1; i < n1; ++i) {
            double v = fabs(lu[i * n1 + k]);
            if (v > max_abs) { max_abs = v; piv = i; }
        }
        if (max_abs == 0.0 || !isfinite(max_abs)) {
            out_schur_in->pos = 0;
            out_schur_in->zero = n2;
            out_schur_in->neg = 0;
            *out_haynsworth_ok = 0;
            return 0;
        }
        if (piv != k) {
            int tp = perm[k];
            perm[k] = perm[piv];
            perm[piv] = tp;
            for (j = 0; j < n1; ++j) {
                double tmp = lu[k * n1 + j];
                lu[k * n1 + j] = lu[piv * n1 + j];
                lu[piv * n1 + j] = tmp;
            }
        }
        for (i = k + 1; i < n1; ++i) {
            double mult = lu[i * n1 + k] / lu[k * n1 + k];
            lu[i * n1 + k] = mult;
            for (j = k + 1; j < n1; ++j) {
                lu[i * n1 + j] -= mult * lu[k * n1 + j];
            }
        }
    }

    /* Solve A X = B column by column, then form J_R = C - B^T X */
    for (i = 0; i < n2; ++i) {
        for (j = 0; j < n2; ++j) {
            JR[i * n2 + j] = J_sym[(n1 + i) * n + (n1 + j)];
        }
    }
    for (c = 0; c < n2; ++c) {
        double y[EXACT_MAX_N];
        double x[EXACT_MAX_N];
        for (i = 0; i < n1; ++i) {
            double sum = J_sym[perm[i] * n + (n1 + c)];
            for (j = 0; j < i; ++j) {
                sum -= lu[i * n1 + j] * y[j];
            }
            y[i] = sum;
        }
        for (i = n1 - 1; i >= 0; --i) {
            double sum = y[i];
            for (j = i + 1; j < n1; ++j) {
                sum -= lu[i * n1 + j] * x[j];
            }
            x[i] = sum / lu[i * n1 + i];
        }
        for (i = 0; i < n2; ++i) {
            double dot = 0.0;
            for (k = 0; k < n1; ++k) {
                dot += J_sym[k * n + (n1 + i)] * x[k];
            }
            JR[i * n2 + c] -= dot;
        }
    }
    /* Symmetrize floating-point J_R */
    for (i = 0; i < n2; ++i) {
        for (j = i + 1; j < n2; ++j) {
            double avg = 0.5 * (JR[i * n2 + j] + JR[j * n2 + i]);
            JR[i * n2 + j] = avg;
            JR[j * n2 + i] = avg;
        }
    }

    householder_ql_eigvalsh(n2, JR, evals);
    classify_eigvals(n2, evals, NULL, NULL, out_schur_in, NULL);

    *out_haynsworth_ok =
        (out_full_in->pos == out_top_in->pos + out_schur_in->pos) &&
        (out_full_in->zero == out_top_in->zero + out_schur_in->zero) &&
        (out_full_in->neg == out_top_in->neg + out_schur_in->neg);
    return 0;
}

/* ---------------- Mode 1: Batch evaluation (--batch-eval) ---------------- */

static int run_batch_eval(void) {
    char tag[32];
    while (scanf("%31s", tag) == 1) {
        if (strcmp(tag, "G1") == 0) {
            int n, i, rc;
            int64_t A[EXACT_MAX_N * EXACT_MAX_N];
            double Ad[EXACT_MAX_N * EXACT_MAX_N];
            double Aeq[EXACT_MAX_N * EXACT_MAX_N];
            int ex_sign = 0, gd_sign = 0, gd_esc = 0, ex_bits = 0, gd_bits = 0;
            int lu_sign = 0, svd_sign = 0, eq_svd_sign = 0;
            double k_raw = 0.0, k_dyad = 0.0;

            if (scanf("%d", &n) != 1 || n <= 0 || n > EXACT_MAX_N) { return 2; }
            for (i = 0; i < n * n; ++i) {
                if (scanf("%" SCNd64, &A[i]) != 1) { return 2; }
                Ad[i] = (double)A[i];
            }

            rc = exact_det_sign_i64(n, A, &ex_sign, &ex_bits);
            if (rc != EXACT_OK) { return 3; }
            rc = guard_det_sign_i64(n, A, &gd_sign, &gd_esc, &gd_bits);
            if (rc != EXACT_OK) { return 4; }
            lu_sign = naive_lu_det_sign_dbl(n, Ad);
            naive_svd_det_sign_and_cond(n, Ad, &svd_sign, &k_raw);
            if (dyadic_equilibrate_dbl(n, Ad, Aeq, NULL) == EXACT_OK) {
                naive_svd_det_sign_and_cond(n, Aeq, &eq_svd_sign, &k_dyad);
            } else {
                k_dyad = k_raw;
            }

            printf("{\"fam\":\"G1\",\"n\":%d,\"exact\":%d,\"guard\":%d,\"esc\":%d,"
                   "\"lu\":%d,\"svd\":%d,\"ex_bits\":%d,\"k_raw\":%.4f,\"k_dyad\":%.4f}\n",
                   n, ex_sign, gd_sign, gd_esc, lu_sign, svd_sign, ex_bits, k_raw, k_dyad);
        } else if (strcmp(tag, "G2") == 0) {
            int n, i, rc;
            int64_t H[EXACT_MAX_N * EXACT_MAX_N];
            double Hd[EXACT_MAX_N * EXACT_MAX_N];
            double Heq[EXACT_MAX_N * EXACT_MAX_N];
            double evals[EXACT_MAX_N], evals_eq[EXACT_MAX_N];
            int ex_cls = 0, gd_cls = 0, gd_esc = 0, ex_bits = 0, gd_bits = 0;
            int chol_cls = 0, eig_raw_cls = 0, eig_tol_cls = 0;
            double k_raw = 0.0, k_dyad = 0.0;

            if (scanf("%d", &n) != 1 || n <= 0 || n > EXACT_MAX_N) { return 2; }
            for (i = 0; i < n * n; ++i) {
                if (scanf("%" SCNd64, &H[i]) != 1) { return 2; }
                Hd[i] = (double)H[i];
            }

            rc = exact_sym_pd_class_i64(n, H, &ex_cls, &ex_bits);
            if (rc != EXACT_OK) { return 3; }
            rc = guard_sym_pd_class_i64(n, H, &gd_cls, &gd_esc, &gd_bits);
            if (rc != EXACT_OK) { return 4; }
            chol_cls = naive_chol_pd_class_dbl(n, Hd);
            householder_ql_eigvalsh(n, Hd, evals);
            classify_eigvals(n, evals, &eig_raw_cls, &eig_tol_cls, NULL, &k_raw);
            if (dyadic_equilibrate_dbl(n, Hd, Heq, NULL) == EXACT_OK) {
                householder_ql_eigvalsh(n, Heq, evals_eq);
                classify_eigvals(n, evals_eq, NULL, NULL, NULL, &k_dyad);
            } else {
                k_dyad = k_raw;
            }

            printf("{\"fam\":\"G2\",\"n\":%d,\"exact\":%d,\"guard\":%d,\"esc\":%d,"
                   "\"chol\":%d,\"eig_raw\":%d,\"eig_tol\":%d,\"ex_bits\":%d,"
                   "\"k_raw\":%.4f,\"k_dyad\":%.4f}\n",
                   n, ex_cls, gd_cls, gd_esc, chol_cls, eig_raw_cls, eig_tol_cls,
                   ex_bits, k_raw, k_dyad);
        } else if (strcmp(tag, "G3") == 0) {
            int n1, n2, n, i, rc;
            int64_t a_num, a_den;
            int64_t J[EXACT_MAX_N * EXACT_MAX_N];
            double Jd[EXACT_MAX_N * EXACT_MAX_N];
            double Jshift[EXACT_MAX_N * EXACT_MAX_N];
            double Jeq[EXACT_MAX_N * EXACT_MAX_N];
            double evals[EXACT_MAX_N], evals_eq[EXACT_MAX_N];
            inertia_t ex_full, ex_top, ex_schur, ex_shift_in;
            inertia_t fp_full, fp_top, fp_schur;
            int ex_hayn = 0, fp_hayn = 0, ex_bits_h = 0, ex_bits_s = 0, gd_bits = 0;
            int ex_cls = 0, gd_cls = 0, gd_esc = 0;
            int chol_cls = 0, eig_raw_cls = 0, eig_tol_cls = 0;
            double k_raw = 0.0, k_dyad = 0.0;
            double shift_dbl;

            if (scanf("%d %d %" SCNd64 " %" SCNd64, &n1, &n2, &a_num, &a_den) != 4) { return 2; }
            n = n1 + n2;
            if (n1 <= 0 || n2 <= 0 || n > EXACT_MAX_N || a_den <= 0) { return 2; }
            for (i = 0; i < n * n; ++i) {
                if (scanf("%" SCNd64, &J[i]) != 1) { return 2; }
                Jd[i] = (double)J[i];
            }

            rc = exact_schur_haynsworth_i64(
                n1, n2, J, &ex_full, &ex_top, &ex_schur, &ex_hayn, &ex_bits_h
            );
            if (rc != EXACT_OK) { return 3; }

            naive_fp64_schur_haynsworth(n1, n2, Jd, &fp_full, &fp_top, &fp_schur, &fp_hayn);

            rc = exact_sym_shift_class_i64(n, J, a_num, a_den, &ex_cls, &ex_shift_in, &ex_bits_s);
            if (rc != EXACT_OK) { return 4; }
            rc = guard_sym_shift_class_i64(n, J, a_num, a_den, &gd_cls, &gd_esc, &gd_bits);
            if (rc != EXACT_OK) { return 5; }

            shift_dbl = (double)a_num / (double)a_den;
            for (i = 0; i < n * n; ++i) {
                Jshift[i] = Jd[i];
            }
            for (i = 0; i < n; ++i) {
                Jshift[i * n + i] += shift_dbl;
            }
            chol_cls = naive_chol_pd_class_dbl(n, Jshift);
            householder_ql_eigvalsh(n, Jshift, evals);
            classify_eigvals(n, evals, &eig_raw_cls, &eig_tol_cls, NULL, &k_raw);
            if (dyadic_equilibrate_dbl(n, Jshift, Jeq, NULL) == EXACT_OK) {
                householder_ql_eigvalsh(n, Jeq, evals_eq);
                classify_eigvals(n, evals_eq, NULL, NULL, NULL, &k_dyad);
            } else {
                k_dyad = k_raw;
            }

            printf("{\"fam\":\"G3\",\"n1\":%d,\"n2\":%d,\"exact\":%d,\"guard\":%d,\"esc\":%d,"
                   "\"chol\":%d,\"eig_raw\":%d,\"eig_tol\":%d,"
                   "\"ex_hayn\":%d,\"fp_hayn\":%d,"
                   "\"ex_in\":[%d,%d,%d],\"ex_top\":[%d,%d,%d],\"ex_schur\":[%d,%d,%d],"
                   "\"ex_bits\":%d,\"k_raw\":%.4f,\"k_dyad\":%.4f}\n",
                   n1, n2, ex_cls, gd_cls, gd_esc, chol_cls, eig_raw_cls, eig_tol_cls,
                   ex_hayn, fp_hayn,
                   ex_full.pos, ex_full.zero, ex_full.neg,
                   ex_top.pos, ex_top.zero, ex_top.neg,
                   ex_schur.pos, ex_schur.zero, ex_schur.neg,
                   (ex_bits_h > ex_bits_s ? ex_bits_h : ex_bits_s),
                   k_raw, k_dyad);
        } else if (strcmp(tag, "END") == 0) {
            break;
        } else {
            return 9;
        }
    }
    return 0;
}

/* ---------------- Mode 2: Dyadic Congruence vs Global-LCM Bareiss Benchmark ---------------- */

static int run_bench_dyadic_bareiss(void) {
    char kind[16];
    char tok[2048];
    int n, reps, i, r, rc;
    static bigint_t A_unscaled[EXACT_MAX_N * EXACT_MAX_N];
    static bigint_t A_dyadic[EXACT_MAX_N * EXACT_MAX_N];

    while (scanf("%15s", kind) == 1) {
        if (strcmp(kind, "END") == 0) {
            break;
        }
        if (scanf("%d %d", &n, &reps) != 2 || n <= 0 || n > EXACT_MAX_N || reps <= 0) {
            return 2;
        }
        for (i = 0; i < n * n; ++i) {
            if (scanf("%2047s", tok) != 1) { return 2; }
            if (bi_from_decimal(&A_unscaled[i], tok) != BI_OK) { return 3; }
        }
        for (i = 0; i < n * n; ++i) {
            if (scanf("%2047s", tok) != 1) { return 2; }
            if (bi_from_decimal(&A_dyadic[i], tok) != BI_OK) { return 3; }
        }

        if (strcmp(kind, "DET") == 0) {
            int s_un = 0, s_dy = 0, b_un = 0, b_dy = 0;
            double t0, t1, t2, us_un, us_dy;
            t0 = monotonic_ns();
            for (r = 0; r < reps; ++r) {
                rc = exact_det_sign_bi(n, A_unscaled, &s_un, &b_un);
                if (rc != EXACT_OK) { return 4; }
            }
            t1 = monotonic_ns();
            for (r = 0; r < reps; ++r) {
                rc = exact_det_sign_bi(n, A_dyadic, &s_dy, &b_dy);
                if (rc != EXACT_OK) { return 5; }
            }
            t2 = monotonic_ns();
            if (s_un != s_dy) {
                fprintf(stderr, "MISMATCH DET unscaled=%d dyadic=%d\n", s_un, s_dy);
                return 6;
            }
            us_un = (t1 - t0) / (1000.0 * (double)reps);
            us_dy = (t2 - t1) / (1000.0 * (double)reps);
            printf("{\"kind\":\"DET\",\"n\":%d,\"sign\":%d,\"bits_unscaled\":%d,\"bits_dyadic\":%d,"
                   "\"us_unscaled\":%.3f,\"us_dyadic\":%.3f,\"speedup\":%.3f}\n",
                   n, s_un, b_un, b_dy, us_un, us_dy, (us_dy > 0.0 ? us_un / us_dy : 0.0));
        } else if (strcmp(kind, "SYM") == 0) {
            inertia_t in_un, in_dy;
            int b_un = 0, b_dy = 0;
            double t0, t1, t2, us_un, us_dy;
            t0 = monotonic_ns();
            for (r = 0; r < reps; ++r) {
                rc = exact_sym_inertia_bi(n, A_unscaled, &in_un, &b_un);
                if (rc != EXACT_OK) { return 4; }
            }
            t1 = monotonic_ns();
            for (r = 0; r < reps; ++r) {
                rc = exact_sym_inertia_bi(n, A_dyadic, &in_dy, &b_dy);
                if (rc != EXACT_OK) { return 5; }
            }
            t2 = monotonic_ns();
            if (in_un.pos != in_dy.pos || in_un.zero != in_dy.zero || in_un.neg != in_dy.neg) {
                fprintf(stderr, "MISMATCH SYM inertia\n");
                return 6;
            }
            us_un = (t1 - t0) / (1000.0 * (double)reps);
            us_dy = (t2 - t1) / (1000.0 * (double)reps);
            printf("{\"kind\":\"SYM\",\"n\":%d,\"in\":[%d,%d,%d],\"bits_unscaled\":%d,\"bits_dyadic\":%d,"
                   "\"us_unscaled\":%.3f,\"us_dyadic\":%.3f,\"speedup\":%.3f}\n",
                   n, in_un.pos, in_un.zero, in_un.neg, b_un, b_dy, us_un, us_dy,
                   (us_dy > 0.0 ? us_un / us_dy : 0.0));
        } else {
            return 9;
        }
    }
    return 0;
}

/* ---------------- Mode 3: 50,000-Matrix Well-Conditioned C11 Throughput Benchmark ---------------- */

static uint64_t xorshift64(uint64_t *state) {
    uint64_t x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

static int run_bench_50k(void) {
    enum { N_MAT = 10, POOL = 256, N_CALLS = 50000 };
    static int64_t det_pool_i64[POOL][N_MAT * N_MAT];
    static double det_pool_dbl[POOL][N_MAT * N_MAT];
    static int64_t sym_pool_i64[POOL][N_MAT * N_MAT];
    static double sym_pool_dbl[POOL][N_MAT * N_MAT];
    int det_truth[POOL];
    int sym_truth[POOL];
    uint64_t rng = 0x50474B5552414D4FULL;
    int p, i, j, idx;
    volatile int64_t sink = 0;

    /* Build deterministic pool of 256 well-conditioned IEEE-like AC Jacobians & Kuramoto Hessians. */
    for (p = 0; p < POOL; ++p) {
        int want_indef = (p % 4 == 3); /* 75% stable PD, 25% well-conditioned unstable indefinite */
        int64_t *D = det_pool_i64[p];
        int64_t *H = sym_pool_i64[p];
        int ex_s = 0, ex_c = 0;

        memset(D, 0, sizeof(det_pool_i64[p]));
        memset(H, 0, sizeof(sym_pool_i64[p]));

        /* Coupled meshed Laplacian + off-diagonal power-flow coupling */
        for (i = 0; i < N_MAT; ++i) {
            int64_t row_sum_h = 0;
            int64_t row_sum_d = 0;
            for (j = i + 1; j < N_MAT; ++j) {
                if ((j == i + 1) || ((i + j) % 3 == 0)) {
                    int64_t w = 20 + (int64_t)(xorshift64(&rng) % 40);
                    int64_t g = 1 + (int64_t)(xorshift64(&rng) % 5);
                    H[i * N_MAT + j] = -w;
                    H[j * N_MAT + i] = -w;
                    D[i * N_MAT + j] = -w + g;
                    D[j * N_MAT + i] = -w - g;
                }
            }
            for (j = 0; j < N_MAT; ++j) {
                if (i != j) {
                    row_sum_h += -H[i * N_MAT + j];
                    row_sum_d += llabs(D[i * N_MAT + j]);
                }
            }
            /* Grounding to slack bus + bus voltage stiffness */
            H[i * N_MAT + i] = row_sum_h + 30 + (int64_t)(xorshift64(&rng) % 25);
            D[i * N_MAT + i] = row_sum_d + 40 + (int64_t)(xorshift64(&rng) % 30);
        }

        if (want_indef) {
            /* Flip a corridor strongly past pi/2 so H is well-conditioned strictly indefinite */
            int64_t neg_w = -(H[0] + H[N_MAT + 1] + 50);
            H[1] = -neg_w;
            H[N_MAT] = -neg_w;
            H[0] += neg_w;
            H[N_MAT + 1] += neg_w;
            /* Negate first row of D so det(D) flips cleanly */
            for (j = 0; j < N_MAT; ++j) {
                D[j] = -D[j];
            }
        }

        for (i = 0; i < N_MAT * N_MAT; ++i) {
            det_pool_dbl[p][i] = (double)D[i];
            sym_pool_dbl[p][i] = (double)H[i];
        }
        if (exact_det_sign_i64(N_MAT, D, &ex_s, NULL) != EXACT_OK) { return 3; }
        if (exact_sym_pd_class_i64(N_MAT, H, &ex_c, NULL) != EXACT_OK) { return 4; }
        det_truth[p] = ex_s;
        sym_truth[p] = ex_c;
    }

    /* Warmup */
    for (p = 0; p < POOL; ++p) {
        int s = 0, esc = 0;
        (void)guard_det_sign_i64(N_MAT, det_pool_i64[p], &s, &esc, NULL);
        (void)guard_sym_pd_class_i64(N_MAT, sym_pool_i64[p], &s, &esc, NULL);
    }

    {
        double t0, t1;
        double ns_lu, ns_gd_det, ns_svd;
        double ns_chol, ns_gd_sym, ns_eig;
        int det_esc = 0, det_err = 0, sym_esc = 0, sym_err = 0;
        int64_t acc = 0;

        /* 1. Bare binary64 LU */
        t0 = monotonic_ns();
        for (idx = 0; idx < N_CALLS; ++idx) {
            acc += naive_lu_det_sign_dbl(N_MAT, det_pool_dbl[idx & (POOL - 1)]);
        }
        t1 = monotonic_ns();
        ns_lu = (t1 - t0) / (double)N_CALLS;

        /* 2. Adaptive Wilkinson-Tube Guard (det sign) */
        t0 = monotonic_ns();
        for (idx = 0; idx < N_CALLS; ++idx) {
            int k_idx = idx & (POOL - 1);
            int s = 0, esc = 0;
            (void)guard_det_sign_i64(N_MAT, det_pool_i64[k_idx], &s, &esc, NULL);
            det_esc += esc;
            if (s != det_truth[k_idx]) { det_err++; }
            acc += s;
        }
        t1 = monotonic_ns();
        ns_gd_det = (t1 - t0) / (double)N_CALLS;

        /* 3. Jacobi SVD */
        t0 = monotonic_ns();
        for (idx = 0; idx < N_CALLS; ++idx) {
            int s = 0;
            double kp = 0.0;
            naive_svd_det_sign_and_cond(N_MAT, det_pool_dbl[idx & (POOL - 1)], &s, &kp);
            acc += s;
        }
        t1 = monotonic_ns();
        ns_svd = (t1 - t0) / (double)N_CALLS;

        /* 4. Bare binary64 Cholesky */
        t0 = monotonic_ns();
        for (idx = 0; idx < N_CALLS; ++idx) {
            acc += naive_chol_pd_class_dbl(N_MAT, sym_pool_dbl[idx & (POOL - 1)]);
        }
        t1 = monotonic_ns();
        ns_chol = (t1 - t0) / (double)N_CALLS;

        /* 5. Adaptive Wilkinson-Tube Guard (sym PD / indefinite) */
        t0 = monotonic_ns();
        for (idx = 0; idx < N_CALLS; ++idx) {
            int k_idx = idx & (POOL - 1);
            int c = 0, esc = 0;
            (void)guard_sym_pd_class_i64(N_MAT, sym_pool_i64[k_idx], &c, &esc, NULL);
            sym_esc += esc;
            if (c != sym_truth[k_idx]) { sym_err++; }
            acc += c;
        }
        t1 = monotonic_ns();
        ns_gd_sym = (t1 - t0) / (double)N_CALLS;

        /* 6. Householder-QL eigvalsh */
        t0 = monotonic_ns();
        for (idx = 0; idx < N_CALLS; ++idx) {
            double ev[N_MAT];
            householder_ql_eigvalsh(N_MAT, sym_pool_dbl[idx & (POOL - 1)], ev);
            acc += (ev[0] > 0.0 ? 1 : -1);
        }
        t1 = monotonic_ns();
        ns_eig = (t1 - t0) / (double)N_CALLS;

        sink = acc;
        (void)sink;

        printf("{\"n_calls\":%d,\"matrix_dim\":%d,"
               "\"det\":{\"bare_lu_ns\":%.2f,\"guard_ns\":%.2f,\"svd_ns\":%.2f,"
               "\"guard_vs_lu_ratio\":%.3f,\"svd_vs_guard_speedup\":%.3f,"
               "\"escalations\":%d,\"errors\":%d},"
               "\"sym\":{\"bare_chol_ns\":%.2f,\"guard_ns\":%.2f,\"eigvalsh_ns\":%.2f,"
               "\"guard_vs_chol_ratio\":%.3f,\"eigvalsh_vs_guard_speedup\":%.3f,"
               "\"escalations\":%d,\"errors\":%d}}\n",
               N_CALLS, N_MAT,
               ns_lu, ns_gd_det, ns_svd,
               ns_gd_det / ns_lu, ns_svd / ns_gd_det,
               det_esc, det_err,
               ns_chol, ns_gd_sym, ns_eig,
               ns_gd_sym / ns_chol, ns_eig / ns_gd_sym,
               sym_esc, sym_err);
    }
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "Usage: %s --batch-eval | --bench-dyadic-bareiss | --bench-50k\n", argv[0]);
        return 1;
    }
    if (strcmp(argv[1], "--batch-eval") == 0) {
        return run_batch_eval();
    }
    if (strcmp(argv[1], "--bench-dyadic-bareiss") == 0) {
        return run_bench_dyadic_bareiss();
    }
    if (strcmp(argv[1], "--bench-50k") == 0) {
        return run_bench_50k();
    }
    fprintf(stderr, "Unknown flag: %s\n", argv[1]);
    return 1;
}
