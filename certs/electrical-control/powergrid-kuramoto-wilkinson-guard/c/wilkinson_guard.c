#include "wilkinson_guard.h"

#include <float.h>
#include <math.h>
#include <string.h>

/* IEEE-754 binary64 unit roundoff u = 2^-53. */
static const double UNIT_ROUNDOFF = 1.1102230246251565e-16;
/* Exact integer representability limit in IEEE-754 binary64: 2^53. */
static const int64_t INT64_EXACT_FP64_MAX = 9007199254740992LL;

static double gamma_bound(int k) {
    double ku = (double)k * UNIT_ROUNDOFF;
    return ku / (1.0 - ku);
}

int dyadic_equilibrate_dbl(int n, const double *M, double *M_out, int *e_out) {
    int e[EXACT_MAX_N];
    int i, j;

    if (n <= 0 || n > EXACT_MAX_N) {
        return EXACT_ERR_DIM;
    }

    for (i = 0; i < n; ++i) {
        double diag = fabs(M[i * n + i]);
        double ref = diag;
        int exp_val = 0;
        if (ref == 0.0 || !isfinite(ref)) {
            ref = 0.0;
            for (j = 0; j < n; ++j) {
                double a1 = fabs(M[i * n + j]);
                double a2 = fabs(M[j * n + i]);
                if (a1 > ref) { ref = a1; }
                if (a2 > ref) { ref = a2; }
            }
        }
        if (ref > 0.0 && isfinite(ref)) {
            (void)frexp(ref, &exp_val);
            /* Choose integer exponent e[i] = -floor(exp_val / 2) so 2^(2*e[i]) * ref in [0.25, 2.0). */
            e[i] = -(exp_val >= 0 ? (exp_val / 2) : ((exp_val - 1) / 2));
            if (e[i] > 400) { e[i] = 400; }
            if (e[i] < -400) { e[i] = -400; }
        } else {
            e[i] = 0;
        }
        if (e_out != NULL) {
            e_out[i] = e[i];
        }
    }

    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            double v = M[i * n + j];
            double scaled = (v == 0.0) ? 0.0 : ldexp(v, e[i] + e[j]);
            if (!isfinite(scaled)) {
                return -1;
            }
            if (v != 0.0 && fabs(scaled) < 1e-250) {
                return -1;
            }
            M_out[i * n + j] = scaled;
        }
    }
    return EXACT_OK;
}

int guard_det_sign_i64(
    int n,
    const int64_t *A,
    int *out_sign,
    int *out_escalated,
    int *out_max_bits
) {
    double raw[EXACT_MAX_N * EXACT_MAX_N];
    double eq[EXACT_MAX_N * EXACT_MAX_N];
    double lu[EXACT_MAX_N * EXACT_MAX_N];
    int perm[EXACT_MAX_N];
    int i, j, k;
    int any_gt_2p53 = 0;
    int parity = 1;
    int u_sign = 1;

    if (n <= 0 || n > EXACT_MAX_N) {
        return EXACT_ERR_DIM;
    }
    if (out_max_bits != NULL) {
        *out_max_bits = 0;
    }

    for (i = 0; i < n * n; ++i) {
        int64_t v = A[i];
        if (v > INT64_EXACT_FP64_MAX || v < -INT64_EXACT_FP64_MAX) {
            any_gt_2p53 = 1;
        }
        raw[i] = (double)v;
    }

    /* Tier 0 Step 1: exact dyadic diagonal congruence D A D (zero mantissa rounding). */
    if (dyadic_equilibrate_dbl(n, raw, eq, NULL) != EXACT_OK) {
        *out_escalated = 1;
        return exact_det_sign_i64(n, A, out_sign, out_max_bits);
    }

    memcpy(lu, eq, (size_t)(n * n) * sizeof(double));
    for (i = 0; i < n; ++i) {
        perm[i] = i;
    }

    /* Tier 0 Step 2: Partial-pivoting Doolittle LU factorization. */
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
        if (!isfinite(max_abs) || max_abs <= 1e-250) {
            *out_escalated = 1;
            return exact_det_sign_i64(n, A, out_sign, out_max_bits);
        }
        if (piv != k) {
            int tp = perm[k];
            perm[k] = perm[piv];
            perm[piv] = tp;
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
                if (!isfinite(mult)) {
                    *out_escalated = 1;
                    return exact_det_sign_i64(n, A, out_sign, out_max_bits);
                }
                lu[i * n + k] = mult;
                for (j = k + 1; j < n; ++j) {
                    lu[i * n + j] -= mult * lu[k * n + j];
                }
            }
        }
    }

    /*
     * Tier 0 Step 3: O(n^2) Higham-Neumann rigorous nonsingularity & sign bound.
     * By Higham (2002) Theorem 9.3, P*A_eq = L*U + E with |E| <= gamma_{n+2} * |L||U|
     * (+ u*|P*A_eq| if any int64 entry exceeded 2^53).
     * Solving M(L) z = w and M(U) y = z yields ||U^{-1} L^{-1} E||_inf <= eta.
     * If eta < 0.25, homotopy det(L*U + t*E) never vanishes on [0,1], proving exact sign.
     */
    {
        double u_row[EXACT_MAX_N];
        double w[EXACT_MAX_N];
        double z[EXACT_MAX_N];
        double y[EXACT_MAX_N];
        double g_lu = gamma_bound(n + 3);
        double g_conv = any_gt_2p53 ? (2.0 * UNIT_ROUNDOFF) : 0.0;
        double pad = 1.0 + 8.0 * (double)(n + 2) * UNIT_ROUNDOFF;
        double eta = 0.0;
        int ok = 1;

        for (i = 0; i < n; ++i) {
            double s = 0.0;
            for (j = i; j < n; ++j) {
                s += fabs(lu[i * n + j]);
            }
            u_row[i] = s * pad;
        }

        for (i = 0; i < n; ++i) {
            double s_lu = u_row[i];
            double s_a = 0.0;
            int orig_r = perm[i];
            for (j = 0; j < i; ++j) {
                s_lu += fabs(lu[i * n + j]) * u_row[j];
            }
            if (any_gt_2p53) {
                for (j = 0; j < n; ++j) {
                    s_a += fabs(eq[orig_r * n + j]);
                }
            }
            w[i] = (g_lu * s_lu + g_conv * s_a) * pad;
            if (!isfinite(w[i])) {
                ok = 0;
                break;
            }
        }

        if (ok) {
            for (i = 0; i < n; ++i) {
                double acc = w[i];
                for (j = 0; j < i; ++j) {
                    acc += fabs(lu[i * n + j]) * z[j];
                }
                z[i] = acc * pad;
                if (!isfinite(z[i])) {
                    ok = 0;
                    break;
                }
            }
        }

        if (ok) {
            for (i = n - 1; i >= 0; --i) {
                double acc = z[i];
                double d = fabs(lu[i * n + i]);
                for (j = i + 1; j < n; ++j) {
                    acc += fabs(lu[i * n + j]) * y[j];
                }
                if (d <= 1e-250) {
                    ok = 0;
                    break;
                }
                y[i] = (acc / d) * pad;
                if (!isfinite(y[i])) {
                    ok = 0;
                    break;
                }
                if (y[i] > eta) {
                    eta = y[i];
                }
            }
        }

        if (ok && isfinite(eta) && eta < 0.25) {
            *out_sign = parity * u_sign;
            *out_escalated = 0;
            return EXACT_OK;
        }
    }

    /* Tier 1: Inside or near Wilkinson tube -> exact zero-float C11 Bareiss. */
    *out_escalated = 1;
    return exact_det_sign_i64(n, A, out_sign, out_max_bits);
}

/*
 * Tier 0 symmetric PD / Indefinite fast-path operating on a dyadically equilibrated
 * symmetric binary64 matrix H_eq (with rigorous entry conversion error bound conv_err_norm).
 * Returns:
 *   +1 if rigorously certified STRICTLY POSITIVE DEFINITE (Rump shifted Cholesky),
 *   -1 if rigorously certified STRICTLY INDEFINITE (negative diag or certified Rayleigh witness),
 *    0 if inconclusive (inside Wilkinson tube -> caller must escalate to Tier 1).
 */
static int tier0_sym_pd_filter(int n, const double *H_eq, double conv_frob_pad) {
    double L[EXACT_MAX_N * EXACT_MAX_N];
    double tr = 0.0;
    double max_diag = 0.0;
    double alpha;
    int i, j, k;
    int fail_k = -1;

    /* Exact negative-diagonal check (only when conv_frob_pad == 0; otherwise wait for Rayleigh check). */
    for (i = 0; i < n; ++i) {
        double d = H_eq[i * n + i];
        if (!isfinite(d)) {
            return 0;
        }
        if (conv_frob_pad == 0.0 && d < 0.0) {
            return -1;
        }
        tr += fabs(d);
        if (fabs(d) > max_diag) {
            max_diag = fabs(d);
        }
    }

    /* 1. Rump (2006) Theorem 2.3 certified shifted Cholesky for strict PD. */
    {
        double c_rump = (2.0 * (double)(n + 3) * UNIT_ROUNDOFF) /
                        (1.0 - 4.0 * (double)(n + 3) * UNIT_ROUNDOFF);
        int pd_ok = 1;
        alpha = c_rump * tr + conv_frob_pad + 1e-250;
        if (!isfinite(alpha)) {
            return 0;
        }
        memset(L, 0, (size_t)(n * n) * sizeof(double));
        for (i = 0; i < n; ++i) {
            for (j = 0; j < i; ++j) {
                double sum = H_eq[i * n + j];
                for (k = 0; k < j; ++k) {
                    sum -= L[i * n + k] * L[j * n + k];
                }
                L[i * n + j] = sum / L[j * n + j];
                if (!isfinite(L[i * n + j])) {
                    pd_ok = 0;
                    break;
                }
            }
            if (!pd_ok) {
                break;
            }
            {
                double shift_i = alpha + 4.0 * UNIT_ROUNDOFF * fabs(H_eq[i * n + i]);
                double sum = H_eq[i * n + i] - shift_i;
                for (k = 0; k < i; ++k) {
                    sum -= L[i * n + k] * L[i * n + k];
                }
                if (!isfinite(sum) || sum <= 1e-240) {
                    pd_ok = 0;
                    break;
                }
                L[i * n + i] = sqrt(sum);
            }
        }
        if (pd_ok) {
            return 1;
        }
    }

    /* 2. Partial unshifted Cholesky -> O(k^2) certified negative Rayleigh witness. */
    memset(L, 0, (size_t)(n * n) * sizeof(double));
    for (i = 0; i < n; ++i) {
        for (j = 0; j < i; ++j) {
            double sum = H_eq[i * n + j];
            for (k = 0; k < j; ++k) {
                sum -= L[i * n + k] * L[j * n + k];
            }
            L[i * n + j] = sum / L[j * n + j];
            if (!isfinite(L[i * n + j])) {
                return 0;
            }
        }
        {
            double sum = H_eq[i * n + i];
            for (k = 0; k < i; ++k) {
                sum -= L[i * n + k] * L[i * n + k];
            }
            if (!isfinite(sum)) {
                return 0;
            }
            if (sum <= 1e-240) {
                fail_k = i;
                break;
            }
            L[i * n + i] = sqrt(sum);
        }
    }

    if (fail_k >= 0) {
        double v[EXACT_MAX_N];
        double q = 0.0;
        double abs_q = 0.0;
        double v_norm2 = 0.0;
        double err_bound;
        memset(v, 0, (size_t)n * sizeof(double));
        v[fail_k] = 1.0;
        for (i = fail_k - 1; i >= 0; --i) {
            double rhs = -L[fail_k * n + i];
            for (j = i + 1; j < fail_k; ++j) {
                rhs -= L[j * n + i] * v[j];
            }
            v[i] = rhs / L[i * n + i];
            if (!isfinite(v[i])) {
                return 0;
            }
        }
        for (i = 0; i <= fail_k; ++i) {
            double row_s = 0.0;
            double row_abs = 0.0;
            v_norm2 += v[i] * v[i];
            for (j = 0; j <= fail_k; ++j) {
                double hv = H_eq[i * n + j] * v[j];
                row_s += hv;
                row_abs += fabs(H_eq[i * n + j]) * fabs(v[j]);
            }
            q += v[i] * row_s;
            abs_q += fabs(v[i]) * row_abs;
        }
        err_bound = gamma_bound(n + 5) * abs_q + conv_frob_pad * v_norm2 * (1.0 + 4.0 * UNIT_ROUNDOFF) + 1e-250;
        if (isfinite(q) && isfinite(err_bound) && (q + err_bound < 0.0)) {
            return -1;
        }
    }

    return 0;
}

int guard_sym_pd_class_i64(
    int n,
    const int64_t *H,
    int *out_class,
    int *out_escalated,
    int *out_max_bits
) {
    double raw[EXACT_MAX_N * EXACT_MAX_N];
    double eq[EXACT_MAX_N * EXACT_MAX_N];
    int i, j;
    int any_gt_2p53 = 0;

    if (n <= 0 || n > EXACT_MAX_N) {
        return EXACT_ERR_DIM;
    }
    if (out_max_bits != NULL) {
        *out_max_bits = 0;
    }

    /* Fast exact symmetry check and exact negative-diagonal witness. */
    for (i = 0; i < n; ++i) {
        for (j = i + 1; j < n; ++j) {
            if (H[i * n + j] != H[j * n + i]) {
                return EXACT_ERR_ASYM;
            }
        }
    }
    for (i = 0; i < n; ++i) {
        if (H[i * n + i] < 0) {
            *out_class = -1;
            *out_escalated = 0;
            return EXACT_OK;
        }
    }

    for (i = 0; i < n * n; ++i) {
        int64_t v = H[i];
        if (v > INT64_EXACT_FP64_MAX || v < -INT64_EXACT_FP64_MAX) {
            any_gt_2p53 = 1;
        }
        raw[i] = (double)v;
    }

    if (dyadic_equilibrate_dbl(n, raw, eq, NULL) == EXACT_OK) {
        double conv_pad = 0.0;
        if (any_gt_2p53) {
            double max_abs = 0.0;
            for (i = 0; i < n * n; ++i) {
                double a = fabs(eq[i]);
                if (a > max_abs) { max_abs = a; }
            }
            conv_pad = (double)(n + 1) * 2.0 * UNIT_ROUNDOFF * max_abs;
        }
        {
            int verdict = tier0_sym_pd_filter(n, eq, conv_pad);
            if (verdict != 0) {
                *out_class = verdict;
                *out_escalated = 0;
                return EXACT_OK;
            }
        }
    }

    *out_escalated = 1;
    return exact_sym_pd_class_i64(n, H, out_class, out_max_bits);
}

int guard_sym_shift_class_i64(
    int n,
    const int64_t *H,
    int64_t a_num,
    int64_t a_den,
    int *out_class,
    int *out_escalated,
    int *out_max_bits
) {
    double raw[EXACT_MAX_N * EXACT_MAX_N];
    double eq[EXACT_MAX_N * EXACT_MAX_N];
    double shift_dbl;
    double shift_err_abs;
    int i, j;
    int any_gt_2p53 = 0;
    int e_arr[EXACT_MAX_N];

    if (n <= 0 || n > EXACT_MAX_N) {
        return EXACT_ERR_DIM;
    }
    if (a_den <= 0) {
        return EXACT_ERR_DEN;
    }
    if (out_max_bits != NULL) {
        *out_max_bits = 0;
    }

    for (i = 0; i < n; ++i) {
        for (j = i + 1; j < n; ++j) {
            if (H[i * n + j] != H[j * n + i]) {
                return EXACT_ERR_ASYM;
            }
        }
    }

    shift_dbl = (double)a_num / (double)a_den;
    if (!isfinite(shift_dbl)) {
        *out_escalated = 1;
        return exact_sym_shift_class_i64(n, H, a_num, a_den, out_class, NULL, out_max_bits);
    }
    shift_err_abs = 4.0 * UNIT_ROUNDOFF * fabs(shift_dbl) + 1e-250;

    for (i = 0; i < n; ++i) {
        for (j = 0; j < n; ++j) {
            int64_t v = H[i * n + j];
            if (v > INT64_EXACT_FP64_MAX || v < -INT64_EXACT_FP64_MAX) {
                any_gt_2p53 = 1;
            }
            raw[i * n + j] = (double)v + ((i == j) ? shift_dbl : 0.0);
        }
    }

    if (dyadic_equilibrate_dbl(n, raw, eq, e_arr) == EXACT_OK) {
        double max_diag_scale = 0.0;
        double max_abs = 0.0;
        double conv_pad;
        for (i = 0; i < n; ++i) {
            double sc = ldexp(1.0, 2 * e_arr[i]);
            double d_err = sc * (shift_err_abs + 2.0 * UNIT_ROUNDOFF * (fabs((double)H[i * n + i]) + fabs(shift_dbl)));
            if (d_err > max_diag_scale) {
                max_diag_scale = d_err;
            }
        }
        for (i = 0; i < n * n; ++i) {
            double a = fabs(eq[i]);
            if (a > max_abs) { max_abs = a; }
        }
        conv_pad = (double)(n + 2) * max_diag_scale +
                   (any_gt_2p53 ? ((double)(n + 1) * 2.0 * UNIT_ROUNDOFF * max_abs) : 0.0);
        {
            int verdict = tier0_sym_pd_filter(n, eq, conv_pad);
            if (verdict != 0) {
                *out_class = verdict;
                *out_escalated = 0;
                return EXACT_OK;
            }
        }
    }

    *out_escalated = 1;
    return exact_sym_shift_class_i64(n, H, a_num, a_den, out_class, NULL, out_max_bits);
}
