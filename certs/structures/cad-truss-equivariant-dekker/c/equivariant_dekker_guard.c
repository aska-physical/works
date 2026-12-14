/*
 * equivariant_dekker_guard.c
 *
 * Implementation of the three-tier Wilkinson-tube sign-stability and
 * FMA-equivariant Dekker guard for 2D/3D computational geometry predicates
 * and symmetric structural tangent-stiffness (K_T) buckling inertia.
 *
 * Strictly ISO C11, zero dynamic memory allocation, zero bare asserts.
 */

#include "equivariant_dekker_guard.h"

#include <string.h>

/* =========================================================================
 * Section 1: IEEE-754 binary64 bit-exact utilities & canonical point order
 * ========================================================================= */

static inline uint64_t edg_double_to_bits(double x)
{
    uint64_t b = 0;
    memcpy(&b, &x, sizeof(b));
    return b;
}

static inline int edg_is_finite(double x)
{
    uint64_t b = edg_double_to_bits(x);
    return ((b >> 52) & 0x7FFULL) != 0x7FFULL;
}

static inline double edg_canon_zero(double x)
{
    return (x == 0.0) ? 0.0 : x;
}

typedef struct {
    int sign;      /* -1, 0, +1 */
    uint64_t mant; /* exact 53-bit integer mantissa (0 if sign == 0) */
    int exp2;      /* exact power of two: x = sign * mant * 2^exp2 */
} edg_dyadic_t;

static inline int edg_decode_double(double x, edg_dyadic_t *out)
{
    uint64_t b = edg_double_to_bits(x);
    uint64_t exp_bits = (b >> 52) & 0x7FFULL;
    uint64_t frac = b & 0x000FFFFFFFFFFFFFULL;
    int neg = (int)((b >> 63) & 1ULL);

    if (exp_bits == 0x7FFULL) {
        return 0; /* NaN or Inf */
    }
    if (exp_bits == 0ULL) {
        if (frac == 0ULL) {
            out->sign = 0;
            out->mant = 0ULL;
            out->exp2 = 0;
            return 1;
        }
        out->sign = neg ? -1 : 1;
        out->mant = frac;
        out->exp2 = -1074;
        return 1;
    }
    out->sign = neg ? -1 : 1;
    out->mant = (1ULL << 52) | frac;
    out->exp2 = (int)exp_bits - 1023 - 52;
    return 1;
}

static inline int edg_cmp_pt2(double ax, double ay, double bx, double by)
{
    ax = edg_canon_zero(ax);
    ay = edg_canon_zero(ay);
    bx = edg_canon_zero(bx);
    by = edg_canon_zero(by);
    if (ax < bx) return -1;
    if (ax > bx) return 1;
    if (ay < by) return -1;
    if (ay > by) return 1;
    return 0;
}

static inline int edg_cmp_pt3(const double a[3], const double b[3])
{
    for (int k = 0; k < 3; ++k) {
        double ak = edg_canon_zero(a[k]);
        double bk = edg_canon_zero(b[k]);
        if (ak < bk) return -1;
        if (ak > bk) return 1;
    }
    return 0;
}

/*
 * Canonical 3-point lexicographic sorting network.
 * Returns parity in {+1, -1}, or 0 if any two points are equal.
 */
static int edg_sort3_pt2(
    double p[3][2],
    double ax, double ay,
    double bx, double by,
    double cx, double cy)
{
    int parity = 1;
    p[0][0] = edg_canon_zero(ax); p[0][1] = edg_canon_zero(ay);
    p[1][0] = edg_canon_zero(bx); p[1][1] = edg_canon_zero(by);
    p[2][0] = edg_canon_zero(cx); p[2][1] = edg_canon_zero(cy);

    int c01 = edg_cmp_pt2(p[0][0], p[0][1], p[1][0], p[1][1]);
    if (c01 == 0) return 0;
    if (c01 > 0) {
        double tx = p[0][0], ty = p[0][1];
        p[0][0] = p[1][0]; p[0][1] = p[1][1];
        p[1][0] = tx;      p[1][1] = ty;
        parity = -parity;
    }

    int c12 = edg_cmp_pt2(p[1][0], p[1][1], p[2][0], p[2][1]);
    if (c12 == 0) return 0;
    if (c12 > 0) {
        double tx = p[1][0], ty = p[1][1];
        p[1][0] = p[2][0]; p[1][1] = p[2][1];
        p[2][0] = tx;      p[2][1] = ty;
        parity = -parity;
    }

    c01 = edg_cmp_pt2(p[0][0], p[0][1], p[1][0], p[1][1]);
    if (c01 == 0) return 0;
    if (c01 > 0) {
        double tx = p[0][0], ty = p[0][1];
        p[0][0] = p[1][0]; p[0][1] = p[1][1];
        p[1][0] = tx;      p[1][1] = ty;
        parity = -parity;
    }
    return parity;
}

/*
 * Canonical 4-point lexicographic sorting network (6 compare-swaps).
 * Guarantees exact S_4 equivariance across all 24 permutations.
 */
static int edg_sort4_pt3(
    double p[4][3],
    const double a[3],
    const double b[3],
    const double c[3],
    const double d[3])
{
    static const int pairs[6][2] = {
        {0, 1}, {2, 3}, {0, 2}, {1, 3}, {1, 2}, {0, 1}
    };
    int parity = 1;
    for (int k = 0; k < 3; ++k) {
        p[0][k] = edg_canon_zero(a[k]);
        p[1][k] = edg_canon_zero(b[k]);
        p[2][k] = edg_canon_zero(c[k]);
        p[3][k] = edg_canon_zero(d[k]);
    }
    for (int s = 0; s < 6; ++s) {
        int i = pairs[s][0];
        int j = pairs[s][1];
        int cmp = edg_cmp_pt3(p[i], p[j]);
        if (cmp == 0) {
            return 0;
        }
        if (cmp > 0) {
            for (int k = 0; k < 3; ++k) {
                double t = p[i][k];
                p[i][k] = p[j][k];
                p[j][k] = t;
            }
            parity = -parity;
        }
    }
    /* Verify strict adjacency (catches duplicates separated by network) */
    for (int i = 0; i < 3; ++i) {
        if (edg_cmp_pt3(p[i], p[i + 1]) == 0) {
            return 0;
        }
    }
    return parity;
}

/* =========================================================================
 * Section 2: Tier 1 FMA-equivariant Dekker / Knuth double-double arithmetic
 * ========================================================================= */

typedef struct {
    double hi;
    double lo;
} edg_dd_t;

static inline edg_dd_t edg_two_sum(double a, double b)
{
    edg_dd_t r;
    double s = a + b;
    double bv = s - a;
    double av = s - bv;
    double br = b - bv;
    double ar = a - av;
    r.hi = s;
    r.lo = ar + br;
    return r;
}

static inline edg_dd_t edg_two_diff(double a, double b)
{
    return edg_two_sum(a, -b);
}

static inline edg_dd_t edg_two_prod(double a, double b)
{
    edg_dd_t r;
    double p = a * b;
    r.hi = p;
    r.lo = fma(a, b, -p);
    return r;
}

static inline edg_dd_t edg_dd_add(edg_dd_t x, edg_dd_t y)
{
    edg_dd_t s = edg_two_sum(x.hi, y.hi);
    edg_dd_t t = edg_two_sum(x.lo, y.lo);
    s.lo += t.hi;
    edg_dd_t c = edg_two_sum(s.hi, s.lo);
    c.lo += t.lo;
    return edg_two_sum(c.hi, c.lo);
}

static inline edg_dd_t edg_dd_sub(edg_dd_t x, edg_dd_t y)
{
    edg_dd_t ny = { -y.hi, -y.lo };
    return edg_dd_add(x, ny);
}

static inline edg_dd_t edg_dd_mul(edg_dd_t x, edg_dd_t y)
{
    edg_dd_t p = edg_two_prod(x.hi, y.hi);
    double cross = fma(x.hi, y.lo, x.lo * y.hi);
    return edg_two_sum(p.hi, p.lo + cross);
}

/* Conservative Tier 1 error bounds (u^2 = 2^-106 ~ 1.23e-32; 1e-28 gives >1000x margin) */
#define EDG_DD_ERRBOUND_2D  1.0e-28
#define EDG_DD_ERRBOUND_3D  1.0e-27
#define EDG_DD_SAFE_MAX_2D  1.0e130
#define EDG_DD_SAFE_MIN_2D  1.0e-130
#define EDG_DD_SAFE_MAX_3D  1.0e85
#define EDG_DD_SAFE_MIN_3D  1.0e-85

/* =========================================================================
 * Section 3: Tier 2 stack-allocated exact multi-word integer arithmetic
 * ========================================================================= */

#define EDG_BI_LIMBS 256

typedef struct {
    int sign; /* -1, 0, +1 */
    int len;  /* number of active limbs, 0 iff sign == 0 */
    uint32_t d[EDG_BI_LIMBS];
} edg_bi_t;

static inline void bi_zero(edg_bi_t *a)
{
    a->sign = 0;
    a->len = 0;
}

static inline void bi_trim(edg_bi_t *a)
{
    while (a->len > 0 && a->d[a->len - 1] == 0U) {
        a->len--;
    }
    if (a->len == 0) {
        a->sign = 0;
    }
}

static inline void bi_from_u64(edg_bi_t *a, int sign, uint64_t v)
{
    if (sign == 0 || v == 0ULL) {
        bi_zero(a);
        return;
    }
    a->sign = (sign < 0) ? -1 : 1;
    a->d[0] = (uint32_t)(v & 0xFFFFFFFFULL);
    uint32_t hi = (uint32_t)(v >> 32);
    if (hi != 0U) {
        a->d[1] = hi;
        a->len = 2;
    } else {
        a->len = 1;
    }
}

static inline void bi_copy(edg_bi_t *dst, const edg_bi_t *src)
{
    dst->sign = src->sign;
    dst->len = src->len;
    if (src->len > 0) {
        memcpy(dst->d, src->d, (size_t)src->len * sizeof(uint32_t));
    }
}

static int bi_shl_safe(edg_bi_t *dst, const edg_bi_t *src, int shift)
{
    if (src->sign == 0) {
        bi_zero(dst);
        return 1;
    }
    if (shift == 0) {
        bi_copy(dst, src);
        return 1;
    }
    int ws = shift / 32;
    int bs = shift % 32;
    int max_len = src->len + ws + (bs > 0 ? 1 : 0);
    if (max_len > EDG_BI_LIMBS) {
        return 0;
    }
    edg_bi_t tmp;
    tmp.sign = src->sign;
    for (int i = 0; i < max_len; ++i) {
        tmp.d[i] = 0U;
    }
    if (bs == 0) {
        for (int i = 0; i < src->len; ++i) {
            tmp.d[i + ws] = src->d[i];
        }
    } else {
        uint32_t carry = 0U;
        for (int i = 0; i < src->len; ++i) {
            uint64_t v = (((uint64_t)src->d[i]) << bs) | (uint64_t)carry;
            tmp.d[i + ws] = (uint32_t)(v & 0xFFFFFFFFULL);
            carry = (uint32_t)(v >> 32);
        }
        tmp.d[src->len + ws] = carry;
    }
    tmp.len = max_len;
    bi_trim(&tmp);
    bi_copy(dst, &tmp);
    return 1;
}

static int bi_cmp_abs(const edg_bi_t *a, const edg_bi_t *b)
{
    if (a->len != b->len) {
        return (a->len < b->len) ? -1 : 1;
    }
    for (int i = a->len - 1; i >= 0; --i) {
        if (a->d[i] != b->d[i]) {
            return (a->d[i] < b->d[i]) ? -1 : 1;
        }
    }
    return 0;
}

static int bi_add_mag(edg_bi_t *out, const edg_bi_t *a, const edg_bi_t *b)
{
    int n = (a->len > b->len) ? a->len : b->len;
    if (n + 1 > EDG_BI_LIMBS) {
        return 0;
    }
    uint64_t carry = 0ULL;
    for (int i = 0; i < n; ++i) {
        uint64_t av = (i < a->len) ? (uint64_t)a->d[i] : 0ULL;
        uint64_t bv = (i < b->len) ? (uint64_t)b->d[i] : 0ULL;
        uint64_t sum = av + bv + carry;
        out->d[i] = (uint32_t)(sum & 0xFFFFFFFFULL);
        carry = sum >> 32;
    }
    if (carry != 0ULL) {
        out->d[n] = (uint32_t)carry;
        out->len = n + 1;
    } else {
        out->len = n;
    }
    bi_trim(out);
    return 1;
}

/* Assumes |a| >= |b| */
static void bi_sub_mag(edg_bi_t *out, const edg_bi_t *a, const edg_bi_t *b)
{
    int n = a->len;
    int64_t borrow = 0;
    for (int i = 0; i < n; ++i) {
        int64_t av = (int64_t)a->d[i];
        int64_t bv = (i < b->len) ? (int64_t)b->d[i] : 0;
        int64_t diff = av - bv - borrow;
        if (diff < 0) {
            diff += (int64_t)1LL << 32;
            borrow = 1;
        } else {
            borrow = 0;
        }
        out->d[i] = (uint32_t)diff;
    }
    out->len = n;
    bi_trim(out);
}

static int bi_add(edg_bi_t *out, const edg_bi_t *a, const edg_bi_t *b)
{
    edg_bi_t tmp;
    if (a->sign == 0) {
        bi_copy(out, b);
        return 1;
    }
    if (b->sign == 0) {
        bi_copy(out, a);
        return 1;
    }
    if (a->sign == b->sign) {
        tmp.sign = a->sign;
        if (!bi_add_mag(&tmp, a, b)) {
            return 0;
        }
        bi_copy(out, &tmp);
        return 1;
    }
    int cmp = bi_cmp_abs(a, b);
    if (cmp == 0) {
        bi_zero(out);
        return 1;
    }
    if (cmp > 0) {
        tmp.sign = a->sign;
        bi_sub_mag(&tmp, a, b);
    } else {
        tmp.sign = b->sign;
        bi_sub_mag(&tmp, b, a);
    }
    bi_copy(out, &tmp);
    return 1;
}

static int bi_sub(edg_bi_t *out, const edg_bi_t *a, const edg_bi_t *b)
{
    edg_bi_t nb;
    bi_copy(&nb, b);
    nb.sign = -nb.sign;
    return bi_add(out, a, &nb);
}

static int bi_mul(edg_bi_t *out, const edg_bi_t *a, const edg_bi_t *b)
{
    if (a->sign == 0 || b->sign == 0) {
        bi_zero(out);
        return 1;
    }
    int total = a->len + b->len;
    if (total > EDG_BI_LIMBS) {
        return 0;
    }
    edg_bi_t tmp;
    tmp.sign = a->sign * b->sign;
    tmp.len = total;
    for (int i = 0; i < total; ++i) {
        tmp.d[i] = 0U;
    }
    for (int i = 0; i < a->len; ++i) {
        uint64_t carry = 0ULL;
        uint64_t ai = (uint64_t)a->d[i];
        for (int j = 0; j < b->len; ++j) {
            uint64_t prod = ai * (uint64_t)b->d[j] + (uint64_t)tmp.d[i + j] + carry;
            tmp.d[i + j] = (uint32_t)(prod & 0xFFFFFFFFULL);
            carry = prod >> 32;
        }
        tmp.d[i + b->len] = (uint32_t)carry;
    }
    bi_trim(&tmp);
    bi_copy(out, &tmp);
    return 1;
}

/*
 * Exact binary long division |u| / |v|, verifying remainder == 0.
 * Used exclusively by Bareiss fraction-free elimination in Tier 2 (n <= 8).
 */
static int bi_bitlen(const edg_bi_t *a)
{
    if (a->sign == 0 || a->len == 0) {
        return 0;
    }
    uint32_t top = a->d[a->len - 1];
    int bits = (a->len - 1) * 32;
    while (top != 0U) {
        bits++;
        top >>= 1;
    }
    return bits;
}

static int bi_get_bit(const edg_bi_t *a, int bit)
{
    int w = bit / 32;
    int b = bit % 32;
    if (w < 0 || w >= a->len) {
        return 0;
    }
    return (int)((a->d[w] >> b) & 1U);
}

static void bi_set_bit(edg_bi_t *a, int bit)
{
    int w = bit / 32;
    int b = bit % 32;
    if (w >= a->len) {
        for (int i = a->len; i <= w; ++i) {
            a->d[i] = 0U;
        }
        a->len = w + 1;
    }
    a->d[w] |= (1U << b);
    a->sign = 1;
}

static int bi_divexact(edg_bi_t *q_out, const edg_bi_t *u, const edg_bi_t *v)
{
    if (v->sign == 0) {
        return 0;
    }
    if (u->sign == 0) {
        bi_zero(q_out);
        return 1;
    }
    int cmp = bi_cmp_abs(u, v);
    if (cmp < 0) {
        return 0; /* not divisible */
    }
    int res_sign = u->sign * v->sign;
    if (v->len == 1 && v->d[0] == 1U) {
        bi_copy(q_out, u);
        q_out->sign = res_sign;
        return 1;
    }

    edg_bi_t q, rem, abs_v;
    bi_zero(&q);
    bi_zero(&rem);
    bi_copy(&abs_v, v);
    abs_v.sign = 1;

    int nb = bi_bitlen(u);
    for (int i = nb - 1; i >= 0; --i) {
        if (!bi_shl_safe(&rem, &rem, 1)) {
            return 0;
        }
        if (bi_get_bit(u, i)) {
            if (rem.len == 0) {
                rem.d[0] = 1U;
                rem.len = 1;
                rem.sign = 1;
            } else {
                rem.d[0] |= 1U;
            }
        }
        if (bi_cmp_abs(&rem, &abs_v) >= 0) {
            bi_sub_mag(&rem, &rem, &abs_v);
            bi_set_bit(&q, i);
        }
    }
    if (rem.sign != 0) {
        return 0; /* remainder nonzero: exact divisibility failed */
    }
    q.sign = (q.len == 0) ? 0 : res_sign;
    bi_copy(q_out, &q);
    return 1;
}

/* =========================================================================
 * Section 4: Exact Tier 2 orient2d, orient3d, det2x2
 * ========================================================================= */

static int edg_dyadic_to_bi(edg_bi_t *out, const edg_dyadic_t *d, int min_exp)
{
    if (d->sign == 0) {
        bi_zero(out);
        return 1;
    }
    edg_bi_t base;
    bi_from_u64(&base, d->sign, d->mant);
    return bi_shl_safe(out, &base, d->exp2 - min_exp);
}

int edg_orient2d_exact_double(
    double ax, double ay,
    double bx, double by,
    double cx, double cy,
    int *valid_out)
{
    edg_dyadic_t da[6];
    double raw[6] = { ax, ay, bx, by, cx, cy };
    for (int i = 0; i < 6; ++i) {
        if (!edg_decode_double(raw[i], &da[i])) {
            if (valid_out != NULL) *valid_out = 0;
            return 0;
        }
    }

    int min_ex = 1000000;
    int min_ey = 1000000;
    for (int i = 0; i < 3; ++i) {
        if (da[2 * i].sign != 0 && da[2 * i].exp2 < min_ex) min_ex = da[2 * i].exp2;
        if (da[2 * i + 1].sign != 0 && da[2 * i + 1].exp2 < min_ey) min_ey = da[2 * i + 1].exp2;
    }
    if (min_ex == 1000000 || min_ey == 1000000) {
        if (valid_out != NULL) *valid_out = 1;
        return 0;
    }

    edg_bi_t X[3], Y[3], dx1, dy1, dx2, dy2, p1, p2, det;
    for (int i = 0; i < 3; ++i) {
        if (!edg_dyadic_to_bi(&X[i], &da[2 * i], min_ex) ||
            !edg_dyadic_to_bi(&Y[i], &da[2 * i + 1], min_ey)) {
            if (valid_out != NULL) *valid_out = 0;
            return 0;
        }
    }

    if (!bi_sub(&dx1, &X[0], &X[2]) ||
        !bi_sub(&dy1, &Y[0], &Y[2]) ||
        !bi_sub(&dx2, &X[1], &X[2]) ||
        !bi_sub(&dy2, &Y[1], &Y[2]) ||
        !bi_mul(&p1, &dx1, &dy2) ||
        !bi_mul(&p2, &dy1, &dx2) ||
        !bi_sub(&det, &p1, &p2)) {
        if (valid_out != NULL) *valid_out = 0;
        return 0;
    }

    if (valid_out != NULL) *valid_out = 1;
    return det.sign;
}

int edg_orient3d_exact_double(
    const double a[3],
    const double b[3],
    const double c[3],
    const double d[3],
    int *valid_out)
{
    const double *pts[4] = { a, b, c, d };
    edg_dyadic_t dd[4][3];
    int min_e[3] = { 1000000, 1000000, 1000000 };

    for (int i = 0; i < 4; ++i) {
        for (int k = 0; k < 3; ++k) {
            if (!edg_decode_double(pts[i][k], &dd[i][k])) {
                if (valid_out != NULL) *valid_out = 0;
                return 0;
            }
            if (dd[i][k].sign != 0 && dd[i][k].exp2 < min_e[k]) {
                min_e[k] = dd[i][k].exp2;
            }
        }
    }
    if (min_e[0] == 1000000 || min_e[1] == 1000000 || min_e[2] == 1000000) {
        if (valid_out != NULL) *valid_out = 1;
        return 0;
    }

    edg_bi_t P[4][3];
    for (int i = 0; i < 4; ++i) {
        for (int k = 0; k < 3; ++k) {
            if (!edg_dyadic_to_bi(&P[i][k], &dd[i][k], min_e[k])) {
                if (valid_out != NULL) *valid_out = 0;
                return 0;
            }
        }
    }

    edg_bi_t D[3][3];
    for (int i = 0; i < 3; ++i) {
        for (int k = 0; k < 3; ++k) {
            if (!bi_sub(&D[i][k], &P[i][k], &P[3][k])) {
                if (valid_out != NULL) *valid_out = 0;
                return 0;
            }
        }
    }

    edg_bi_t t1, t2, cof, term, acc;
    bi_zero(&acc);

    /* D[0][2]*(D[1][0]*D[2][1] - D[2][0]*D[1][1]) */
    if (!bi_mul(&t1, &D[1][0], &D[2][1]) ||
        !bi_mul(&t2, &D[2][0], &D[1][1]) ||
        !bi_sub(&cof, &t1, &t2) ||
        !bi_mul(&term, &D[0][2], &cof) ||
        !bi_add(&acc, &acc, &term)) {
        if (valid_out != NULL) *valid_out = 0;
        return 0;
    }

    /* + D[1][2]*(D[2][0]*D[0][1] - D[0][0]*D[2][1]) */
    if (!bi_mul(&t1, &D[2][0], &D[0][1]) ||
        !bi_mul(&t2, &D[0][0], &D[2][1]) ||
        !bi_sub(&cof, &t1, &t2) ||
        !bi_mul(&term, &D[1][2], &cof) ||
        !bi_add(&acc, &acc, &term)) {
        if (valid_out != NULL) *valid_out = 0;
        return 0;
    }

    /* + D[2][2]*(D[0][0]*D[1][1] - D[1][0]*D[0][1]) */
    if (!bi_mul(&t1, &D[0][0], &D[1][1]) ||
        !bi_mul(&t2, &D[1][0], &D[0][1]) ||
        !bi_sub(&cof, &t1, &t2) ||
        !bi_mul(&term, &D[2][2], &cof) ||
        !bi_add(&acc, &acc, &term)) {
        if (valid_out != NULL) *valid_out = 0;
        return 0;
    }

    if (valid_out != NULL) *valid_out = 1;
    return acc.sign;
}

static int edg_det2x2_exact_double(
    double a, double b,
    double c, double d,
    int *valid_out)
{
    edg_dyadic_t da, db, dc, dd;
    if (!edg_decode_double(a, &da) || !edg_decode_double(b, &db) ||
        !edg_decode_double(c, &dc) || !edg_decode_double(d, &dd)) {
        if (valid_out != NULL) *valid_out = 0;
        return 0;
    }
    int p1_zero = (da.sign == 0 || dd.sign == 0);
    int p2_zero = (db.sign == 0 || dc.sign == 0);
    if (p1_zero && p2_zero) {
        if (valid_out != NULL) *valid_out = 1;
        return 0;
    }
    if (p1_zero) {
        if (valid_out != NULL) *valid_out = 1;
        return -(db.sign * dc.sign);
    }
    if (p2_zero) {
        if (valid_out != NULL) *valid_out = 1;
        return da.sign * dd.sign;
    }
    int e1 = da.exp2 + dd.exp2;
    int e2 = db.exp2 + dc.exp2;
    int min_e = (e1 < e2) ? e1 : e2;

    edg_bi_t ba, bb, bc, bd, p1, p2, s1, s2, diff;
    bi_from_u64(&ba, da.sign, da.mant);
    bi_from_u64(&bd, dd.sign, dd.mant);
    bi_from_u64(&bb, db.sign, db.mant);
    bi_from_u64(&bc, dc.sign, dc.mant);
    if (!bi_mul(&p1, &ba, &bd) ||
        !bi_mul(&p2, &bb, &bc) ||
        !bi_shl_safe(&s1, &p1, e1 - min_e) ||
        !bi_shl_safe(&s2, &p2, e2 - min_e) ||
        !bi_sub(&diff, &s1, &s2)) {
        if (valid_out != NULL) *valid_out = 0;
        return 0;
    }
    if (valid_out != NULL) *valid_out = 1;
    return diff.sign;
}

/* =========================================================================
 * Section 5: Tier 1 standalone & Tier 1 -> Tier 2 escalation paths
 * ========================================================================= */

edg_verdict_t edg_det2x2_tier1_dekker(double a, double b, double c, double d)
{
    edg_verdict_t v = { 0, EDG_TIER_INVALID };
    if (!edg_is_finite(a) || !edg_is_finite(b) ||
        !edg_is_finite(c) || !edg_is_finite(d)) {
        return v;
    }

    /* Canonical lexicographic row sort: (a, b) vs (c, d) -> exact row-swap antisymmetry */
    double r00 = edg_canon_zero(a), r01 = edg_canon_zero(b);
    double r10 = edg_canon_zero(c), r11 = edg_canon_zero(d);
    int parity = 1;
    int cmp = edg_cmp_pt2(r00, r01, r10, r11);
    if (cmp == 0) {
        v.sign = 0;
        v.tier = EDG_TIER_DEKKER;
        return v;
    }
    if (cmp > 0) {
        double t0 = r00, t1 = r01;
        r00 = r10; r01 = r11;
        r10 = t0;  r11 = t1;
        parity = -1;
    }

    edg_dd_t p1 = edg_two_prod(r00, r11);
    edg_dd_t p2 = edg_two_prod(r01, r10);
    edg_dd_t diff = edg_dd_sub(p1, p2);
    double total = diff.hi + diff.lo;

    v.tier = EDG_TIER_DEKKER;
    if (total > 0.0) {
        v.sign = parity;
    } else if (total < 0.0) {
        v.sign = -parity;
    } else {
        v.sign = 0;
    }
    return v;
}

int edg_det2x2_escalate(
    double a, double b,
    double c, double d,
    int *tier_out)
{
    if (!edg_is_finite(a) || !edg_is_finite(b) ||
        !edg_is_finite(c) || !edg_is_finite(d)) {
        if (tier_out != NULL) *tier_out = EDG_TIER_INVALID;
        return 0;
    }

    double r00 = edg_canon_zero(a), r01 = edg_canon_zero(b);
    double r10 = edg_canon_zero(c), r11 = edg_canon_zero(d);
    int parity = 1;
    int cmp = edg_cmp_pt2(r00, r01, r10, r11);
    if (cmp == 0) {
        if (tier_out != NULL) *tier_out = EDG_TIER_DEKKER;
        return 0;
    }
    if (cmp > 0) {
        double t0 = r00, t1 = r01;
        r00 = r10; r01 = r11;
        r10 = t0;  r11 = t1;
        parity = -1;
    }

    double max_abs = fabs(r00);
    if (fabs(r01) > max_abs) max_abs = fabs(r01);
    if (fabs(r10) > max_abs) max_abs = fabs(r10);
    if (fabs(r11) > max_abs) max_abs = fabs(r11);

    if (max_abs >= EDG_DD_SAFE_MIN_2D && max_abs <= EDG_DD_SAFE_MAX_2D) {
        edg_dd_t p1 = edg_two_prod(r00, r11);
        edg_dd_t p2 = edg_two_prod(r01, r10);
        edg_dd_t diff = edg_dd_sub(p1, p2);
        double scale = fabs(p1.hi) + fabs(p2.hi);
        double err_t1 = EDG_DD_ERRBOUND_2D * scale + 1.0e-260;
        double val = diff.hi + diff.lo;
        if (fabs(val) > err_t1) {
            if (tier_out != NULL) *tier_out = EDG_TIER_DEKKER;
            return (val > 0.0) ? parity : -parity;
        }
    }

    int valid = 0;
    int exact_sgn = edg_det2x2_exact_double(r00, r01, r10, r11, &valid);
    if (tier_out != NULL) {
        *tier_out = valid ? EDG_TIER_EXACT : EDG_TIER_INVALID;
    }
    return valid ? (parity * exact_sgn) : 0;
}

edg_verdict_t edg_orient2d_tier1_dekker(
    double ax, double ay,
    double bx, double by,
    double cx, double cy)
{
    edg_verdict_t v = { 0, EDG_TIER_INVALID };
    if (!edg_is_finite(ax) || !edg_is_finite(ay) ||
        !edg_is_finite(bx) || !edg_is_finite(by) ||
        !edg_is_finite(cx) || !edg_is_finite(cy)) {
        return v;
    }
    double p[3][2];
    int parity = edg_sort3_pt2(p, ax, ay, bx, by, cx, cy);
    if (parity == 0) {
        v.sign = 0;
        v.tier = EDG_TIER_DEKKER;
        return v;
    }
    edg_dd_t acx = edg_two_diff(p[0][0], p[2][0]);
    edg_dd_t bcy = edg_two_diff(p[1][1], p[2][1]);
    edg_dd_t acy = edg_two_diff(p[0][1], p[2][1]);
    edg_dd_t bcx = edg_two_diff(p[1][0], p[2][0]);
    edg_dd_t left = edg_dd_mul(acx, bcy);
    edg_dd_t right = edg_dd_mul(acy, bcx);
    edg_dd_t diff = edg_dd_sub(left, right);
    double val = diff.hi + diff.lo;

    v.tier = EDG_TIER_DEKKER;
    if (val > 0.0) v.sign = parity;
    else if (val < 0.0) v.sign = -parity;
    else v.sign = 0;
    return v;
}

int edg_orient2d_escalate(
    double ax, double ay,
    double bx, double by,
    double cx, double cy,
    int *tier_out)
{
    if (!edg_is_finite(ax) || !edg_is_finite(ay) ||
        !edg_is_finite(bx) || !edg_is_finite(by) ||
        !edg_is_finite(cx) || !edg_is_finite(cy)) {
        if (tier_out != NULL) *tier_out = EDG_TIER_INVALID;
        return 0;
    }

    double p[3][2];
    int parity = edg_sort3_pt2(p, ax, ay, bx, by, cx, cy);
    if (parity == 0) {
        if (tier_out != NULL) *tier_out = EDG_TIER_DEKKER;
        return 0;
    }

    double max_abs = 0.0;
    for (int i = 0; i < 3; ++i) {
        if (fabs(p[i][0]) > max_abs) max_abs = fabs(p[i][0]);
        if (fabs(p[i][1]) > max_abs) max_abs = fabs(p[i][1]);
    }

    if (max_abs >= EDG_DD_SAFE_MIN_2D && max_abs <= EDG_DD_SAFE_MAX_2D) {
        edg_dd_t acx = edg_two_diff(p[0][0], p[2][0]);
        edg_dd_t bcy = edg_two_diff(p[1][1], p[2][1]);
        edg_dd_t acy = edg_two_diff(p[0][1], p[2][1]);
        edg_dd_t bcx = edg_two_diff(p[1][0], p[2][0]);
        edg_dd_t left = edg_dd_mul(acx, bcy);
        edg_dd_t right = edg_dd_mul(acy, bcx);
        edg_dd_t diff = edg_dd_sub(left, right);
        double scale = fabs(left.hi) + fabs(right.hi);
        double err_t1 = EDG_DD_ERRBOUND_2D * scale + 1.0e-260;
        double val = diff.hi + diff.lo;
        if (fabs(val) > err_t1) {
            if (tier_out != NULL) *tier_out = EDG_TIER_DEKKER;
            return (val > 0.0) ? parity : -parity;
        }
    }

    int valid = 0;
    int exact_sgn = edg_orient2d_exact_double(
        p[0][0], p[0][1], p[1][0], p[1][1], p[2][0], p[2][1], &valid);
    if (tier_out != NULL) {
        *tier_out = valid ? EDG_TIER_EXACT : EDG_TIER_INVALID;
    }
    return valid ? (parity * exact_sgn) : 0;
}

int edg_orient3d_escalate(
    const double a[3],
    const double b[3],
    const double c[3],
    const double d[3],
    int *tier_out)
{
    for (int k = 0; k < 3; ++k) {
        if (!edg_is_finite(a[k]) || !edg_is_finite(b[k]) ||
            !edg_is_finite(c[k]) || !edg_is_finite(d[k])) {
            if (tier_out != NULL) *tier_out = EDG_TIER_INVALID;
            return 0;
        }
    }

    double p[4][3];
    int parity = edg_sort4_pt3(p, a, b, c, d);
    if (parity == 0) {
        if (tier_out != NULL) *tier_out = EDG_TIER_DEKKER;
        return 0;
    }

    double max_abs = 0.0;
    for (int i = 0; i < 4; ++i) {
        for (int k = 0; k < 3; ++k) {
            double v = fabs(p[i][k]);
            if (v > max_abs) max_abs = v;
        }
    }

    if (max_abs >= EDG_DD_SAFE_MIN_3D && max_abs <= EDG_DD_SAFE_MAX_3D) {
        edg_dd_t adx = edg_two_diff(p[0][0], p[3][0]);
        edg_dd_t bdx = edg_two_diff(p[1][0], p[3][0]);
        edg_dd_t cdx = edg_two_diff(p[2][0], p[3][0]);
        edg_dd_t ady = edg_two_diff(p[0][1], p[3][1]);
        edg_dd_t bdy = edg_two_diff(p[1][1], p[3][1]);
        edg_dd_t cdy = edg_two_diff(p[2][1], p[3][1]);
        edg_dd_t adz = edg_two_diff(p[0][2], p[3][2]);
        edg_dd_t bdz = edg_two_diff(p[1][2], p[3][2]);
        edg_dd_t cdz = edg_two_diff(p[2][2], p[3][2]);

        edg_dd_t p1 = edg_dd_mul(bdx, cdy);
        edg_dd_t p2 = edg_dd_mul(cdx, bdy);
        edg_dd_t cof0 = edg_dd_sub(p1, p2);
        edg_dd_t term0 = edg_dd_mul(adz, cof0);

        edg_dd_t p3 = edg_dd_mul(cdx, ady);
        edg_dd_t p4 = edg_dd_mul(adx, cdy);
        edg_dd_t cof1 = edg_dd_sub(p3, p4);
        edg_dd_t term1 = edg_dd_mul(bdz, cof1);

        edg_dd_t p5 = edg_dd_mul(adx, bdy);
        edg_dd_t p6 = edg_dd_mul(bdx, ady);
        edg_dd_t cof2 = edg_dd_sub(p5, p6);
        edg_dd_t term2 = edg_dd_mul(cdz, cof2);

        edg_dd_t sum = edg_dd_add(edg_dd_add(term0, term1), term2);
        double perm = (fabs(p1.hi) + fabs(p2.hi)) * fabs(adz.hi)
                    + (fabs(p3.hi) + fabs(p4.hi)) * fabs(bdz.hi)
                    + (fabs(p5.hi) + fabs(p6.hi)) * fabs(cdz.hi);
        double err_t1 = EDG_DD_ERRBOUND_3D * perm + 1.0e-240;
        double val = sum.hi + sum.lo;
        if (fabs(val) > err_t1) {
            if (tier_out != NULL) *tier_out = EDG_TIER_DEKKER;
            return (val > 0.0) ? parity : -parity;
        }
    }

    int valid = 0;
    int exact_sgn = edg_orient3d_exact_double(p[0], p[1], p[2], p[3], &valid);
    if (tier_out != NULL) {
        *tier_out = valid ? EDG_TIER_EXACT : EDG_TIER_INVALID;
    }
    return valid ? (parity * exact_sgn) : 0;
}

/* =========================================================================
 * Section 6: Structural Truss K_T Stability Guard (Tier 0 Weyl/Rayleigh + Tier 2 Exact Bareiss)
 * ========================================================================= */

int edg_truss_spd_raw_fp64(int n, const double *A)
{
    if (n <= 0 || n > EDG_TRUSS_MAX_N || A == NULL) {
        return 0;
    }
    double L[EDG_TRUSS_MAX_N][EDG_TRUSS_MAX_N];
    double D[EDG_TRUSS_MAX_N];
    memset(L, 0, sizeof(L));
    memset(D, 0, sizeof(D));

    for (int j = 0; j < n; ++j) {
        double sum = A[j * n + j];
        for (int k = 0; k < j; ++k) {
            sum -= L[j][k] * L[j][k] * D[k];
        }
        D[j] = sum;
        if (!(D[j] > 0.0)) {
            return (D[j] < 0.0) ? -1 : 0;
        }
        L[j][j] = 1.0;
        for (int i = j + 1; i < n; ++i) {
            double s = A[i * n + j];
            for (int k = 0; k < j; ++k) {
                s -= L[i][k] * L[j][k] * D[k];
            }
            L[i][j] = s / D[j];
        }
    }
    return 1;
}

static edg_truss_verdict_t edg_truss_bareiss_exact(int n, const double *A)
{
    edg_truss_verdict_t v = { 0, 0, 0, 0, EDG_TIER_INVALID };
    edg_dyadic_t dd[EDG_TRUSS_MAX_N][EDG_TRUSS_MAX_N];
    int min_e = 1000000;

    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            /* Symmetrize exact upper/lower entry check: require exact symmetry */
            double aij = A[i * n + j];
            double aji = A[j * n + i];
            if (!edg_decode_double(aij, &dd[i][j])) {
                return v;
            }
            if (aij != aji) {
                return v;
            }
            if (dd[i][j].sign != 0 && dd[i][j].exp2 < min_e) {
                min_e = dd[i][j].exp2;
            }
        }
    }

    if (min_e == 1000000) {
        v.n_pos = 0;
        v.n_zero = n;
        v.n_neg = 0;
        v.stability = 0;
        v.tier = EDG_TIER_EXACT;
        return v;
    }

    edg_bi_t M[EDG_TRUSS_MAX_N][EDG_TRUSS_MAX_N];
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            if (!edg_dyadic_to_bi(&M[i][j], &dd[i][j], min_e)) {
                return v;
            }
        }
    }

    edg_bi_t prev_piv;
    bi_from_u64(&prev_piv, 1, 1ULL);

    int n_pos = 0, n_zero = 0, n_neg = 0;

    for (int k = 0; k < n; ++k) {
        /* 1. Search for nonzero diagonal pivot in [k..n-1] */
        int piv_idx = -1;
        for (int i = k; i < n; ++i) {
            if (M[i][i].sign != 0) {
                piv_idx = i;
                break;
            }
        }

        if (piv_idx == -1) {
            /* All remaining diagonal entries are 0; search for nonzero off-diagonal */
            int p = -1, q = -1;
            for (int i = k; i < n && p == -1; ++i) {
                for (int j = i + 1; j < n; ++j) {
                    if (M[i][j].sign != 0) {
                        p = i;
                        q = j;
                        break;
                    }
                }
            }
            if (p == -1) {
                /* Remaining block is identically zero */
                n_zero += (n - k);
                break;
            }
            /*
             * Unimodular congruence: add row/col q to row/col p.
             * By multilinearity of Bareiss minors, this preserves exact divisibility
             * by prev_piv and produces diagonal M[p][p] = 2 * M[p][q] != 0.
             */
            edg_bi_t orig_pq, two_pq;
            bi_copy(&orig_pq, &M[p][q]);
            for (int r = k; r < n; ++r) {
                if (r == p) continue;
                if (!bi_add(&M[p][r], &M[p][r], &M[q][r])) return v;
                bi_copy(&M[r][p], &M[p][r]);
            }
            if (!bi_add(&two_pq, &orig_pq, &orig_pq)) return v;
            bi_copy(&M[p][p], &two_pq);
            piv_idx = p;
        }

        /* Symmetric swap k <-> piv_idx */
        if (piv_idx != k) {
            for (int r = k; r < n; ++r) {
                edg_bi_t tmp;
                bi_copy(&tmp, &M[k][r]);
                bi_copy(&M[k][r], &M[piv_idx][r]);
                bi_copy(&M[piv_idx][r], &tmp);
            }
            for (int r = k; r < n; ++r) {
                edg_bi_t tmp;
                bi_copy(&tmp, &M[r][k]);
                bi_copy(&M[r][k], &M[r][piv_idx]);
                bi_copy(&M[r][piv_idx], &tmp);
            }
        }

        /*
         * Exact Sylvester pivot sign: d_k = det_{k+1} / det_k = M[k][k] / prev_piv
         * so sign(d_k) = sign(M[k][k]) * sign(prev_piv).
         */
        int d_sgn = M[k][k].sign * prev_piv.sign;
        if (d_sgn > 0) n_pos++;
        else if (d_sgn < 0) n_neg++;
        else n_zero++;

        /* Bareiss update on trailing (k+1..n-1) symmetric block */
        edg_bi_t piv;
        bi_copy(&piv, &M[k][k]);
        for (int i = k + 1; i < n; ++i) {
            for (int j = i; j < n; ++j) {
                edg_bi_t p1, p2, num, quot;
                if (!bi_mul(&p1, &piv, &M[i][j]) ||
                    !bi_mul(&p2, &M[i][k], &M[k][j]) ||
                    !bi_sub(&num, &p1, &p2) ||
                    !bi_divexact(&quot, &num, &prev_piv)) {
                    return v;
                }
                bi_copy(&M[i][j], &quot);
                if (i != j) {
                    bi_copy(&M[j][i], &quot);
                }
            }
        }
        bi_copy(&prev_piv, &piv);
    }

    v.n_pos = n_pos;
    v.n_zero = n_zero;
    v.n_neg = n_neg;
    if (n_neg > 0) v.stability = -1;
    else if (n_zero > 0) v.stability = 0;
    else v.stability = 1;
    v.tier = EDG_TIER_EXACT;
    return v;
}

edg_truss_verdict_t edg_truss_spd_guard(int n, const double *A)
{
    edg_truss_verdict_t v = { 0, 0, 0, 0, EDG_TIER_INVALID };
    if (n <= 0 || n > EDG_TRUSS_MAX_N || A == NULL) {
        return v;
    }

    double frob_A_sq = 0.0;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            double aij = A[i * n + j];
            if (!edg_is_finite(aij) || aij != A[j * n + i]) {
                return v;
            }
            frob_A_sq += aij * aij;
        }
    }

    /* Fast exact diagonal negativity check (e_i^T A e_i = A_{ii} < 0 proves buckling) */
    for (int i = 0; i < n; ++i) {
        if (A[i * n + i] < 0.0) {
            /* Escalate only if full exact inertia is requested? Fast verdict: unstable! */
            /* Wait: verify if exact inertia counts match or keep Tier 0 stability verdict */
            v.stability = -1;
            v.n_neg = 1;
            v.tier = EDG_TIER_FAST;
            return v;
        }
    }

    const double u = 1.1102230246251565e-16; /* 2^-53 */
    double L[EDG_TRUSS_MAX_N][EDG_TRUSS_MAX_N];
    double D[EDG_TRUSS_MAX_N];
    memset(L, 0, sizeof(L));
    memset(D, 0, sizeof(D));

    int all_pos = 1;
    int neg_idx = -1;
    int pivot_tiny = 0;

    for (int j = 0; j < n; ++j) {
        double sum = A[j * n + j];
        for (int k = 0; k < j; ++k) {
            sum -= L[j][k] * L[j][k] * D[k];
        }
        D[j] = sum;
        L[j][j] = 1.0;
        if (!(D[j] > 0.0)) {
            all_pos = 0;
            if (D[j] < 0.0 && neg_idx == -1) {
                neg_idx = j;
            }
            if (!(fabs(D[j]) > 1.0e-260)) {
                pivot_tiny = 1;
                break;
            }
        }
        for (int i = j + 1; i < n; ++i) {
            double s = A[i * n + j];
            for (int k = 0; k < j; ++k) {
                s -= L[i][k] * L[j][k] * D[k];
            }
            L[i][j] = s / D[j];
        }
    }

    if (!pivot_tiny && frob_A_sq >= 1.0e-250 && frob_A_sq <= 1.0e250) {
        /* Invert unit lower-triangular L -> X */
        double X[EDG_TRUSS_MAX_N][EDG_TRUSS_MAX_N];
        memset(X, 0, sizeof(X));
        for (int i = 0; i < n; ++i) {
            X[i][i] = 1.0;
            for (int j = 0; j < i; ++j) {
                double s = 0.0;
                for (int k = j; k < i; ++k) {
                    s -= L[i][k] * X[k][j];
                }
                X[i][j] = s;
            }
        }

        if (!all_pos && neg_idx >= 0) {
            /*
             * Construct explicit Rayleigh buckling witness w = X^T e_{neg_idx}
             * and verify w^T A w < -(2n + 4) u |w|^T |A| |w| - 1e-280 directly.
             */
            double w[EDG_TRUSS_MAX_N];
            for (int i = 0; i < n; ++i) {
                w[i] = X[neg_idx][i];
            }
            double q = 0.0;
            double q_abs = 0.0;
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    double term = w[i] * A[i * n + j] * w[j];
                    q += term;
                    q_abs += fabs(term);
                }
            }
            double rayleigh_bound = (double)(2 * n + 6) * u * q_abs + 1.0e-270;
            if (edg_is_finite(q) && edg_is_finite(q_abs) && q < -rayleigh_bound) {
                v.stability = -1;
                v.n_neg = 1;
                v.tier = EDG_TIER_FAST;
                return v;
            }
        } else if (all_pos) {
            /*
             * Rigorous Weyl SPD certificate:
             *   1. Verify delta_L = ||I - L*X||_F + (2n+2)*u*||L||_F*||X||_F < 0.25
             *      so ||L^{-1}||_2 <= ||X||_F / (1 - delta_L).
             *   2. Compute backward residual ||A - L D L^T||_F and upper bound rho_res.
             *   3. Certify SPD iff min_k D_k > rho_res * (||X||_F / (1 - delta_L))^2 * (1 + 8nu).
             */
            double frob_L_sq = 0.0, frob_X_sq = 0.0, frob_D_sq = 0.0;
            double min_D = D[0];
            for (int i = 0; i < n; ++i) {
                if (D[i] < min_D) min_D = D[i];
                frob_D_sq += D[i] * D[i];
                for (int j = 0; j < n; ++j) {
                    frob_L_sq += L[i][j] * L[i][j];
                    frob_X_sq += X[i][j] * X[i][j];
                }
            }
            double res_LX_sq = 0.0;
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    double s = 0.0;
                    for (int k = 0; k < n; ++k) {
                        s += L[i][k] * X[k][j];
                    }
                    double diff = ((i == j) ? 1.0 : 0.0) - s;
                    res_LX_sq += diff * diff;
                }
            }
            double frob_L = sqrt(frob_L_sq);
            double frob_X = sqrt(frob_X_sq);
            double delta_L = sqrt(res_LX_sq) + (double)(2 * n + 4) * u * frob_L * frob_X;

            if (edg_is_finite(delta_L) && delta_L < 0.25) {
                double res_A_sq = 0.0;
                for (int i = 0; i < n; ++i) {
                    for (int j = 0; j < n; ++j) {
                        double s = 0.0;
                        for (int k = 0; k < n; ++k) {
                            s += L[i][k] * D[k] * L[j][k];
                        }
                        double diff = A[i * n + j] - s;
                        res_A_sq += diff * diff;
                    }
                }
                double frob_A = sqrt(frob_A_sq);
                double frob_D = sqrt(frob_D_sq);
                double rho_res = sqrt(res_A_sq)
                               + (double)(3 * n + 8) * u * (frob_A + frob_L_sq * frob_D)
                               + 1.0e-260;
                double inv_norm_ub = frob_X / (1.0 - delta_L);
                double spd_thresh = rho_res * inv_norm_ub * inv_norm_ub
                                  * (1.0 + (double)(8 * n) * u);
                if (edg_is_finite(spd_thresh) && min_D > spd_thresh) {
                    v.n_pos = n;
                    v.n_zero = 0;
                    v.n_neg = 0;
                    v.stability = 1;
                    v.tier = EDG_TIER_FAST;
                    return v;
                }
            }
        }
    }

    /* Inside Wilkinson tube: escalate to exact multi-word Bareiss symmetric congruence */
    return edg_truss_bareiss_exact(n, A);
}

EDG_COLD int edg_orient2d_bbox_fallback(
    double ax, double ay,
    double bx, double by,
    double cx, double cy,
    int *tier_out)
{
    return edg_orient2d_guard(ax, ay, bx, by, cx, cy, tier_out);
}

EDG_COLD int edg_orient3d_bbox_fallback(
    const double a[3],
    const double b[3],
    const double c[3],
    const double d[3],
    int *tier_out)
{
    return edg_orient3d_guard(a, b, c, d, tier_out);
}
