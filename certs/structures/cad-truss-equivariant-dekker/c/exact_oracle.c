/*
 * exact_oracle.c
 *
 * Independent zero-float, zero-<math.h>, zero-heap-allocation ISO C11 exact
 * integer oracle for cross-validating:
 *   1. orient2d on raw IEEE-754 binary64 bit patterns (uint64_t hex),
 *   2. orient3d on raw IEEE-754 binary64 bit patterns (uint64_t hex),
 *   3. symmetric n x n stiffness matrix K_T Sylvester inertia (n <= 8) on
 *      raw IEEE-754 binary64 bit patterns (uint64_t hex) AND exact integer-scaled
 *      matrices.
 *
 * Deliberately shares ZERO code with equivariant_dekker_guard.c or Python.
 * Uses base-2^30 signed multi-word integers (independent radix from base-2^32)
 * and reads a line-oriented text protocol on stdin:
 *   O2 <6 hex u64>
 *   O3 <12 hex u64>
 *   KT <n> <n*n hex u64>
 *   KTI <n> <n*n decimal signed i64>
 * Emits one deterministic verdict line per input record.
 */

#include <inttypes.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define ZO_BASE_BITS 30
#define ZO_BASE      (1U << ZO_BASE_BITS)
#define ZO_MASK      (ZO_BASE - 1U)
#define ZO_MAX_WORDS 320 /* 9,600 bits: independent radix & width */
#define ZO_MAX_N     8

typedef struct {
    int neg; /* 0 for zero or positive, 1 for negative */
    int n;   /* number of base-2^30 words, 0 iff value == 0 */
    uint32_t w[ZO_MAX_WORDS];
} zo_int_t;

static void zo_zero(zo_int_t *x)
{
    x->neg = 0;
    x->n = 0;
}

static void zo_norm(zo_int_t *x)
{
    while (x->n > 0 && x->w[x->n - 1] == 0U) {
        x->n--;
    }
    if (x->n == 0) {
        x->neg = 0;
    }
}

static int zo_sign(const zo_int_t *x)
{
    if (x->n == 0) return 0;
    return x->neg ? -1 : 1;
}

static void zo_set_i64(zo_int_t *x, int64_t v)
{
    if (v == 0) {
        zo_zero(x);
        return;
    }
    uint64_t mag;
    if (v < 0) {
        x->neg = 1;
        mag = (uint64_t)(-(v + 1)) + 1ULL;
    } else {
        x->neg = 0;
        mag = (uint64_t)v;
    }
    x->n = 0;
    while (mag > 0ULL) {
        x->w[x->n++] = (uint32_t)(mag & ZO_MASK);
        mag >>= ZO_BASE_BITS;
    }
}

static void zo_set_u64(zo_int_t *x, int neg, uint64_t mag)
{
    if (mag == 0ULL) {
        zo_zero(x);
        return;
    }
    x->neg = neg ? 1 : 0;
    x->n = 0;
    while (mag > 0ULL) {
        x->w[x->n++] = (uint32_t)(mag & ZO_MASK);
        mag >>= ZO_BASE_BITS;
    }
}

static void zo_copy(zo_int_t *dst, const zo_int_t *src)
{
    dst->neg = src->neg;
    dst->n = src->n;
    if (src->n > 0) {
        memcpy(dst->w, src->w, (size_t)src->n * sizeof(uint32_t));
    }
}

static int zo_shl(zo_int_t *dst, const zo_int_t *src, int shift)
{
    if (src->n == 0) {
        zo_zero(dst);
        return 1;
    }
    if (shift < 0) return 0;
    if (shift == 0) {
        zo_copy(dst, src);
        return 1;
    }
    int ws = shift / ZO_BASE_BITS;
    int bs = shift % ZO_BASE_BITS;
    int total = src->n + ws + (bs > 0 ? 1 : 0);
    if (total > ZO_MAX_WORDS) return 0;

    zo_int_t out;
    out.neg = src->neg;
    for (int i = 0; i < total; ++i) out.w[i] = 0U;

    uint64_t carry = 0ULL;
    for (int i = 0; i < src->n; ++i) {
        uint64_t cur = (((uint64_t)src->w[i]) << bs) | carry;
        out.w[i + ws] = (uint32_t)(cur & ZO_MASK);
        carry = cur >> ZO_BASE_BITS;
    }
    if (bs > 0) {
        out.w[src->n + ws] = (uint32_t)carry;
    }
    out.n = total;
    zo_norm(&out);
    zo_copy(dst, &out);
    return 1;
}

static int zo_cmp_mag(const zo_int_t *a, const zo_int_t *b)
{
    if (a->n != b->n) return (a->n < b->n) ? -1 : 1;
    for (int i = a->n - 1; i >= 0; --i) {
        if (a->w[i] != b->w[i]) return (a->w[i] < b->w[i]) ? -1 : 1;
    }
    return 0;
}

static int zo_add_mag(zo_int_t *out, const zo_int_t *a, const zo_int_t *b)
{
    int m = (a->n > b->n) ? a->n : b->n;
    if (m + 1 > ZO_MAX_WORDS) return 0;
    uint64_t carry = 0ULL;
    for (int i = 0; i < m; ++i) {
        uint64_t s = carry;
        if (i < a->n) s += a->w[i];
        if (i < b->n) s += b->w[i];
        out->w[i] = (uint32_t)(s & ZO_MASK);
        carry = s >> ZO_BASE_BITS;
    }
    if (carry) {
        out->w[m] = (uint32_t)carry;
        out->n = m + 1;
    } else {
        out->n = m;
    }
    zo_norm(out);
    return 1;
}

static void zo_sub_mag(zo_int_t *out, const zo_int_t *a, const zo_int_t *b)
{
    int64_t borrow = 0;
    for (int i = 0; i < a->n; ++i) {
        int64_t d = (int64_t)a->w[i] - (i < b->n ? (int64_t)b->w[i] : 0) - borrow;
        if (d < 0) {
            d += (int64_t)ZO_BASE;
            borrow = 1;
        } else {
            borrow = 0;
        }
        out->w[i] = (uint32_t)d;
    }
    out->n = a->n;
    zo_norm(out);
}

static int zo_add(zo_int_t *out, const zo_int_t *a, const zo_int_t *b)
{
    zo_int_t tmp;
    if (a->n == 0) { zo_copy(out, b); return 1; }
    if (b->n == 0) { zo_copy(out, a); return 1; }
    if (a->neg == b->neg) {
        tmp.neg = a->neg;
        if (!zo_add_mag(&tmp, a, b)) return 0;
        zo_copy(out, &tmp);
        return 1;
    }
    int c = zo_cmp_mag(a, b);
    if (c == 0) { zo_zero(out); return 1; }
    if (c > 0) {
        tmp.neg = a->neg;
        zo_sub_mag(&tmp, a, b);
    } else {
        tmp.neg = b->neg;
        zo_sub_mag(&tmp, b, a);
    }
    zo_copy(out, &tmp);
    return 1;
}

static int zo_sub(zo_int_t *out, const zo_int_t *a, const zo_int_t *b)
{
    zo_int_t nb;
    zo_copy(&nb, b);
    if (nb.n > 0) nb.neg = !nb.neg;
    return zo_add(out, a, &nb);
}

static int zo_mul(zo_int_t *out, const zo_int_t *a, const zo_int_t *b)
{
    if (a->n == 0 || b->n == 0) {
        zo_zero(out);
        return 1;
    }
    int total = a->n + b->n;
    if (total > ZO_MAX_WORDS) return 0;
    zo_int_t tmp;
    tmp.neg = (a->neg != b->neg) ? 1 : 0;
    tmp.n = total;
    for (int i = 0; i < total; ++i) tmp.w[i] = 0U;

    for (int i = 0; i < a->n; ++i) {
        uint64_t carry = 0ULL;
        uint64_t ai = a->w[i];
        for (int j = 0; j < b->n; ++j) {
            uint64_t cur = ai * (uint64_t)b->w[j] + (uint64_t)tmp.w[i + j] + carry;
            tmp.w[i + j] = (uint32_t)(cur & ZO_MASK);
            carry = cur >> ZO_BASE_BITS;
        }
        tmp.w[i + b->n] = (uint32_t)carry;
    }
    zo_norm(&tmp);
    zo_copy(out, &tmp);
    return 1;
}

static int zo_bitlen(const zo_int_t *x)
{
    if (x->n == 0) return 0;
    int bits = (x->n - 1) * ZO_BASE_BITS;
    uint32_t top = x->w[x->n - 1];
    while (top > 0U) {
        bits++;
        top >>= 1;
    }
    return bits;
}

static int zo_getbit(const zo_int_t *x, int bit)
{
    int idx = bit / ZO_BASE_BITS;
    int off = bit % ZO_BASE_BITS;
    if (idx < 0 || idx >= x->n) return 0;
    return (int)((x->w[idx] >> off) & 1U);
}

static void zo_setbit(zo_int_t *x, int bit)
{
    int idx = bit / ZO_BASE_BITS;
    int off = bit % ZO_BASE_BITS;
    if (idx >= x->n) {
        for (int i = x->n; i <= idx; ++i) x->w[i] = 0U;
        x->n = idx + 1;
    }
    x->w[idx] |= (1U << off);
}

static int zo_divexact(zo_int_t *q_out, const zo_int_t *u, const zo_int_t *v)
{
    if (v->n == 0) return 0;
    if (u->n == 0) { zo_zero(q_out); return 1; }
    if (zo_cmp_mag(u, v) < 0) return 0;
    int res_neg = (u->neg != v->neg) ? 1 : 0;

    zo_int_t q, rem, dv;
    zo_zero(&q);
    zo_zero(&rem);
    zo_copy(&dv, v);
    dv.neg = 0;

    int nb = zo_bitlen(u);
    for (int i = nb - 1; i >= 0; --i) {
        if (!zo_shl(&rem, &rem, 1)) return 0;
        if (zo_getbit(u, i)) {
            if (rem.n == 0) { rem.w[0] = 1U; rem.n = 1; rem.neg = 0; }
            else rem.w[0] |= 1U;
        }
        if (zo_cmp_mag(&rem, &dv) >= 0) {
            zo_sub_mag(&rem, &rem, &dv);
            zo_setbit(&q, i);
        }
    }
    if (rem.n != 0) return 0;
    q.neg = (q.n > 0) ? res_neg : 0;
    zo_copy(q_out, &q);
    return 1;
}

/* Decode IEEE-754 binary64 bit pattern (zero float types!) */
typedef struct {
    int neg;
    uint64_t mant;
    int exp2;
} zo_fp64_t;

static int zo_decode_u64(uint64_t bits, zo_fp64_t *out)
{
    uint64_t e = (bits >> 52) & 0x7FFULL;
    uint64_t f = bits & 0x000FFFFFFFFFFFFFULL;
    int neg = (int)((bits >> 63) & 1ULL);
    if (e == 0x7FFULL) return 0; /* Inf or NaN */
    if (e == 0ULL) {
        out->neg = (f == 0ULL) ? 0 : neg;
        out->mant = f;
        out->exp2 = (f == 0ULL) ? 0 : -1074;
        return 1;
    }
    out->neg = neg;
    out->mant = (1ULL << 52) | f;
    out->exp2 = (int)e - 1023 - 52;
    return 1;
}

static int zo_orient2d_bits(const uint64_t bits[6], int *sgn_out)
{
    zo_fp64_t fp[6];
    int ex = 1000000, ey = 1000000;
    for (int i = 0; i < 6; ++i) {
        if (!zo_decode_u64(bits[i], &fp[i])) return 0;
    }
    for (int i = 0; i < 3; ++i) {
        if (fp[2 * i].mant != 0ULL && fp[2 * i].exp2 < ex) ex = fp[2 * i].exp2;
        if (fp[2 * i + 1].mant != 0ULL && fp[2 * i + 1].exp2 < ey) ey = fp[2 * i + 1].exp2;
    }
    if (ex == 1000000 || ey == 1000000) { *sgn_out = 0; return 1; }

    zo_int_t X[3], Y[3], base;
    for (int i = 0; i < 3; ++i) {
        zo_set_u64(&base, fp[2 * i].neg, fp[2 * i].mant);
        if (!zo_shl(&X[i], &base, fp[2 * i].mant ? (fp[2 * i].exp2 - ex) : 0)) return 0;
        zo_set_u64(&base, fp[2 * i + 1].neg, fp[2 * i + 1].mant);
        if (!zo_shl(&Y[i], &base, fp[2 * i + 1].mant ? (fp[2 * i + 1].exp2 - ey) : 0)) return 0;
    }
    zo_int_t dx1, dy1, dx2, dy2, p1, p2, det;
    if (!zo_sub(&dx1, &X[0], &X[2]) || !zo_sub(&dy1, &Y[0], &Y[2]) ||
        !zo_sub(&dx2, &X[1], &X[2]) || !zo_sub(&dy2, &Y[1], &Y[2]) ||
        !zo_mul(&p1, &dx1, &dy2) || !zo_mul(&p2, &dy1, &dx2) ||
        !zo_sub(&det, &p1, &p2)) return 0;
    *sgn_out = zo_sign(&det);
    return 1;
}

static int zo_orient3d_bits(const uint64_t bits[12], int *sgn_out)
{
    zo_fp64_t fp[4][3];
    int emin[3] = { 1000000, 1000000, 1000000 };
    for (int i = 0; i < 4; ++i) {
        for (int k = 0; k < 3; ++k) {
            if (!zo_decode_u64(bits[3 * i + k], &fp[i][k])) return 0;
            if (fp[i][k].mant != 0ULL && fp[i][k].exp2 < emin[k]) emin[k] = fp[i][k].exp2;
        }
    }
    if (emin[0] == 1000000 || emin[1] == 1000000 || emin[2] == 1000000) {
        *sgn_out = 0;
        return 1;
    }
    zo_int_t P[4][3], D[3][3], base;
    for (int i = 0; i < 4; ++i) {
        for (int k = 0; k < 3; ++k) {
            zo_set_u64(&base, fp[i][k].neg, fp[i][k].mant);
            if (!zo_shl(&P[i][k], &base, fp[i][k].mant ? (fp[i][k].exp2 - emin[k]) : 0)) return 0;
        }
    }
    for (int i = 0; i < 3; ++i) {
        for (int k = 0; k < 3; ++k) {
            if (!zo_sub(&D[i][k], &P[i][k], &P[3][k])) return 0;
        }
    }
    zo_int_t a, b, c, t, acc;
    zo_zero(&acc);
    int idx[3][4] = {
        {1, 2, 2, 1},
        {2, 0, 0, 2},
        {0, 1, 1, 0}
    };
    for (int r = 0; r < 3; ++r) {
        if (!zo_mul(&a, &D[idx[r][0]][0], &D[idx[r][1]][1]) ||
            !zo_mul(&b, &D[idx[r][2]][0], &D[idx[r][3]][1]) ||
            !zo_sub(&c, &a, &b) ||
            !zo_mul(&t, &D[r][2], &c) ||
            !zo_add(&acc, &acc, &t)) return 0;
    }
    *sgn_out = zo_sign(&acc);
    return 1;
}

static int zo_inertia_mat(int n, zo_int_t M[ZO_MAX_N][ZO_MAX_N],
                          int *npos, int *nzero, int *nneg)
{
    zo_int_t prev;
    zo_set_i64(&prev, 1);
    int pos = 0, zer = 0, neg = 0;

    for (int k = 0; k < n; ++k) {
        int piv = -1;
        for (int i = k; i < n; ++i) {
            if (M[i][i].n != 0) { piv = i; break; }
        }
        if (piv == -1) {
            int p = -1, q = -1;
            for (int i = k; i < n && p == -1; ++i) {
                for (int j = i + 1; j < n; ++j) {
                    if (M[i][j].n != 0) { p = i; q = j; break; }
                }
            }
            if (p == -1) {
                zer += (n - k);
                break;
            }
            zo_int_t orig_pq, two_pq;
            zo_copy(&orig_pq, &M[p][q]);
            for (int r = k; r < n; ++r) {
                if (r == p) continue;
                if (!zo_add(&M[p][r], &M[p][r], &M[q][r])) return 0;
                zo_copy(&M[r][p], &M[p][r]);
            }
            if (!zo_add(&two_pq, &orig_pq, &orig_pq)) return 0;
            zo_copy(&M[p][p], &two_pq);
            piv = p;
        }
        if (piv != k) {
            for (int r = k; r < n; ++r) {
                zo_int_t tmp;
                zo_copy(&tmp, &M[k][r]);
                zo_copy(&M[k][r], &M[piv][r]);
                zo_copy(&M[piv][r], &tmp);
            }
            for (int r = k; r < n; ++r) {
                zo_int_t tmp;
                zo_copy(&tmp, &M[r][k]);
                zo_copy(&M[r][k], &M[r][piv]);
                zo_copy(&M[r][piv], &tmp);
            }
        }
        int sgn = zo_sign(&M[k][k]) * zo_sign(&prev);
        if (sgn > 0) pos++;
        else if (sgn < 0) neg++;
        else zer++;

        zo_int_t pk;
        zo_copy(&pk, &M[k][k]);
        for (int i = k + 1; i < n; ++i) {
            for (int j = i; j < n; ++j) {
                zo_int_t p1, p2, num, quot;
                if (!zo_mul(&p1, &pk, &M[i][j]) ||
                    !zo_mul(&p2, &M[i][k], &M[k][j]) ||
                    !zo_sub(&num, &p1, &p2) ||
                    !zo_divexact(&quot, &num, &prev)) return 0;
                zo_copy(&M[i][j], &quot);
                if (i != j) zo_copy(&M[j][i], &quot);
            }
        }
        zo_copy(&prev, &pk);
    }
    *npos = pos;
    *nzero = zer;
    *nneg = neg;
    return 1;
}

static int zo_kt_bits(int n, const uint64_t *bits, int *npos, int *nzero, int *nneg)
{
    if (n <= 0 || n > ZO_MAX_N) return 0;
    zo_fp64_t fp[ZO_MAX_N][ZO_MAX_N];
    int emin = 1000000;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            if (!zo_decode_u64(bits[i * n + j], &fp[i][j])) return 0;
            if (fp[i][j].mant != 0ULL && fp[i][j].exp2 < emin) emin = fp[i][j].exp2;
        }
    }
    if (emin == 1000000) {
        *npos = 0; *nzero = n; *nneg = 0;
        return 1;
    }
    zo_int_t M[ZO_MAX_N][ZO_MAX_N], base;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            zo_set_u64(&base, fp[i][j].neg, fp[i][j].mant);
            if (!zo_shl(&M[i][j], &base, fp[i][j].mant ? (fp[i][j].exp2 - emin) : 0)) return 0;
        }
    }
    return zo_inertia_mat(n, M, npos, nzero, nneg);
}

int main(void)
{
    char tag[16];
    while (scanf("%15s", tag) == 1) {
        if (strcmp(tag, "O2") == 0) {
            uint64_t bits[6];
            for (int i = 0; i < 6; ++i) {
                if (scanf("%" SCNx64, &bits[i]) != 1) return 2;
            }
            int sgn = 0;
            if (!zo_orient2d_bits(bits, &sgn)) {
                printf("ERR\n");
            } else {
                printf("%d\n", sgn);
            }
        } else if (strcmp(tag, "O3") == 0) {
            uint64_t bits[12];
            for (int i = 0; i < 12; ++i) {
                if (scanf("%" SCNx64, &bits[i]) != 1) return 2;
            }
            int sgn = 0;
            if (!zo_orient3d_bits(bits, &sgn)) {
                printf("ERR\n");
            } else {
                printf("%d\n", sgn);
            }
        } else if (strcmp(tag, "KT") == 0) {
            int n = 0;
            if (scanf("%d", &n) != 1 || n <= 0 || n > ZO_MAX_N) return 2;
            uint64_t bits[ZO_MAX_N * ZO_MAX_N];
            for (int i = 0; i < n * n; ++i) {
                if (scanf("%" SCNx64, &bits[i]) != 1) return 2;
            }
            int np = 0, nz = 0, nn = 0;
            if (!zo_kt_bits(n, bits, &np, &nz, &nn)) {
                printf("ERR\n");
            } else {
                int stab = (nn > 0) ? -1 : ((nz > 0) ? 0 : 1);
                printf("%d %d %d %d\n", stab, np, nz, nn);
            }
        } else if (strcmp(tag, "KTI") == 0) {
            int n = 0;
            if (scanf("%d", &n) != 1 || n <= 0 || n > ZO_MAX_N) return 2;
            zo_int_t M[ZO_MAX_N][ZO_MAX_N];
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) {
                    int64_t val = 0;
                    if (scanf("%" SCNd64, &val) != 1) return 2;
                    zo_set_i64(&M[i][j], val);
                }
            }
            int np = 0, nz = 0, nn = 0;
            if (!zo_inertia_mat(n, M, &np, &nz, &nn)) {
                printf("ERR\n");
            } else {
                int stab = (nn > 0) ? -1 : ((nz > 0) ? 0 : 1);
                printf("%d %d %d %d\n", stab, np, nz, nn);
            }
        } else {
            return 3;
        }
    }
    return 0;
}
