#ifndef POWERGRID_EXACT_BIGINT_H
#define POWERGRID_EXACT_BIGINT_H

#include <stddef.h>
#include <stdint.h>
#include <string.h>

/*
 * Stack-backed signed multi-word integer arithmetic in strict ISO C11.
 * Zero floating-point types, zero dynamic heap allocation, zero bare asserts.
 * Base 2^32 little-endian limb representation with explicit overflow checks.
 * 160 limbs = 5,120 magnitude bits (>4x Hadamard headroom for 22x22 Bareiss
 * determinants and cleared Schur complements).
 */
#define BIGINT_MAX_LIMBS 160

#define BI_OK 0
#define BI_ERR_OVERFLOW (-1)
#define BI_ERR_DIVZERO (-2)
#define BI_ERR_INEXACT (-3)
#define BI_ERR_PARSE (-4)

typedef struct {
    int sign; /* 0 for zero, +1 for positive, -1 for negative */
    int len;  /* active limbs in [0, BIGINT_MAX_LIMBS]; len == 0 iff sign == 0 */
    uint32_t d[BIGINT_MAX_LIMBS];
} bigint_t;

static inline void bi_zero(bigint_t *a) {
    a->sign = 0;
    a->len = 0;
}

static inline void bi_trim(bigint_t *a) {
    while (a->len > 0 && a->d[a->len - 1] == 0U) {
        a->len--;
    }
    if (a->len == 0) {
        a->sign = 0;
    }
}

static inline void bi_from_i64(bigint_t *a, int64_t v) {
    uint64_t mag;
    if (v == 0) {
        bi_zero(a);
        return;
    }
    if (v > 0) {
        a->sign = 1;
        mag = (uint64_t)v;
    } else {
        a->sign = -1;
        mag = 0ULL - (uint64_t)v; /* defined for INT64_MIN */
    }
    a->d[0] = (uint32_t)(mag & 0xFFFFFFFFULL);
    a->d[1] = (uint32_t)(mag >> 32);
    a->len = (a->d[1] != 0U) ? 2 : 1;
}

static inline void bi_copy(bigint_t *dst, const bigint_t *src) {
    dst->sign = src->sign;
    dst->len = src->len;
    if (src->len > 0) {
        memcpy(dst->d, src->d, (size_t)src->len * sizeof(uint32_t));
    }
}

static inline int bi_is_zero(const bigint_t *a) {
    return a->sign == 0;
}

static inline void bi_negate(bigint_t *a) {
    a->sign = -a->sign;
}

static inline int bi_clz32(uint32_t x) {
    int n = 0;
    if (x == 0U) {
        return 32;
    }
    if ((x & 0xFFFF0000U) == 0U) { n += 16; x <<= 16; }
    if ((x & 0xFF000000U) == 0U) { n += 8;  x <<= 8;  }
    if ((x & 0xF0000000U) == 0U) { n += 4;  x <<= 4;  }
    if ((x & 0xC0000000U) == 0U) { n += 2;  x <<= 2;  }
    if ((x & 0x80000000U) == 0U) { n += 1; }
    return n;
}

static inline int bi_ctz32(uint32_t x) {
    int n = 0;
    if (x == 0U) {
        return 32;
    }
    if ((x & 0x0000FFFFU) == 0U) { n += 16; x >>= 16; }
    if ((x & 0x000000FFU) == 0U) { n += 8;  x >>= 8;  }
    if ((x & 0x0000000FU) == 0U) { n += 4;  x >>= 4;  }
    if ((x & 0x00000003U) == 0U) { n += 2;  x >>= 2;  }
    if ((x & 0x00000001U) == 0U) { n += 1; }
    return n;
}

static inline int bi_bitlen(const bigint_t *a) {
    if (a->len == 0) {
        return 0;
    }
    return (a->len - 1) * 32 + (32 - bi_clz32(a->d[a->len - 1]));
}

static inline int bi_ctz(const bigint_t *a) {
    int i;
    if (a->len == 0) {
        return -1; /* zero has infinite 2-adic valuation */
    }
    for (i = 0; i < a->len; ++i) {
        if (a->d[i] != 0U) {
            return i * 32 + bi_ctz32(a->d[i]);
        }
    }
    return -1;
}

static inline int bi_rshift_exact(bigint_t *a, int shift) {
    int limb_shift, bit_shift, i, new_len;
    if (shift <= 0 || a->len == 0) {
        return BI_OK;
    }
    if (bi_ctz(a) < shift) {
        return BI_ERR_INEXACT;
    }
    limb_shift = shift / 32;
    bit_shift = shift % 32;
    if (limb_shift >= a->len) {
        bi_zero(a);
        return BI_OK;
    }
    new_len = a->len - limb_shift;
    if (bit_shift == 0) {
        for (i = 0; i < new_len; ++i) {
            a->d[i] = a->d[i + limb_shift];
        }
    } else {
        for (i = 0; i < new_len - 1; ++i) {
            a->d[i] = (a->d[i + limb_shift] >> bit_shift) |
                      (a->d[i + limb_shift + 1] << (32 - bit_shift));
        }
        a->d[new_len - 1] = a->d[a->len - 1] >> bit_shift;
    }
    a->len = new_len;
    bi_trim(a);
    return BI_OK;
}

static inline int bi_lshift(bigint_t *a, int shift) {
    int limb_shift, bit_shift, i, new_len;
    uint32_t carry = 0U;
    if (shift <= 0 || a->len == 0) {
        return BI_OK;
    }
    limb_shift = shift / 32;
    bit_shift = shift % 32;
    new_len = a->len + limb_shift + (bit_shift > 0 ? 1 : 0);
    if (new_len > BIGINT_MAX_LIMBS) {
        return BI_ERR_OVERFLOW;
    }
    if (bit_shift == 0) {
        for (i = a->len - 1; i >= 0; --i) {
            a->d[i + limb_shift] = a->d[i];
        }
        for (i = 0; i < limb_shift; ++i) {
            a->d[i] = 0U;
        }
        a->len += limb_shift;
    } else {
        carry = a->d[a->len - 1] >> (32 - bit_shift);
        for (i = a->len - 1; i > 0; --i) {
            a->d[i + limb_shift] = (a->d[i] << bit_shift) |
                                   (a->d[i - 1] >> (32 - bit_shift));
        }
        a->d[limb_shift] = a->d[0] << bit_shift;
        for (i = 0; i < limb_shift; ++i) {
            a->d[i] = 0U;
        }
        if (carry != 0U) {
            a->d[a->len + limb_shift] = carry;
            a->len = a->len + limb_shift + 1;
        } else {
            a->len = a->len + limb_shift;
        }
    }
    bi_trim(a);
    return BI_OK;
}

static inline int bi_cmp_abs(const bigint_t *a, const bigint_t *b) {
    int i;
    if (a->len != b->len) {
        return (a->len > b->len) ? 1 : -1;
    }
    for (i = a->len - 1; i >= 0; --i) {
        if (a->d[i] != b->d[i]) {
            return (a->d[i] > b->d[i]) ? 1 : -1;
        }
    }
    return 0;
}

static inline int bi_add_abs(bigint_t *out, const bigint_t *a, const bigint_t *b) {
    int max_len = (a->len > b->len) ? a->len : b->len;
    uint64_t carry = 0ULL;
    int i;
    for (i = 0; i < max_len; ++i) {
        uint64_t av = (i < a->len) ? (uint64_t)a->d[i] : 0ULL;
        uint64_t bv = (i < b->len) ? (uint64_t)b->d[i] : 0ULL;
        uint64_t sum = av + bv + carry;
        out->d[i] = (uint32_t)(sum & 0xFFFFFFFFULL);
        carry = sum >> 32;
    }
    if (carry != 0ULL) {
        if (max_len >= BIGINT_MAX_LIMBS) {
            return BI_ERR_OVERFLOW;
        }
        out->d[max_len] = (uint32_t)carry;
        out->len = max_len + 1;
    } else {
        out->len = max_len;
    }
    bi_trim(out);
    return BI_OK;
}

/* Requires |a| >= |b|. */
static inline void bi_sub_abs(bigint_t *out, const bigint_t *a, const bigint_t *b) {
    uint64_t borrow = 0ULL;
    int i;
    for (i = 0; i < a->len; ++i) {
        uint64_t av = (uint64_t)a->d[i];
        uint64_t bv = (i < b->len) ? (uint64_t)b->d[i] : 0ULL;
        uint64_t sub = bv + borrow;
        if (av >= sub) {
            out->d[i] = (uint32_t)(av - sub);
            borrow = 0ULL;
        } else {
            out->d[i] = (uint32_t)((1ULL << 32) + av - sub);
            borrow = 1ULL;
        }
    }
    out->len = a->len;
    bi_trim(out);
}

static inline int bi_add(bigint_t *out, const bigint_t *a, const bigint_t *b) {
    bigint_t tmp;
    int rc;
    if (a->sign == 0) {
        bi_copy(out, b);
        return BI_OK;
    }
    if (b->sign == 0) {
        bi_copy(out, a);
        return BI_OK;
    }
    if (a->sign == b->sign) {
        rc = bi_add_abs(&tmp, a, b);
        if (rc != BI_OK) {
            return rc;
        }
        tmp.sign = (tmp.len > 0) ? a->sign : 0;
        bi_copy(out, &tmp);
        return BI_OK;
    }
    {
        int cmp = bi_cmp_abs(a, b);
        if (cmp == 0) {
            bi_zero(out);
            return BI_OK;
        }
        if (cmp > 0) {
            bi_sub_abs(&tmp, a, b);
            tmp.sign = a->sign;
        } else {
            bi_sub_abs(&tmp, b, a);
            tmp.sign = b->sign;
        }
        bi_copy(out, &tmp);
        return BI_OK;
    }
}

static inline int bi_sub(bigint_t *out, const bigint_t *a, const bigint_t *b) {
    bigint_t nb;
    bi_copy(&nb, b);
    nb.sign = -nb.sign;
    return bi_add(out, a, &nb);
}

static inline int bi_mul(bigint_t *out, const bigint_t *a, const bigint_t *b) {
    uint32_t prod[BIGINT_MAX_LIMBS];
    int i, j, res_len;
    if (a->sign == 0 || b->sign == 0) {
        bi_zero(out);
        return BI_OK;
    }
    res_len = a->len + b->len;
    if (res_len > BIGINT_MAX_LIMBS) {
        return BI_ERR_OVERFLOW;
    }
    memset(prod, 0, (size_t)res_len * sizeof(uint32_t));
    for (i = 0; i < a->len; ++i) {
        uint64_t av = (uint64_t)a->d[i];
        uint64_t carry = 0ULL;
        for (j = 0; j < b->len; ++j) {
            uint64_t cur = (uint64_t)prod[i + j] + av * (uint64_t)b->d[j] + carry;
            prod[i + j] = (uint32_t)(cur & 0xFFFFFFFFULL);
            carry = cur >> 32;
        }
        prod[i + b->len] = (uint32_t)carry;
    }
    out->sign = (a->sign == b->sign) ? 1 : -1;
    out->len = res_len;
    memcpy(out->d, prod, (size_t)res_len * sizeof(uint32_t));
    bi_trim(out);
    return BI_OK;
}

/* Exact division: computes out = a / b and fails with BI_ERR_INEXACT if remainder != 0. */
static inline int bi_div_exact(bigint_t *out, const bigint_t *a, const bigint_t *b) {
    int n, m, s, i, j;
    uint32_t un[BIGINT_MAX_LIMBS + 2];
    uint32_t vn[BIGINT_MAX_LIMBS];
    bigint_t q;

    if (b->sign == 0) {
        return BI_ERR_DIVZERO;
    }
    if (a->sign == 0) {
        bi_zero(out);
        return BI_OK;
    }
    if (b->len == 1 && b->d[0] == 1U) {
        bi_copy(out, a);
        out->sign = (a->sign == b->sign) ? 1 : -1;
        return BI_OK;
    }
    {
        int cmp = bi_cmp_abs(a, b);
        if (cmp < 0) {
            return BI_ERR_INEXACT;
        }
        if (cmp == 0) {
            out->sign = (a->sign == b->sign) ? 1 : -1;
            out->len = 1;
            out->d[0] = 1U;
            return BI_OK;
        }
    }

    if (b->len == 1) {
        uint64_t div = (uint64_t)b->d[0];
        uint64_t rem = 0ULL;
        bi_zero(&q);
        q.len = a->len;
        for (i = a->len - 1; i >= 0; --i) {
            uint64_t cur = (rem << 32) | (uint64_t)a->d[i];
            q.d[i] = (uint32_t)(cur / div);
            rem = cur % div;
        }
        if (rem != 0ULL) {
            return BI_ERR_INEXACT;
        }
        q.sign = (a->sign == b->sign) ? 1 : -1;
        bi_trim(&q);
        bi_copy(out, &q);
        return BI_OK;
    }

    /* Knuth Algorithm D (base 2^32, strict ISO C11 uint64_t arithmetic). */
    n = b->len;
    m = a->len - n;
    s = bi_clz32(b->d[n - 1]);

    if (s > 0) {
        for (i = n - 1; i > 0; --i) {
            vn[i] = (b->d[i] << s) | (b->d[i - 1] >> (32 - s));
        }
        vn[0] = b->d[0] << s;

        un[a->len] = a->d[a->len - 1] >> (32 - s);
        for (i = a->len - 1; i > 0; --i) {
            un[i] = (a->d[i] << s) | (a->d[i - 1] >> (32 - s));
        }
        un[0] = a->d[0] << s;
    } else {
        for (i = 0; i < n; ++i) {
            vn[i] = b->d[i];
        }
        un[a->len] = 0U;
        for (i = 0; i < a->len; ++i) {
            un[i] = a->d[i];
        }
    }

    bi_zero(&q);
    q.len = m + 1;

    for (j = m; j >= 0; --j) {
        uint64_t num = ((uint64_t)un[j + n] << 32) | (uint64_t)un[j + n - 1];
        uint64_t qhat = num / (uint64_t)vn[n - 1];
        uint64_t rhat = num % (uint64_t)vn[n - 1];

        while (qhat >= (1ULL << 32) ||
               (rhat < (1ULL << 32) &&
                qhat * (uint64_t)vn[n - 2] > ((rhat << 32) | (uint64_t)un[j + n - 2]))) {
            qhat--;
            rhat += (uint64_t)vn[n - 1];
            if (rhat >= (1ULL << 32)) {
                break;
            }
        }

        /* Multiply and subtract: un[j..j+n] -= qhat * vn[0..n-1] */
        {
            uint64_t k = 0ULL;
            int64_t t;
            for (i = 0; i < n; ++i) {
                uint64_t p = qhat * (uint64_t)vn[i];
                t = (int64_t)un[j + i] - (int64_t)(p & 0xFFFFFFFFULL) - (int64_t)k;
                un[j + i] = (uint32_t)(t & 0xFFFFFFFFLL);
                k = (p >> 32) - (uint64_t)(t >> 32);
            }
            t = (int64_t)un[j + n] - (int64_t)k;
            un[j + n] = (uint32_t)(t & 0xFFFFFFFFLL);

            if (t < 0) {
                uint64_t carry = 0ULL;
                qhat--;
                for (i = 0; i < n; ++i) {
                    uint64_t sum = (uint64_t)un[j + i] + (uint64_t)vn[i] + carry;
                    un[j + i] = (uint32_t)(sum & 0xFFFFFFFFULL);
                    carry = sum >> 32;
                }
                un[j + n] = (uint32_t)((uint64_t)un[j + n] + carry);
            }
        }
        q.d[j] = (uint32_t)qhat;
    }

    /* Check exact remainder == 0 (un[0..n-1] must be identically zero). */
    for (i = 0; i < n; ++i) {
        if (un[i] != 0U) {
            return BI_ERR_INEXACT;
        }
    }

    q.sign = (a->sign == b->sign) ? 1 : -1;
    bi_trim(&q);
    bi_copy(out, &q);
    return BI_OK;
}

/* Parse a signed decimal string into bigint_t (zero floats). */
static inline int bi_from_decimal(bigint_t *out, const char *s) {
    int neg = 0;
    int saw_digit = 0;
    bi_zero(out);
    if (s == NULL) {
        return BI_ERR_PARSE;
    }
    while (*s == ' ' || *s == '\t' || *s == '\n' || *s == '\r') {
        s++;
    }
    if (*s == '-') {
        neg = 1;
        s++;
    } else if (*s == '+') {
        s++;
    }
    while (*s >= '0' && *s <= '9') {
        uint64_t carry = (uint64_t)(*s - '0');
        int i;
        saw_digit = 1;
        for (i = 0; i < out->len; ++i) {
            uint64_t cur = (uint64_t)out->d[i] * 10ULL + carry;
            out->d[i] = (uint32_t)(cur & 0xFFFFFFFFULL);
            carry = cur >> 32;
        }
        if (carry != 0ULL) {
            if (out->len >= BIGINT_MAX_LIMBS) {
                return BI_ERR_OVERFLOW;
            }
            out->d[out->len] = (uint32_t)carry;
            out->len++;
        }
        s++;
    }
    if (!saw_digit) {
        return BI_ERR_PARSE;
    }
    if (out->len > 0) {
        out->sign = neg ? -1 : 1;
    } else {
        out->sign = 0;
    }
    return BI_OK;
}

#endif /* POWERGRID_EXACT_BIGINT_H */
