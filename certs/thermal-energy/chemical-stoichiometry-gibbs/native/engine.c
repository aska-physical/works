#include "engine.h"

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#endif

/* Checked oracle and range proof. Narrow means every multiplicand fits
   signed 32 bits. Products and accumulators always use 64 bits. */
bool preflight(Kind kind, const Batch *b, Result *oracle, bool *narrow)
{
    if (!b->n || b->n > CAPACITY || (unsigned)kind >= KINDS)
        return false;
    *narrow = true;
    for (size_t i = 0; i < b->n; ++i) {
        int64_t residual = 0;
        if (kind == ACTION) {
            int64_t flux[2];
            for (size_t side = 0; side < 2; ++side) {
                int64_t product = b->x[4 * side][i];
                if (product <= 0)
                    return false;
                for (size_t j = 1; j <= 3; ++j) {
                    int64_t c = b->x[4 * side + j][i];
                    if (c > INT32_MAX || product > INT32_MAX)
                        *narrow = false;
                    if (c < 0 || __builtin_mul_overflow(product, c, &product))
                        return false;
                }
                flux[side] = product;
            }
            oracle->forward[i] = flux[0];
            oracle->backward[i] = flux[1];
            residual = flux[0] - flux[1]; /* both in [0, INT64_MAX] */
        } else {
            for (size_t j = 0; j < TERMS; ++j) {
                const int64_t w = b->x[j][i];
                int64_t v = b->x[TERMS + j][i];
                if (kind == MOIETY) {
                    const int64_t initial = b->x[2 * TERMS + j][i];
                    if (w < 0 || v < 0 || initial < 0)
                        return false;
                    v -= initial;
                }
                if (v < INT32_MIN || v > INT32_MAX || w < INT32_MIN || w > INT32_MAX)
                    *narrow = false;
                int64_t term;
                if (__builtin_mul_overflow(w, v, &term) ||
                    __builtin_add_overflow(residual, term, &residual))
                    return false;
            }
        }
        oracle->residual[i] = residual;
        oracle->sign[i] = residual > 0 ? 1 : residual < 0 ? -1 : 0;
        if (b->claim[i] != residual)
            return false;
    }
    return true;
}

static void tail(Kind kind, const Batch *b, Result *out, size_t first)
{
    for (size_t i = first; i < b->n; ++i) {
        int64_t r = 0;
        if (kind == ACTION) {
            out->forward[i] = b->x[0][i] * b->x[1][i] * b->x[2][i] * b->x[3][i];
            out->backward[i] = b->x[4][i] * b->x[5][i] * b->x[6][i] * b->x[7][i];
            r = out->forward[i] - out->backward[i];
        } else {
            for (size_t j = 0; j < TERMS; ++j) {
                int64_t delta = b->x[TERMS + j][i];
                if (kind == MOIETY)
                    delta -= b->x[2 * TERMS + j][i];
                r += delta * b->x[j][i];
            }
        }
        out->residual[i] = r;
        out->sign[i] = (r > 0) - (r < 0);
    }
}

static void scalar(Kind kind, const Batch *b, Result *out, bool narrow)
{
    (void)narrow;
    tail(kind, b, out, 0);
}

#if defined(__x86_64__) || defined(__i386__)
#define AVX2 __attribute__((target("avx2")))
#define AVX512F __attribute__((target("avx512f")))

/* Neither ISA needs a packed 64 x 64 multiply. For wide operands, form
   ab mod 2^64 = lo(a)lo(b) + 2^32(hi(a)lo(b) + lo(a)hi(b)).
   Preflight proves the resulting bits represent the exact signed product. */
static inline AVX2 __m256i mul4(__m256i a, __m256i b, bool narrow)
{
    if (narrow)
        return _mm256_mul_epi32(a, b);
    __m256i cross = _mm256_add_epi64(
        _mm256_mul_epu32(_mm256_srli_epi64(a, 32), b),
        _mm256_mul_epu32(_mm256_srli_epi64(b, 32), a));
    return _mm256_add_epi64(_mm256_mul_epu32(a, b), _mm256_slli_epi64(cross, 32));
}

static inline AVX2 __m256i load4(const int64_t *p)
{
    return _mm256_loadu_si256((const __m256i_u *)p);
}

static AVX2 void avx2(Kind kind, const Batch *b, Result *out, bool narrow)
{
    size_t i = 0;
    const __m256i zero = _mm256_setzero_si256();
    for (; i + 4 <= b->n; i += 4) {
        __m256i r = zero;
        if (kind == ACTION) {
            __m256i f = load4(&b->x[0][i]);
            __m256i g = load4(&b->x[4][i]);
            for (size_t j = 1; j <= 3; ++j) {
                f = mul4(f, load4(&b->x[j][i]), narrow);
                g = mul4(g, load4(&b->x[j + 4][i]), narrow);
            }
            _mm256_storeu_si256((__m256i_u *)&out->forward[i], f);
            _mm256_storeu_si256((__m256i_u *)&out->backward[i], g);
            r = _mm256_sub_epi64(f, g);
        } else {
            for (size_t j = 0; j < TERMS; ++j) {
                __m256i v = load4(&b->x[TERMS + j][i]);
                if (kind == MOIETY)
                    v = _mm256_sub_epi64(v, load4(&b->x[2 * TERMS + j][i]));
                r = _mm256_add_epi64(r, mul4(load4(&b->x[j][i]), v, narrow));
            }
        }
        __m256i sign = _mm256_sub_epi64(_mm256_cmpgt_epi64(zero, r),
                                         _mm256_cmpgt_epi64(r, zero));
        _mm256_storeu_si256((__m256i_u *)&out->residual[i], r);
        _mm256_storeu_si256((__m256i_u *)&out->sign[i], sign);
    }
    tail(kind, b, out, i);
}

static inline AVX512F __m512i mul8(__m512i a, __m512i b, bool narrow)
{
    if (narrow)
        return _mm512_mul_epi32(a, b);
    __m512i cross = _mm512_add_epi64(
        _mm512_mul_epu32(_mm512_srli_epi64(a, 32), b),
        _mm512_mul_epu32(_mm512_srli_epi64(b, 32), a));
    return _mm512_add_epi64(_mm512_mul_epu32(a, b), _mm512_slli_epi64(cross, 32));
}

static AVX512F void avx512f(Kind kind, const Batch *b, Result *out, bool narrow)
{
    size_t i = 0;
    const __m512i zero = _mm512_setzero_si512();
    for (; i + 8 <= b->n; i += 8) {
        __m512i r = zero;
        if (kind == ACTION) {
            __m512i f = _mm512_loadu_si512(&b->x[0][i]);
            __m512i g = _mm512_loadu_si512(&b->x[4][i]);
            for (size_t j = 1; j <= 3; ++j) {
                f = mul8(f, _mm512_loadu_si512(&b->x[j][i]), narrow);
                g = mul8(g, _mm512_loadu_si512(&b->x[j + 4][i]), narrow);
            }
            _mm512_storeu_si512(&out->forward[i], f);
            _mm512_storeu_si512(&out->backward[i], g);
            r = _mm512_sub_epi64(f, g);
        } else {
            for (size_t j = 0; j < TERMS; ++j) {
                __m512i v = _mm512_loadu_si512(&b->x[TERMS + j][i]);
                if (kind == MOIETY)
                    v = _mm512_sub_epi64(v, _mm512_loadu_si512(&b->x[2 * TERMS + j][i]));
                r = _mm512_add_epi64(r, mul8(_mm512_loadu_si512(&b->x[j][i]), v, narrow));
            }
        }
        __m512i sign = _mm512_maskz_set1_epi64(_mm512_cmpgt_epi64_mask(r, zero), 1);
        sign = _mm512_mask_set1_epi64(sign, _mm512_cmpgt_epi64_mask(zero, r), -1);
        _mm512_storeu_si512(&out->residual[i], r);
        _mm512_storeu_si512(&out->sign[i], sign);
    }
    tail(kind, b, out, i);
}
#endif

size_t dispatch(Backend available[3])
{
    size_t count = 0;
    available[count++] = (Backend){"scalar", scalar};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        available[count++] = (Backend){"avx2", avx2};
    if (__builtin_cpu_supports("avx512f"))
        available[count++] = (Backend){"avx512f", avx512f};
#endif
    return count; /* Last supported implementation is the default. */
}
