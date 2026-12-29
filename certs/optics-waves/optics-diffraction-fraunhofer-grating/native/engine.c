#include "engine.h"

static void scalar_wave(const struct wave *w, struct fringe *f, size_t start,
                        size_t len, int n, bool wide)
{
    for (size_t i = start; i < len; ++i) {
        const int64_t factor = 2 * w->x[i], scale = w->t[i] * w->t[i];
        int64_t prev = 0, q = 1;
        for (int k = 1; k < n; ++k) {
            const int64_t next = factor*q - scale*prev;
            prev = q;
            q = next;
        }
        f->q[i] = q;
        if (!wide)
            f->square[i] = q*q;
    }
}

static void scalar_orders(const struct grating *g, struct orders *o, size_t start,
                          size_t len)
{
    for (size_t i = start; i < len; ++i) {
        const int64_t bound = g->d[i] * g->h[i];
        const int64_t x = g->d[i]*g->p[i] + g->wavelength[i]*g->h[i]*g->m[i];
        const int64_t ax = x < 0 ? -x : x;
        const int64_t m = g->m[i] < 0 ? -g->m[i] : g->m[i];
        o->cutoff[i] = (ax < bound) - (ax > bound);
        o->missing[i] = m != 0 && (m*g->a[i]) % g->d[i] == 0;
        o->resolution[i] = m * g->n[i];
    }
}

static void interference(const struct wave *w, struct fringe *f, size_t len,
                         int n, bool wide)
{
    scalar_wave(w, f, 0, len, n, wide);
}

static void classify(const struct grating *g, struct orders *o, size_t len)
{
    scalar_orders(g, o, 0, len);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

#define AVX2 __attribute__((target("avx2")))
#define AVX512 __attribute__((target("avx512f")))

/* Multiply a nonnegative 32-bit factor by a signed 64-bit value.
 * Work modulo 2^64 with two unsigned partial products. The mathematical
 * result fits in int64_t by the batch bounds. No 64-bit SIMD multiply
 * extension is required. */
AVX2 static inline __m256i wide256(__m256i a, __m256i b)
{
    const __m256i high = _mm256_mul_epu32(a, _mm256_srli_epi64(b, 32));
    return _mm256_add_epi64(_mm256_mul_epu32(a, b), _mm256_slli_epi64(high, 32));
}

AVX512 static inline __m512i wide512(__m512i a, __m512i b)
{
    const __m512i high = _mm512_mul_epu32(a, _mm512_srli_epi64(b, 32));
    return _mm512_add_epi64(_mm512_mul_epu32(a, b), _mm512_slli_epi64(high, 32));
}

AVX2 static inline __m256i negate_if(__m256i value, __m256i mask)
{
    return _mm256_sub_epi64(_mm256_xor_si256(value, mask), mask);
}

#define LOAD4(ptr) _mm256_loadu_si256((const __m256i *)(ptr))
#define STORE4(ptr, value) _mm256_storeu_si256((__m256i *)(ptr), value)

AVX2 static void wave256(const struct wave *w, struct fringe *f, size_t len,
                         int n, bool wide)
{
    const __m256i zero = _mm256_setzero_si256();
    size_t i = 0;
    for (; i + 4 <= len; i += 4) {
        const __m256i x = LOAD4(w->x + i), t = LOAD4(w->t + i);
        const __m256i scale = _mm256_mul_epi32(t, t);
        __m256i prev = zero, q = _mm256_set1_epi64x(1);
        if (wide) {
            const __m256i neg = _mm256_cmpgt_epi64(zero, x);
            const __m256i factor = _mm256_slli_epi64(negate_if(x, neg), 1);
            for (int k = 1; k < n; ++k) {
                const __m256i r = _mm256_sub_epi64(wide256(factor, q),
                                                    wide256(scale, prev));
                prev = q;
                q = r;
            }
            if (n % 2 == 0)
                q = negate_if(q, neg);  /* U_(n-1)(-c) = (-1)^(n-1) U_(n-1)(c). */
        } else {
            const __m256i factor = _mm256_add_epi64(x, x);
            for (int k = 1; k < n; ++k) {
                const __m256i r = _mm256_sub_epi64(_mm256_mul_epi32(factor, q),
                                                    _mm256_mul_epi32(scale, prev));
                prev = q;
                q = r;
            }
            STORE4(f->square + i, _mm256_mul_epi32(q, q));
        }
        STORE4(f->q + i, q);
    }
    scalar_wave(w, f, i, len, n, wide);
}

AVX512 static void wave512(const struct wave *w, struct fringe *f, size_t len,
                           int n, bool wide)
{
    const __m512i zero = _mm512_setzero_si512();
    size_t i = 0;
    for (; i + 8 <= len; i += 8) {
        const __m512i x = _mm512_loadu_si512(w->x + i);
        const __m512i t = _mm512_loadu_si512(w->t + i);
        const __m512i scale = _mm512_mul_epi32(t, t);
        __m512i prev = zero, q = _mm512_set1_epi64(1);
        if (wide) {
            const __m512i factor = _mm512_slli_epi64(_mm512_abs_epi64(x), 1);
            for (int k = 1; k < n; ++k) {
                const __m512i r = _mm512_sub_epi64(wide512(factor, q),
                                                    wide512(scale, prev));
                prev = q;
                q = r;
            }
            if (n % 2 == 0)
                q = _mm512_mask_sub_epi64(q, _mm512_cmplt_epi64_mask(x, zero), zero, q);
        } else {
            const __m512i factor = _mm512_add_epi64(x, x);
            for (int k = 1; k < n; ++k) {
                const __m512i r = _mm512_sub_epi64(_mm512_mul_epi32(factor, q),
                                                    _mm512_mul_epi32(scale, prev));
                prev = q;
                q = r;
            }
            _mm512_storeu_si512(f->square + i, _mm512_mul_epi32(q, q));
        }
        _mm512_storeu_si512(f->q + i, q);
    }
    scalar_wave(w, f, i, len, n, wide);
}

/* For r = |m|a < 2^32, r/d <= r*inv/2^32 < r/d + 1. At an integer
 * quotient, floor(r*inv/2^32) is exact. Back-multiplying by d rejects
 * every noninteger quotient, including overestimates. r and inv require
 * unsigned multiplication. The estimated quotient is at most |m|. */
AVX2 static void orders256(const struct grating *g, struct orders *o, size_t len)
{
    const __m256i zero = _mm256_setzero_si256(), one = _mm256_set1_epi64x(1);
    size_t i = 0;
    for (; i + 4 <= len; i += 4) {
        const __m256i m = LOAD4(g->m + i), d = LOAD4(g->d + i), h = LOAD4(g->h + i);
        const __m256i wh = _mm256_mul_epi32(LOAD4(g->wavelength + i), h);
        const __m256i bound = _mm256_mul_epi32(d, h);
        const __m256i x = _mm256_add_epi64(_mm256_mul_epi32(d, LOAD4(g->p + i)),
                                           _mm256_mul_epi32(wh, m));
        const __m256i ax = negate_if(x, _mm256_cmpgt_epi64(zero, x));
        const __m256i sign = _mm256_sub_epi64(_mm256_cmpgt_epi64(ax, bound),
                                              _mm256_cmpgt_epi64(bound, ax));
        const __m256i am = negate_if(m, _mm256_cmpgt_epi64(zero, m));
        const __m256i r = _mm256_mul_epi32(am, LOAD4(g->a + i));
        const __m256i q = _mm256_srli_epi64(_mm256_mul_epu32(r, LOAD4(g->inv + i)), 32);
        const __m256i multiple = _mm256_cmpeq_epi64(r, _mm256_mul_epi32(q, d));
        const __m256i missing = _mm256_andnot_si256(_mm256_cmpeq_epi64(m, zero), multiple);
        STORE4(o->cutoff + i, sign);
        STORE4(o->missing + i, _mm256_and_si256(missing, one));
        STORE4(o->resolution + i, _mm256_mul_epi32(am, LOAD4(g->n + i)));
    }
    scalar_orders(g, o, i, len);
}

AVX512 static void orders512(const struct grating *g, struct orders *o, size_t len)
{
    const __m512i zero = _mm512_setzero_si512(), one = _mm512_set1_epi64(1);
    size_t i = 0;
    for (; i + 8 <= len; i += 8) {
        const __m512i m = _mm512_loadu_si512(g->m + i);
        const __m512i d = _mm512_loadu_si512(g->d + i);
        const __m512i h = _mm512_loadu_si512(g->h + i);
        const __m512i wh = _mm512_mul_epi32(_mm512_loadu_si512(g->wavelength + i), h);
        const __m512i bound = _mm512_mul_epi32(d, h);
        const __m512i x = _mm512_add_epi64(_mm512_mul_epi32(d, _mm512_loadu_si512(g->p + i)),
                                           _mm512_mul_epi32(wh, m));
        const __m512i ax = _mm512_abs_epi64(x);
        const __m512i inner = _mm512_maskz_mov_epi64(_mm512_cmplt_epi64_mask(ax, bound), one);
        const __m512i sign = _mm512_mask_sub_epi64(inner, _mm512_cmpgt_epi64_mask(ax, bound),
                                                   inner, one);
        const __m512i am = _mm512_abs_epi64(m);
        const __m512i r = _mm512_mul_epi32(am, _mm512_loadu_si512(g->a + i));
        const __m512i q = _mm512_srli_epi64(_mm512_mul_epu32(r, _mm512_loadu_si512(g->inv + i)), 32);
        const __mmask8 missing = _mm512_cmpeq_epi64_mask(r, _mm512_mul_epi32(q, d)) &
                                 _mm512_cmpneq_epi64_mask(m, zero);
        _mm512_storeu_si512(o->cutoff + i, sign);
        _mm512_storeu_si512(o->missing + i, _mm512_maskz_mov_epi64(missing, one));
        _mm512_storeu_si512(o->resolution + i, _mm512_mul_epi32(am, _mm512_loadu_si512(g->n + i)));
    }
    scalar_orders(g, o, i, len);
}
#endif

size_t detect_engines(struct engine out[MAX_ENGINES])
{
    size_t count = 0;
    out[count++] = (struct engine){"scalar", interference, classify};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        out[count++] = (struct engine){"avx2", wave256, orders256};
    if (__builtin_cpu_supports("avx512f"))
        out[count++] = (struct engine){"avx512f", wave512, orders512};
#endif
    return count;
}
