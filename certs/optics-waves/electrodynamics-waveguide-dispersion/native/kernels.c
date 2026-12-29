#include "kernels.h"

static void classify_tail(const Batch *b, Result *r, size_t i, size_t n)
{
    for (; i < n; ++i) {
        int64_t k = b->col[K][i], x = b->col[X][i], y = b->col[Y][i];
        int64_t d = k * k - x * x - y * y;
        r->col[DELTA][i] = d;
        r->col[STATE][i] = (d > 0) - (d < 0);
        r->col[MODES][i] = (d > 0) * (1 + ((x > 0) & (y > 0)));
    }
}

static void conserve_tail(const Batch *b, Result *r, size_t i, size_t n)
{
    for (; i < n; ++i) {
        int64_t c = b->col[C][i], h = b->col[H][i];
        r->col[VELOCITY][i] = b->col[VP_NUM][i] * b->col[VG_NUM][i]
            - (c * b->col[VP_DEN][i]) * (c * b->col[VG_DEN][i]);
        r->col[IMPEDANCE][i] = b->col[TE_NUM][i] * b->col[TM_NUM][i]
            - (h * b->col[TE_DEN][i]) * (h * b->col[TM_DEN][i]);
    }
}

static void classify(const Batch *b, Result *r, size_t n)
{
    classify_tail(b, r, 0, n);
}

static void conserve(const Batch *b, Result *r, size_t n)
{
    conserve_tail(b, r, 0, n);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

#define AVX2 __attribute__((target("avx2")))
#define AVX512F __attribute__((target("avx512f")))

static AVX2 __m256i load4(const int64_t *p)
{
    return _mm256_loadu_si256((const __m256i_u *)p);
}

static AVX2 void store4(int64_t *p, __m256i v)
{
    _mm256_storeu_si256((__m256i_u *)p, v);
}

static AVX2 void classify4(const Batch *b, Result *r, size_t n)
{
    const __m256i zero = _mm256_setzero_si256(), one = _mm256_set1_epi64x(1);
    size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        __m256i k = load4(b->col[K] + i);
        __m256i x = load4(b->col[X] + i);
        __m256i y = load4(b->col[Y] + i);
        __m256i kc2 = _mm256_add_epi64(_mm256_mul_epi32(x, x), _mm256_mul_epi32(y, y));
        __m256i d = _mm256_sub_epi64(_mm256_mul_epi32(k, k), kc2);
        __m256i pos = _mm256_cmpgt_epi64(d, zero);
        __m256i neg = _mm256_cmpgt_epi64(zero, d);
        __m256i both = _mm256_and_si256(_mm256_cmpgt_epi64(x, zero),
                                       _mm256_cmpgt_epi64(y, zero));
        /* Comparison masks are either 0 or -1 per lane. */
        store4(r->col[DELTA] + i, d);
        store4(r->col[STATE] + i, _mm256_sub_epi64(neg, pos));
        store4(r->col[MODES] + i, _mm256_and_si256(pos, _mm256_sub_epi64(one, both)));
    }
    classify_tail(b, r, i, n);
}

static AVX2 __m256i residual4(const Batch *b, size_t i, int ref, int first)
{
    __m256i base = load4(b->col[ref] + i);
    __m256i p = _mm256_mul_epi32(load4(b->col[first] + i), load4(b->col[first + 2] + i));
    __m256i u = _mm256_mul_epi32(base, load4(b->col[first + 1] + i));
    __m256i v = _mm256_mul_epi32(base, load4(b->col[first + 3] + i));
    return _mm256_sub_epi64(p, _mm256_mul_epi32(u, v));
}

static AVX2 void conserve4(const Batch *b, Result *r, size_t n)
{
    size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        store4(r->col[VELOCITY] + i, residual4(b, i, C, VP_NUM));
        store4(r->col[IMPEDANCE] + i, residual4(b, i, H, TE_NUM));
    }
    conserve_tail(b, r, i, n);
}

static AVX512F void classify8(const Batch *b, Result *r, size_t n)
{
    const __m512i zero = _mm512_setzero_si512(), one = _mm512_set1_epi64(1);
    size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        __m512i k = _mm512_loadu_si512(b->col[K] + i);
        __m512i x = _mm512_loadu_si512(b->col[X] + i);
        __m512i y = _mm512_loadu_si512(b->col[Y] + i);
        __m512i kc2 = _mm512_add_epi64(_mm512_mul_epi32(x, x), _mm512_mul_epi32(y, y));
        __m512i d = _mm512_sub_epi64(_mm512_mul_epi32(k, k), kc2);
        __mmask8 pos = _mm512_cmpgt_epi64_mask(d, zero);
        __mmask8 neg = _mm512_cmpgt_epi64_mask(zero, d);
        __mmask8 both = _mm512_cmpgt_epi64_mask(x, zero) & _mm512_cmpgt_epi64_mask(y, zero);
        __m512i state = _mm512_mask_sub_epi64(_mm512_maskz_mov_epi64(pos, one),
                                              neg, zero, one);
        __m512i modes = _mm512_maskz_mov_epi64(pos, _mm512_mask_add_epi64(one, both, one, one));
        _mm512_storeu_si512(r->col[DELTA] + i, d);
        _mm512_storeu_si512(r->col[STATE] + i, state);
        _mm512_storeu_si512(r->col[MODES] + i, modes);
    }
    classify_tail(b, r, i, n);
}

static AVX512F __m512i residual8(const Batch *b, size_t i, int ref, int first)
{
    __m512i base = _mm512_loadu_si512(b->col[ref] + i);
    __m512i p = _mm512_mul_epi32(_mm512_loadu_si512(b->col[first] + i),
                                 _mm512_loadu_si512(b->col[first + 2] + i));
    __m512i u = _mm512_mul_epi32(base, _mm512_loadu_si512(b->col[first + 1] + i));
    __m512i v = _mm512_mul_epi32(base, _mm512_loadu_si512(b->col[first + 3] + i));
    return _mm512_sub_epi64(p, _mm512_mul_epi32(u, v));
}

static AVX512F void conserve8(const Batch *b, Result *r, size_t n)
{
    size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        _mm512_storeu_si512(r->col[VELOCITY] + i, residual8(b, i, C, VP_NUM));
        _mm512_storeu_si512(r->col[IMPEDANCE] + i, residual8(b, i, H, TE_NUM));
    }
    conserve_tail(b, r, i, n);
}
#endif

size_t detect_engines(Engine engines[MAX_ENGINES])
{
    size_t n = 0;
    engines[n++] = (Engine){"scalar", classify, conserve};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[n++] = (Engine){"avx2", classify4, conserve4};
    if (__builtin_cpu_supports("avx512f"))
        engines[n++] = (Engine){"avx512f", classify8, conserve8};
#endif
    return n;
}
