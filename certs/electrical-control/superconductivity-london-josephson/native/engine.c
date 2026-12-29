#include "engine.h"

static inline void london_one(const Batch *in, Results *out, size_t j)
{
    const int64_t b = in->x[CENTER][j];
    const int64_t lap = in->x[RIGHT][j] - 2*b + in->x[LEFT][j];
    const int64_t gap = 2*in->x[K2_N][j] - in->x[K2_D][j];
    out->y[RESIDUAL][j] = in->x[ALPHA_N][j]*b - in->x[ALPHA_D][j]*lap;
    out->y[GL_CLASS][j] = (gap > 0) - (gap < 0);
}

static inline void josephson_one(const Batch *in, Results *out, size_t j)
{
    const int64_t p = in->x[P][j], q = in->x[Q][j];
    const int64_t s = in->x[S][j], t = in->x[T][j];
    const int64_t a = in->x[IC1][j], b = in->x[IC2][j], ib = in->x[IB][j];
    const int64_t d1 = q*q + p*p, d2 = t*t + s*s;
    const int64_t sin1 = 2*p*q, sin2 = 2*s*t;
    const int64_t dot = (q*q - p*p)*(t*t - s*s) + sin1*sin2;
    out->y[DC_N][j] = a*sin1;
    out->y[DC_D][j] = d1;
    out->y[SQ_N][j] = a*sin1*d2 + b*sin2*d1;
    out->y[SQ_D][j] = d1*d2;
    out->y[PEAK2_N][j] = (a*a+b*b)*d1*d2 + 2*a*b*dot;
    const int64_t magnitude = ib < 0 ? -ib : ib;
    out->y[BIAS_CLASS][j] = (magnitude > a) - (magnitude < a);
}

static void london(const Batch *in, Results *out, size_t n)
{
    for (size_t j = 0; j < n; ++j)
        london_one(in, out, j);
}

static void josephson(const Batch *in, Results *out, size_t n)
{
    for (size_t j = 0; j < n; ++j)
        josephson_one(in, out, j);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

/* A true comparison produces -1 in each matching lane. */
__attribute__((target("avx2")))
static inline __m256i compare4(__m256i a, __m256i b)
{
    return _mm256_sub_epi64(_mm256_cmpgt_epi64(b, a), _mm256_cmpgt_epi64(a, b));
}

__attribute__((target("avx2")))
static void london4(const Batch *in, Results *out, size_t n)
{
    size_t j = 0;
    for (; j + 4 <= n; j += 4) {
#define LOAD(k) _mm256_loadu_si256((const __m256i *)(in->x[k] + j))
        const __m256i c = LOAD(CENTER), num = LOAD(K2_N);
        const __m256i curvature = _mm256_sub_epi64(_mm256_add_epi64(c, c),
                                                  _mm256_add_epi64(LOAD(LEFT), LOAD(RIGHT)));
        const __m256i residual = _mm256_add_epi64(_mm256_mul_epi32(curvature, LOAD(ALPHA_D)),
                                                  _mm256_mul_epi32(c, LOAD(ALPHA_N)));
        _mm256_storeu_si256((__m256i *)(out->y[RESIDUAL] + j), residual);
        _mm256_storeu_si256((__m256i *)(out->y[GL_CLASS] + j),
                            compare4(_mm256_add_epi64(num, num), LOAD(K2_D)));
#undef LOAD
    }
    for (; j < n; ++j)
        london_one(in, out, j);
}

/* Signed low-word products widen exactly. No 64-bit product is truncated. */
__attribute__((target("avx2")))
static void josephson4(const Batch *in, Results *out, size_t n)
{
    size_t j = 0;
    for (; j + 4 <= n; j += 4) {
#define LOAD(k) _mm256_loadu_si256((const __m256i *)(in->x[k] + j))
#define STORE(k, v) _mm256_storeu_si256((__m256i *)(out->y[k] + j), v)
        const __m256i p = LOAD(P), q = LOAD(Q), s = LOAD(S), t = LOAD(T);
        const __m256i a = LOAD(IC1), b = LOAD(IC2), ib = LOAD(IB);
        const __m256i pp = _mm256_mul_epi32(p, p), qq = _mm256_mul_epi32(q, q);
        const __m256i ss = _mm256_mul_epi32(s, s), tt = _mm256_mul_epi32(t, t);
        const __m256i d1 = _mm256_add_epi64(qq, pp), d2 = _mm256_add_epi64(tt, ss);
        const __m256i sin1 = _mm256_mul_epi32(_mm256_add_epi64(p, p), q);
        const __m256i sin2 = _mm256_mul_epi32(_mm256_add_epi64(s, s), t);
        const __m256i dc = _mm256_mul_epi32(a, sin1);
        const __m256i den = _mm256_mul_epi32(d1, d2);
        STORE(DC_N, dc);
        STORE(DC_D, d1);
        STORE(SQ_N, _mm256_add_epi64(_mm256_mul_epi32(dc, d2),
                                     _mm256_mul_epi32(_mm256_mul_epi32(b, sin2), d1)));
        STORE(SQ_D, den);
        const __m256i cc = _mm256_mul_epi32(_mm256_sub_epi64(qq, pp), _mm256_sub_epi64(tt, ss));
        const __m256i dot = _mm256_add_epi64(cc, _mm256_mul_epi32(sin1, sin2));
        const __m256i sum2 = _mm256_add_epi64(_mm256_mul_epi32(a, a), _mm256_mul_epi32(b, b));
        const __m256i twice = _mm256_mul_epi32(_mm256_add_epi64(a, a), b);
        STORE(PEAK2_N, _mm256_add_epi64(_mm256_mul_epi32(sum2, den), _mm256_mul_epi32(twice, dot)));
        STORE(BIAS_CLASS, compare4(_mm256_mul_epi32(ib, ib), _mm256_mul_epi32(a, a)));
#undef STORE
#undef LOAD
    }
    for (; j < n; ++j)
        josephson_one(in, out, j);
}

__attribute__((target("avx512f")))
static inline __m512i compare8(__m512i a, __m512i b)
{
    const __m512i pos = _mm512_maskz_set1_epi64(_mm512_cmpgt_epi64_mask(a, b), 1);
    return _mm512_mask_set1_epi64(pos, _mm512_cmpgt_epi64_mask(b, a), -1);
}

__attribute__((target("avx512f")))
static void london8(const Batch *in, Results *out, size_t n)
{
    size_t j = 0;
    for (; j + 8 <= n; j += 8) {
#define LOAD(k) _mm512_loadu_si512(in->x[k] + j)
        const __m512i c = LOAD(CENTER), num = LOAD(K2_N);
        const __m512i curvature = _mm512_sub_epi64(_mm512_add_epi64(c, c),
                                                  _mm512_add_epi64(LOAD(LEFT), LOAD(RIGHT)));
        const __m512i residual = _mm512_add_epi64(_mm512_mul_epi32(LOAD(ALPHA_D), curvature),
                                                  _mm512_mul_epi32(LOAD(ALPHA_N), c));
        _mm512_storeu_si512(out->y[RESIDUAL] + j, residual);
        _mm512_storeu_si512(out->y[GL_CLASS] + j, compare8(_mm512_add_epi64(num, num), LOAD(K2_D)));
#undef LOAD
    }
    for (; j < n; ++j)
        london_one(in, out, j);
}

__attribute__((target("avx512f")))
static void josephson8(const Batch *in, Results *out, size_t n)
{
    size_t j = 0;
    for (; j + 8 <= n; j += 8) {
#define LOAD(k) _mm512_loadu_si512(in->x[k] + j)
#define STORE(k, v) _mm512_storeu_si512(out->y[k] + j, v)
        const __m512i p = LOAD(P), q = LOAD(Q), s = LOAD(S), t = LOAD(T);
        const __m512i a = LOAD(IC1), b = LOAD(IC2);
        const __m512i pp = _mm512_mul_epi32(p, p), qq = _mm512_mul_epi32(q, q);
        const __m512i ss = _mm512_mul_epi32(s, s), tt = _mm512_mul_epi32(t, t);
        const __m512i d1 = _mm512_add_epi64(qq, pp), d2 = _mm512_add_epi64(tt, ss);
        const __m512i sin1 = _mm512_mul_epi32(_mm512_add_epi64(p, p), q);
        const __m512i sin2 = _mm512_mul_epi32(_mm512_add_epi64(s, s), t);
        const __m512i dc = _mm512_mul_epi32(a, sin1);
        const __m512i den = _mm512_mul_epi32(d1, d2);
        STORE(DC_N, dc);
        STORE(DC_D, d1);
        STORE(SQ_N, _mm512_add_epi64(_mm512_mul_epi32(dc, d2),
                                     _mm512_mul_epi32(_mm512_mul_epi32(b, sin2), d1)));
        STORE(SQ_D, den);
        const __m512i cc = _mm512_mul_epi32(_mm512_sub_epi64(qq, pp), _mm512_sub_epi64(tt, ss));
        const __m512i dot = _mm512_add_epi64(cc, _mm512_mul_epi32(sin1, sin2));
        const __m512i sum2 = _mm512_add_epi64(_mm512_mul_epi32(a, a), _mm512_mul_epi32(b, b));
        const __m512i twice = _mm512_mul_epi32(_mm512_add_epi64(a, a), b);
        STORE(PEAK2_N, _mm512_add_epi64(_mm512_mul_epi32(sum2, den), _mm512_mul_epi32(twice, dot)));
        STORE(BIAS_CLASS, compare8(_mm512_abs_epi64(LOAD(IB)), a));
#undef STORE
#undef LOAD
    }
    for (; j < n; ++j)
        josephson_one(in, out, j);
}
#endif

size_t discover(Engine engines[3])
{
    size_t count = 0;
    engines[count++] = (Engine){"scalar", london, josephson};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[count++] = (Engine){"avx2", london4, josephson4};
    if (__builtin_cpu_supports("avx512f"))
        engines[count++] = (Engine){"avx512f", london8, josephson8};
#endif
    return count;
}
