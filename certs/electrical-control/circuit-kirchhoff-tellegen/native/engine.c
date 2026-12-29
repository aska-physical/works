#include "engine.h"

/* Bounds enforced by the reader. Each drop and each current fits a signed
 * 32-bit operand. The largest power sum is 6.4e17, the absolute Tellegen
 * sum at most 1.28e14 and the largest absolute residual 2.28e12. */
_Static_assert(2LL * MAX_STATE <= INT32_MAX, "narrow multiply operands");
_Static_assert(INT64_MAX / MAX_M / MAX_WEIGHT / MAX_STATE >= MAX_STATE, "power");
_Static_assert(INT64_MAX / MAX_M / MAX_STATE >= 2LL * MAX_STATE, "Tellegen");
_Static_assert((INT64_MAX - MAX_INJECTION) / MAX_M / MAX_WEIGHT >= 2LL * MAX_STATE,
               "Laplacian");

static void scalar_lane(const Batch *b, Result out, size_t k)
{
    const size_t w = b->lanes;
    int64_t div[MAX_N], lap[MAX_N], tellegen = 0, power = 0;
    for (size_t a = 0; a < b->n; ++a) {
        div[a] = 0;
        lap[a] = -b->injection[a*w + k];
    }
    for (size_t e = 0; e < b->m; ++e) {
        const size_t a = b->tail[e], z = b->head[e], p = e*w + k;
        const int64_t v = b->u[a*w + k] - b->u[z*w + k];
        const int64_t i = b->i[p], flow = b->g[p] * v;
        out.drop[p] = v;
        div[a] += i;
        div[z] -= i;
        lap[a] += flow;
        lap[z] -= flow;
        tellegen += v * i;
        power += b->r[p] * i * i;
    }
    for (size_t a = 0; a < b->n; ++a) {
        out.divergence[a*w + k] = div[a];
        out.residual[a*w + k] = lap[a];
    }
    out.tellegen[k] = tellegen;
    out.power[k] = power;
}

static void scalar(const Batch *b, Result out)
{
    for (size_t k = 0; k < b->lanes; ++k)
        scalar_lane(b, out, k);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#include <string.h>

/* Each vector holds independent networks. Multiplying r by i^2 needs the
 * unsigned low and high halves of the square. Folding the high product back
 * at bit 32 avoids truncation without requiring AVX-512DQ. */
#define TARGET2 __attribute__((target("avx2")))
#define TARGET5 __attribute__((target("avx512f")))

TARGET2 static inline __m256i load4(const int64_t *src)
{
    __m256i v;
    memcpy(&v, src, sizeof v);
    return v;
}

TARGET2 static inline void store4(int64_t *dst, __m256i v)
{
    memcpy(dst, &v, sizeof v);
}

TARGET2 static void avx2(const Batch *b, Result out)
{
    const size_t w = b->lanes;
    size_t k = 0;
    for (; k + 4 <= w; k += 4) {
        const __m256i zero = _mm256_setzero_si256();
        __m256i div[MAX_N], lap[MAX_N], tellegen = zero, power = zero;
        for (size_t a = 0; a < b->n; ++a) {
            div[a] = zero;
            lap[a] = _mm256_sub_epi64(zero, load4(b->injection + a*w + k));
        }
        for (size_t e = 0; e < b->m; ++e) {
            const size_t a = b->tail[e], z = b->head[e], p = e*w + k;
            const __m256i v = _mm256_sub_epi64(load4(b->u + a*w + k), load4(b->u + z*w + k));
            const __m256i i = load4(b->i + p), r = load4(b->r + p);
            const __m256i flow = _mm256_mul_epi32(v, load4(b->g + p));
            const __m256i sq = _mm256_mul_epi32(i, i);
            const __m256i low = _mm256_mul_epu32(r, sq);
            const __m256i high = _mm256_mul_epu32(r, _mm256_srli_epi64(sq, 32));
            store4(out.drop + p, v);
            div[a] = _mm256_add_epi64(div[a], i);
            div[z] = _mm256_sub_epi64(div[z], i);
            lap[a] = _mm256_add_epi64(lap[a], flow);
            lap[z] = _mm256_sub_epi64(lap[z], flow);
            tellegen = _mm256_add_epi64(tellegen, _mm256_mul_epi32(v, i));
            power = _mm256_add_epi64(power, _mm256_add_epi64(low, _mm256_slli_epi64(high, 32)));
        }
        for (size_t a = 0; a < b->n; ++a) {
            store4(out.divergence + a*w + k, div[a]);
            store4(out.residual + a*w + k, lap[a]);
        }
        store4(out.tellegen + k, tellegen);
        store4(out.power + k, power);
    }
    for (; k < w; ++k)
        scalar_lane(b, out, k);
}

TARGET5 static void avx512f(const Batch *b, Result out)
{
    const size_t w = b->lanes;
    size_t k = 0;
    for (; k + 8 <= w; k += 8) {
        const __m512i zero = _mm512_setzero_si512();
        __m512i div[MAX_N], lap[MAX_N], tellegen = zero, power = zero;
        for (size_t a = 0; a < b->n; ++a) {
            div[a] = zero;
            lap[a] = _mm512_sub_epi64(zero, _mm512_loadu_si512(b->injection + a*w + k));
        }
        for (size_t e = 0; e < b->m; ++e) {
            const size_t a = b->tail[e], z = b->head[e], p = e*w + k;
            const __m512i v = _mm512_sub_epi64(_mm512_loadu_si512(b->u + a*w + k),
                                               _mm512_loadu_si512(b->u + z*w + k));
            const __m512i i = _mm512_loadu_si512(b->i + p), r = _mm512_loadu_si512(b->r + p);
            const __m512i flow = _mm512_mul_epi32(v, _mm512_loadu_si512(b->g + p));
            const __m512i sq = _mm512_mul_epi32(i, i);
            const __m512i low = _mm512_mul_epu32(r, sq);
            const __m512i high = _mm512_mul_epu32(r, _mm512_srli_epi64(sq, 32));
            _mm512_storeu_si512(out.drop + p, v);
            div[a] = _mm512_add_epi64(div[a], i);
            div[z] = _mm512_sub_epi64(div[z], i);
            lap[a] = _mm512_add_epi64(lap[a], flow);
            lap[z] = _mm512_sub_epi64(lap[z], flow);
            tellegen = _mm512_add_epi64(tellegen, _mm512_mul_epi32(v, i));
            power = _mm512_add_epi64(power, _mm512_add_epi64(low, _mm512_slli_epi64(high, 32)));
        }
        for (size_t a = 0; a < b->n; ++a) {
            _mm512_storeu_si512(out.divergence + a*w + k, div[a]);
            _mm512_storeu_si512(out.residual + a*w + k, lap[a]);
        }
        _mm512_storeu_si512(out.tellegen + k, tellegen);
        _mm512_storeu_si512(out.power + k, power);
    }
    for (; k < w; ++k)
        scalar_lane(b, out, k);
}
#endif

size_t dispatch(Engine engines[ENGINE_COUNT])
{
    size_t count = 0;
    engines[count++] = (Engine){"scalar", scalar};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[count++] = (Engine){"AVX2", avx2};
    if (__builtin_cpu_supports("avx512f"))
        engines[count++] = (Engine){"AVX-512F", avx512f};
#endif
    return count;
}
