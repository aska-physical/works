#include "kernels.h"

#include <immintrin.h>

/* The 32-bit factors of the keyhole test reach 250000 and 1077136747
 * on the left, 9000000 and 801552000 on the right. Widen for the final
 * products. Both are below 2^63. The overlap sum can reach 3200000000
 * so the comparison there must be unsigned. */
static inline void finish(const Batch *b, uint32_t *restrict out, size_t i, size_t n)
{
    const uint32_t *const *x = b->x;
    for (; i < n; ++i) {
        uint32_t ap = x[A][i] * x[P][i];
        uint32_t gks = x[G][i] * x[K][i] * x[S][i];
        uint32_t transport = x[ALPHA][i] * x[U][i] * x[S][i];
        uint64_t heat = (ap * ap) * UINT64_C(1077136747);
        uint64_t limit = (uint64_t)(gks * gks) * (transport * 33398u);

        uint32_t d = x[D][i], w = x[W][i];
        uint32_t hd = x[H][i] * d, tw = x[T][i] * w, wd = w * d;
        uint32_t keyhole = heat > limit;
        uint32_t lack = hd * hd + tw * tw > wd * wd;
        uint32_t ball = x[L][i] * 113u >= w * 355u;
        uint32_t deep = 2u * d > w;
        uint32_t fast = x[ALPHA][i] * (x[TM][i] - 300u) > d * d;
        uint32_t defects = keyhole | (lack << 1) | (ball << 2);
        out[i] = defects | (defects == 0 ? 8u : 0u) | (deep << 4) | (fast << 5);
    }
}

void scalar(const Batch *b, uint32_t *out, size_t n)
{
    finish(b, out, 0, n);
}

#define AVX2 __attribute__((target("avx2")))
#define AVX512F __attribute__((target("avx512f")))

AVX2 static inline __m256i load8(const uint32_t *p)
{
    return _mm256_loadu_si256((const __m256i_u *)p);
}

AVX2 static inline __m256i square8(__m256i x)
{
    return _mm256_mullo_epi32(x, x);
}

AVX2 void avx2(const Batch *b, uint32_t *restrict out, size_t n)
{
    const uint32_t *const *x = b->x;
    size_t i = 0;
    for (; n - i >= 8; i += 8) {
        __m256i s = load8(x[S] + i), alpha = load8(x[ALPHA] + i);
        __m256i power = square8(_mm256_mullo_epi32(load8(x[A] + i), load8(x[P] + i)));
        __m256i gk = _mm256_mullo_epi32(load8(x[G] + i), load8(x[K] + i));
        __m256i base = square8(_mm256_mullo_epi32(gk, s));
        __m256i flow = _mm256_mullo_epi32(alpha, load8(x[U] + i));
        __m256i scale = _mm256_mullo_epi32(s, _mm256_set1_epi32(33398));
        __m256i factor = _mm256_mullo_epi32(flow, scale);
        __m256i numerator = _mm256_set1_epi32(1077136747);

        /* The widening multiply reads the low word of each pair. Compare
         * both halves separately, then take one word from each mask. */
        __m256i even = _mm256_cmpgt_epi64(_mm256_mul_epu32(power, numerator),
                                         _mm256_mul_epu32(base, factor));
        __m256i odd = _mm256_cmpgt_epi64(
            _mm256_mul_epu32(_mm256_srli_epi64(power, 32), numerator),
            _mm256_mul_epu32(_mm256_srli_epi64(base, 32), _mm256_srli_epi64(factor, 32)));
        __m256i keyhole = _mm256_and_si256(_mm256_blend_epi32(even, odd, 0xaa),
                                            _mm256_set1_epi32(1));

        __m256i w = load8(x[W] + i), d = load8(x[D] + i);
        __m256i hd2 = square8(_mm256_mullo_epi32(load8(x[H] + i), d));
        __m256i tw2 = square8(_mm256_mullo_epi32(load8(x[T] + i), w));
        __m256i wd2 = square8(_mm256_mullo_epi32(w, d));
        __m256i sign = _mm256_set1_epi32(INT32_MIN);
        __m256i lack = _mm256_cmpgt_epi32(
            _mm256_xor_si256(_mm256_add_epi32(hd2, tw2), sign),
            _mm256_xor_si256(wd2, sign));
        __m256i short_track = _mm256_cmpgt_epi32(
            _mm256_mullo_epi32(w, _mm256_set1_epi32(355)),
            _mm256_mullo_epi32(load8(x[L] + i), _mm256_set1_epi32(113)));
        __m256i defects = _mm256_or_si256(keyhole, _mm256_or_si256(
            _mm256_and_si256(lack, _mm256_set1_epi32(2)),
            _mm256_andnot_si256(short_track, _mm256_set1_epi32(4))));

        __m256i clear = _mm256_cmpeq_epi32(defects, _mm256_setzero_si256());
        __m256i deep = _mm256_cmpgt_epi32(_mm256_add_epi32(d, d), w);
        __m256i rise = _mm256_sub_epi32(load8(x[TM] + i), _mm256_set1_epi32(300));
        __m256i fast = _mm256_cmpgt_epi32(_mm256_mullo_epi32(alpha, rise), square8(d));
        __m256i result = _mm256_or_si256(defects, _mm256_and_si256(clear, _mm256_set1_epi32(8)));
        result = _mm256_or_si256(result, _mm256_and_si256(deep, _mm256_set1_epi32(16)));
        result = _mm256_or_si256(result, _mm256_and_si256(fast, _mm256_set1_epi32(32)));
        _mm256_storeu_si256((__m256i_u *)(out + i), result);
    }
    finish(b, out, i, n);
}

AVX512F static inline __m512i load16(const uint32_t *p)
{
    return _mm512_loadu_si512(p);
}

AVX512F static inline __m512i square16(__m512i x)
{
    return _mm512_mullo_epi32(x, x);
}

AVX512F void avx512(const Batch *b, uint32_t *restrict out, size_t n)
{
    const uint32_t *const *x = b->x;
    size_t i = 0;
    for (; n - i >= 16; i += 16) {
        __m512i s = load16(x[S] + i), alpha = load16(x[ALPHA] + i);
        __m512i power = square16(_mm512_mullo_epi32(load16(x[A] + i), load16(x[P] + i)));
        __m512i gk = _mm512_mullo_epi32(load16(x[G] + i), load16(x[K] + i));
        __m512i base = square16(_mm512_mullo_epi32(gk, s));
        __m512i flow = _mm512_mullo_epi32(alpha, load16(x[U] + i));
        __m512i scale = _mm512_mullo_epi32(s, _mm512_set1_epi32(33398));
        __m512i factor = _mm512_mullo_epi32(flow, scale);
        __m512i numerator = _mm512_set1_epi32(1077136747);
        __mmask8 even = _mm512_cmpgt_epu64_mask(_mm512_mul_epu32(power, numerator),
                                                _mm512_mul_epu32(base, factor));
        __mmask8 odd = _mm512_cmpgt_epu64_mask(
            _mm512_mul_epu32(_mm512_srli_epi64(power, 32), numerator),
            _mm512_mul_epu32(_mm512_srli_epi64(base, 32), _mm512_srli_epi64(factor, 32)));
        __m512i keyhole = _mm512_or_si512(_mm512_maskz_set1_epi64(even, 1),
                                          _mm512_maskz_set1_epi64(odd, INT64_C(1) << 32));

        __m512i w = load16(x[W] + i), d = load16(x[D] + i);
        __m512i hd2 = square16(_mm512_mullo_epi32(load16(x[H] + i), d));
        __m512i tw2 = square16(_mm512_mullo_epi32(load16(x[T] + i), w));
        __m512i wd2 = square16(_mm512_mullo_epi32(w, d));
        __mmask16 lack = _mm512_cmpgt_epu32_mask(_mm512_add_epi32(hd2, tw2), wd2);
        __mmask16 ball = _mm512_cmpge_epi32_mask(
            _mm512_mullo_epi32(load16(x[L] + i), _mm512_set1_epi32(113)),
            _mm512_mullo_epi32(w, _mm512_set1_epi32(355)));
        __m512i defects = _mm512_or_si512(keyhole, _mm512_or_si512(
            _mm512_maskz_set1_epi32(lack, 2), _mm512_maskz_set1_epi32(ball, 4)));

        __mmask16 clear = _mm512_cmpeq_epi32_mask(defects, _mm512_setzero_si512());
        __mmask16 deep = _mm512_cmpgt_epi32_mask(_mm512_add_epi32(d, d), w);
        __m512i rise = _mm512_sub_epi32(load16(x[TM] + i), _mm512_set1_epi32(300));
        __mmask16 fast = _mm512_cmpgt_epi32_mask(_mm512_mullo_epi32(alpha, rise), square16(d));
        __m512i result = _mm512_mask_set1_epi32(defects, clear, 8);
        result = _mm512_or_si512(result, _mm512_maskz_set1_epi32(deep, 16));
        result = _mm512_or_si512(result, _mm512_maskz_set1_epi32(fast, 32));
        _mm512_storeu_si512(out + i, result);
    }
    finish(b, out, i, n);
}
