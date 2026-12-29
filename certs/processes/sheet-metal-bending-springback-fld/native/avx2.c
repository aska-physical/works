#include "kernels.h"
#include <immintrin.h>

static inline __m256i load(const int32_t *p, const __m256i *mask)
{
    if (mask)
        return _mm256_maskload_epi32(p, *mask);
    return _mm256_loadu_si256((const __m256i_u *)p);
}

static inline void store(int32_t *p, const __m256i *mask, __m256i x)
{
    if (mask)
        _mm256_maskstore_epi32(p, *mask, x);
    else
        _mm256_storeu_si256((__m256i_u *)p, x);
}

static inline void block(const int32_t *const in[], int32_t *const out[],
                         size_t i, const __m256i *mask)
{
    const __m256i zero = _mm256_setzero_si256();
    const __m256i one = _mm256_set1_epi32(1);
    const __m256i r = load(in[IN_RADIUS] + i, mask);
    const __m256i t = load(in[IN_THICKNESS] + i, mask);
    const __m256i sum = _mm256_add_epi32(r, t);
    const __m256i p = _mm256_add_epi32(r, sum);
    const __m256i d = _mm256_slli_epi32(sum, 2);
    const __m256i pt = _mm256_mullo_epi32(p, t);
    const __m256i h = _mm256_add_epi32(_mm256_mullo_epi32(d, r), pt);
    const __m256i a = load(in[IN_ANGLE] + i, mask);
    store(out[K_NUM] + i, mask, p);
    store(out[K_DEN] + i, mask, d);
    store(out[BA_NUM] + i, mask, _mm256_mullo_epi32(a, h));
    store(out[BA_DEN] + i, mask, _mm256_slli_epi32(d, 3));
    store(out[OUTER_NUM] + i, mask, _mm256_mullo_epi32(_mm256_sub_epi32(d, p), t));
    store(out[INNER_NUM] + i, mask, _mm256_sub_epi32(zero, pt));
    store(out[STRAIN_DEN] + i, mask, h);

    const __m256i reduction = load(in[IN_REDUCTION] + i, mask);
    const __m256i crack = _mm256_cmpgt_epi32(_mm256_slli_epi32(t, 5),
                                             _mm256_mullo_epi32(reduction, sum));
    store(out[MIN_NUM] + i, mask, _mm256_sub_epi32(_mm256_set1_epi32(32), reduction));
    store(out[MIN_DEN] + i, mask, reduction);
    store(out[CRACK] + i, mask, _mm256_and_si256(crack, one));

    const __m256i u = _mm256_mullo_epi32(r, load(in[IN_YIELD] + i, mask));
    const __m256i v = _mm256_slli_epi32(t, 6);
    const __m256i diff = _mm256_sub_epi32(v, _mm256_add_epi32(u, u));
    const __m256i residual = _mm256_max_epi32(diff, zero);
    const __m256i square = _mm256_mullo_epi32(residual, residual);
    store(out[SPRING_NUM] + i, mask, _mm256_mullo_epi32(square, _mm256_add_epi32(v, u)));
    store(out[SPRING_DEN] + i, mask, _mm256_mullo_epi32(_mm256_mullo_epi32(v, v), v));

    const __m256i b = load(in[IN_BETA] + i, mask);
    const __m256i n = load(in[IN_HARDENING] + i, mask);
    const __m256i major = load(in[IN_MAJOR] + i, mask);
    const __m256i swift = _mm256_cmpgt_epi32(b, zero);
    const __m256i hill_num = _mm256_slli_epi32(n, 4);
    const __m256i hill_den = _mm256_add_epi32(_mm256_set1_epi32(16), b);
    const __m256i b2 = _mm256_mullo_epi32(b, b);
    const __m256i b16 = _mm256_slli_epi32(b, 4);
    const __m256i base = _mm256_add_epi32(_mm256_set1_epi32(256), b2);
    const __m256i factor = _mm256_add_epi32(base, b16);
    const __m256i divisor = _mm256_sub_epi32(_mm256_add_epi32(base, base), b16);
    const __m256i swift_num = _mm256_mullo_epi32(_mm256_slli_epi32(n, 5), factor);
    const __m256i swift_den = _mm256_mullo_epi32(hill_den, divisor);
    const __m256i num = _mm256_blendv_epi8(hill_num, swift_num, swift);
    const __m256i den = _mm256_blendv_epi8(hill_den, swift_den, swift);
    const __m256i split = _mm256_cmpgt_epi32(_mm256_mullo_epi32(major, den), num);
    store(out[LIMIT_NUM] + i, mask, num);
    store(out[LIMIT_DEN] + i, mask, den);
    store(out[SPLIT] + i, mask, _mm256_and_si256(split, one));

    const __m256i x = load(in[IN_X] + i, mask);
    const __m256i y = load(in[IN_Y] + i, mask);
    const __m256i limit = load(in[IN_H] + i, mask);
    const __m256i exact = _mm256_cmpgt_epi32(_mm256_add_epi32(x, y), limit);
    const __m256 rounded = _mm256_add_ps(_mm256_cvtepi32_ps(x), _mm256_cvtepi32_ps(y));
    const __m256 test = _mm256_cmp_ps(rounded, _mm256_cvtepi32_ps(limit), _CMP_GT_OQ);
    store(out[EXACT_SPLIT] + i, mask, _mm256_and_si256(exact, one));
    store(out[ROUNDED_SPLIT] + i, mask, _mm256_and_si256(_mm256_castps_si256(test), one));
}

void avx2(const int32_t *const in[], int32_t *const out[], size_t count)
{
    size_t i = 0;
    for (; count - i >= 8; i += 8)
        block(in, out, i, NULL);
    if (i != count) {
        const __m256i lanes = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
        const __m256i active = _mm256_set1_epi32((int)(count - i));
        const __m256i mask = _mm256_cmpgt_epi32(active, lanes);
        block(in, out, i, &mask);
    }
}
