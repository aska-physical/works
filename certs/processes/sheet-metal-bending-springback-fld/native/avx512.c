#include "kernels.h"
#include <immintrin.h>

static inline void block(const int32_t *const in[], int32_t *const out[],
                         size_t i, __mmask16 active)
{
    const __m512i zero = _mm512_setzero_si512();
    const __m512i r = _mm512_maskz_loadu_epi32(active, in[IN_RADIUS] + i);
    const __m512i t = _mm512_maskz_loadu_epi32(active, in[IN_THICKNESS] + i);
    const __m512i a = _mm512_maskz_loadu_epi32(active, in[IN_ANGLE] + i);
    const __m512i sum = _mm512_add_epi32(r, t);
    const __m512i p = _mm512_add_epi32(r, sum);
    const __m512i d = _mm512_slli_epi32(sum, 2);
    const __m512i pt = _mm512_mullo_epi32(p, t);
    const __m512i h = _mm512_add_epi32(_mm512_mullo_epi32(d, r), pt);
    const __m512i outer = _mm512_mullo_epi32(_mm512_sub_epi32(d, p), t);
    _mm512_mask_storeu_epi32(out[K_NUM] + i, active, p);
    _mm512_mask_storeu_epi32(out[K_DEN] + i, active, d);
    _mm512_mask_storeu_epi32(out[BA_NUM] + i, active, _mm512_mullo_epi32(a, h));
    _mm512_mask_storeu_epi32(out[BA_DEN] + i, active, _mm512_slli_epi32(d, 3));
    _mm512_mask_storeu_epi32(out[OUTER_NUM] + i, active, outer);
    _mm512_mask_storeu_epi32(out[INNER_NUM] + i, active, _mm512_sub_epi32(zero, pt));
    _mm512_mask_storeu_epi32(out[STRAIN_DEN] + i, active, h);

    const __m512i reduction = _mm512_maskz_loadu_epi32(active, in[IN_REDUCTION] + i);
    const __m512i minimum = _mm512_sub_epi32(_mm512_set1_epi32(32), reduction);
    const __mmask16 crack = _mm512_cmplt_epi32_mask(_mm512_mullo_epi32(reduction, sum),
                                                    _mm512_slli_epi32(t, 5));
    _mm512_mask_storeu_epi32(out[MIN_NUM] + i, active, minimum);
    _mm512_mask_storeu_epi32(out[MIN_DEN] + i, active, reduction);
    _mm512_mask_storeu_epi32(out[CRACK] + i, active, _mm512_maskz_set1_epi32(crack, 1));

    const __m512i y = _mm512_maskz_loadu_epi32(active, in[IN_YIELD] + i);
    const __m512i u = _mm512_mullo_epi32(r, y);
    const __m512i v = _mm512_slli_epi32(t, 6);
    const __m512i diff = _mm512_sub_epi32(v, _mm512_add_epi32(u, u));
    const __m512i residual = _mm512_max_epi32(diff, zero);
    const __m512i square = _mm512_mullo_epi32(residual, residual);
    const __m512i retained = _mm512_mullo_epi32(square, _mm512_add_epi32(v, u));
    const __m512i cube = _mm512_mullo_epi32(_mm512_mullo_epi32(v, v), v);
    _mm512_mask_storeu_epi32(out[SPRING_NUM] + i, active, retained);
    _mm512_mask_storeu_epi32(out[SPRING_DEN] + i, active, cube);

    const __m512i b = _mm512_maskz_loadu_epi32(active, in[IN_BETA] + i);
    const __m512i n = _mm512_maskz_loadu_epi32(active, in[IN_HARDENING] + i);
    const __m512i major = _mm512_maskz_loadu_epi32(active, in[IN_MAJOR] + i);
    const __mmask16 swift = _mm512_cmpgt_epi32_mask(b, zero);
    const __m512i hill_num = _mm512_slli_epi32(n, 4);
    const __m512i hill_den = _mm512_add_epi32(_mm512_set1_epi32(16), b);
    const __m512i b2 = _mm512_mullo_epi32(b, b);
    const __m512i b16 = _mm512_slli_epi32(b, 4);
    const __m512i base = _mm512_add_epi32(_mm512_set1_epi32(256), b2);
    const __m512i factor = _mm512_add_epi32(base, b16);
    const __m512i divisor = _mm512_sub_epi32(_mm512_add_epi32(base, base), b16);
    const __m512i num = _mm512_mask_mullo_epi32(hill_num, swift,
                                                _mm512_slli_epi32(n, 5), factor);
    const __m512i den = _mm512_mask_mullo_epi32(hill_den, swift, hill_den, divisor);
    const __mmask16 split = _mm512_cmpgt_epi32_mask(_mm512_mullo_epi32(major, den), num);
    _mm512_mask_storeu_epi32(out[LIMIT_NUM] + i, active, num);
    _mm512_mask_storeu_epi32(out[LIMIT_DEN] + i, active, den);
    _mm512_mask_storeu_epi32(out[SPLIT] + i, active, _mm512_maskz_set1_epi32(split, 1));

    const __m512i x = _mm512_maskz_loadu_epi32(active, in[IN_X] + i);
    const __m512i minor = _mm512_maskz_loadu_epi32(active, in[IN_Y] + i);
    const __m512i limit = _mm512_maskz_loadu_epi32(active, in[IN_H] + i);
    const __mmask16 exact = _mm512_cmpgt_epi32_mask(_mm512_add_epi32(x, minor), limit);
    const __m512 rounded = _mm512_add_ps(_mm512_cvtepi32_ps(x), _mm512_cvtepi32_ps(minor));
    const __mmask16 test = _mm512_cmp_ps_mask(rounded, _mm512_cvtepi32_ps(limit), _CMP_GT_OQ);
    _mm512_mask_storeu_epi32(out[EXACT_SPLIT] + i, active, _mm512_maskz_set1_epi32(exact, 1));
    _mm512_mask_storeu_epi32(out[ROUNDED_SPLIT] + i, active, _mm512_maskz_set1_epi32(test, 1));
}

void avx512(const int32_t *const in[], int32_t *const out[], size_t count)
{
    size_t i = 0;
    for (; count - i >= 16; i += 16)
        block(in, out, i, 0xffff);
    if (i != count)
        block(in, out, i, (__mmask16)((1u << (count - i)) - 1u));
}
