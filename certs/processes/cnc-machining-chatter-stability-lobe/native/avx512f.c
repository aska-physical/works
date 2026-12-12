/* SPDX-License-Identifier: Apache-2.0 */
#include <immintrin.h>

#include "chatter.h"

static __m512i sign(__m512i x)
{
    const __m512i zero = _mm512_setzero_si512();
    const __mmask16 pos = _mm512_cmpgt_epi32_mask(x, zero);
    return _mm512_mask_set1_epi32(_mm512_srai_epi32(x, 31), pos, 1);
}

void avx512f(size_t blocks, const Samples *restrict in, Results *restrict out)
{
    const __m512i q = _mm512_set1_epi32(128);
    const __m512i q2 = _mm512_set1_epi32(16384);
    for (size_t i = 0; i < blocks; ++i) {
        const __m512i u = _mm512_loadu_si512(in[i].u);
        const __m512i v = _mm512_loadu_si512(in[i].v);
        const __m512i p = _mm512_loadu_si512(in[i].p);
        const __m512i a = _mm512_sub_epi32(q2, _mm512_mullo_epi32(u, u));
        const __m512i h = _mm512_slli_epi32(_mm512_mullo_epi32(u, v), 1);
        const __m512i d = _mm512_add_epi32(_mm512_mullo_epi32(a, a),
                                          _mm512_mullo_epi32(h, h));
        const __m512i floor = _mm512_slli_epi32(_mm512_mullo_epi32(v, _mm512_add_epi32(q, v)), 2);
        const __m512i margin = _mm512_add_epi32(d, _mm512_mullo_epi32(p, a));
        _mm512_storeu_si512(out[i].value[REAL], a);
        _mm512_storeu_si512(out[i].value[IMAG], _mm512_sub_epi32(_mm512_setzero_si512(), h));
        _mm512_storeu_si512(out[i].value[DENOM], d);
        _mm512_storeu_si512(out[i].value[FLOOR_SIGN], sign(_mm512_sub_epi32(floor, p)));
        _mm512_storeu_si512(out[i].value[LOBE_SIGN], sign(margin));
    }
}
