/* SPDX-License-Identifier: Apache-2.0 */
#include <immintrin.h>

#include "chatter.h"

static __m256i load(const int32_t *p)
{
    return _mm256_loadu_si256((const __m256i_u *)p);
}

static void store(int32_t *p, __m256i x)
{
    _mm256_storeu_si256((__m256i_u *)p, x);
}

static __m256i sign(__m256i x)
{
    const __m256i zero = _mm256_setzero_si256();
    /* A true comparison returns all ones. */
    return _mm256_sub_epi32(_mm256_cmpgt_epi32(zero, x), _mm256_cmpgt_epi32(x, zero));
}

void avx2(size_t blocks, const Samples *restrict in, Results *restrict out)
{
    const __m256i q = _mm256_set1_epi32(128);
    const __m256i q2 = _mm256_set1_epi32(16384);
    for (size_t i = 0; i < blocks; ++i) {
        for (size_t j = 0; j < LANES; j += 8) {
            const __m256i u = load(in[i].u + j);
            const __m256i v = load(in[i].v + j);
            const __m256i p = load(in[i].p + j);
            const __m256i a = _mm256_sub_epi32(q2, _mm256_mullo_epi32(u, u));
            const __m256i h = _mm256_slli_epi32(_mm256_mullo_epi32(u, v), 1);
            const __m256i d = _mm256_add_epi32(_mm256_mullo_epi32(a, a),
                                              _mm256_mullo_epi32(h, h));
            const __m256i floor = _mm256_slli_epi32(_mm256_mullo_epi32(v, _mm256_add_epi32(q, v)), 2);
            const __m256i margin = _mm256_add_epi32(d, _mm256_mullo_epi32(p, a));
            store(out[i].value[REAL] + j, a);
            store(out[i].value[IMAG] + j, _mm256_sub_epi32(_mm256_setzero_si256(), h));
            store(out[i].value[DENOM] + j, d);
            store(out[i].value[FLOOR_SIGN] + j, sign(_mm256_sub_epi32(floor, p)));
            store(out[i].value[LOBE_SIGN] + j, sign(margin));
        }
    }
}
