#include "kernel.h"
#include <immintrin.h>

typedef __m512i lanes;
#define constant _mm512_set1_epi32
#define add _mm512_add_epi32
#define sub _mm512_sub_epi32
#define mul _mm512_mullo_epi32

static inline lanes load(const uint32_t *p)
{
    return _mm512_load_si512(p);
}

static inline void store(uint32_t *p, lanes v)
{
    _mm512_store_si512(p, v);
}

static inline lanes below(lanes x, lanes y)
{
    return _mm512_maskz_set1_epi32(_mm512_cmplt_epu32_mask(x, y), 1);
}

static inline lanes at_most(lanes x, lanes y)
{
    return _mm512_maskz_set1_epi32(_mm512_cmple_epu32_mask(x, y), 1);
}

#define WIDTH 16
#define VECTOR_KERNEL avx512
#include "vector.h"
