#include "kernel.h"
#include <immintrin.h>

typedef __m256i lanes;
#define constant _mm256_set1_epi32
#define add _mm256_add_epi32
#define sub _mm256_sub_epi32
#define mul _mm256_mullo_epi32

static inline lanes load(const uint32_t *p)
{
    return _mm256_load_si256((const lanes *)p);
}

static inline void store(uint32_t *p, lanes v)
{
    _mm256_store_si256((lanes *)p, v);
}

static inline lanes below(lanes x, lanes y)
{
    /* Bias both unsigned operands before the signed comparison. */
    const lanes high = constant(INT32_MIN);
    const lanes mask = _mm256_cmpgt_epi32(_mm256_xor_si256(y, high),
                                          _mm256_xor_si256(x, high));
    return _mm256_and_si256(mask, constant(1));
}

static inline lanes at_most(lanes x, lanes y)
{
    return sub(constant(1), below(y, x));
}

#define WIDTH 8
#define VECTOR_KERNEL avx2
#include "vector.h"
