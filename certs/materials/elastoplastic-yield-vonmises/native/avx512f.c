#include <immintrin.h>

typedef __m512i Lanes;
#define KERNEL avx512f
#define TARGET __attribute__((target("avx512f")))
#define mul _mm512_mul_epi32
#define splat _mm512_set1_epi64

#include "vector.h"
