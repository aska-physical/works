#include <immintrin.h>

typedef __m256i Lanes;
#define KERNEL avx2
#define TARGET __attribute__((target("avx2")))
#define mul _mm256_mul_epi32
#define splat _mm256_set1_epi64x

#include "vector.h"
