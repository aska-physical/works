#include "engine.h"
#include <immintrin.h>

#define NAME(name) avx2_##name
#define LANES 8
typedef __m256i word;
typedef __m256i mask;
#define LOAD(ptr) _mm256_loadu_si256((const __m256i_u *)(ptr))
#define SAVE(ptr, x) _mm256_storeu_si256((__m256i_u *)(ptr), (x))
#define VALUE(n) _mm256_set1_epi32(n)
#define ADD(a, b) _mm256_add_epi32((a), (b))
#define SUB(a, b) _mm256_sub_epi32((a), (b))
#define MUL(a, b) _mm256_mullo_epi32((a), (b))
#define LT(a, b) _mm256_cmpgt_epi32((b), (a))
#define CHOOSE(m, a, b) _mm256_blendv_epi8((b), (a), (m))

#include "kernel.inc"
#ifdef TEST_MUTATIONS
#include "mutations.inc"
#endif
