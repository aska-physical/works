#include "engine.h"
#include <immintrin.h>

#define NAME(name) avx512_##name
#define LANES 16
typedef __m512i word;
typedef __mmask16 mask;
#define LOAD(ptr) _mm512_loadu_si512(ptr)
#define SAVE(ptr, x) _mm512_storeu_si512((ptr), (x))
#define VALUE(n) _mm512_set1_epi32(n)
#define ADD(a, b) _mm512_add_epi32((a), (b))
#define SUB(a, b) _mm512_sub_epi32((a), (b))
#define MUL(a, b) _mm512_mullo_epi32((a), (b))
#define LT(a, b) _mm512_cmplt_epi32_mask((a), (b))
#define CHOOSE(m, a, b) _mm512_mask_blend_epi32((m), (b), (a))

#include "kernel.inc"
#ifdef TEST_MUTATIONS
#include "mutations.inc"
#endif
