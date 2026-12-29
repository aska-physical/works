#ifndef LITHOGRAPHY_LANES_H
#define LITHOGRAPHY_LANES_H

#include <stdint.h>
#if LANES != 1
#include <immintrin.h>
#endif

/* All comparisons produce a full-word mask. AVX-512F can expand a predicate
   with a masked broadcast, so no AVX-512DQ mask conversion is needed. */
#if LANES == 1
#define KERNEL scalar
typedef int32_t Word;
static inline Word read_word(const int32_t *p) { return *p; }
static inline void write_word(int32_t *p, Word v) { *p = v; }
static inline Word splat(int32_t v) { return v; }
static inline Word add(Word x, Word y) { return x + y; }
static inline Word mul(Word x, Word y) { return x * y; }
static inline Word both(Word x, Word y) { return x & y; }
static inline Word either(Word x, Word y) { return x | y; }
static inline Word xor_bits(Word x, Word y) { return x ^ y; }
static inline Word eq(Word x, Word y) { return -(x == y); }
static inline Word gt(Word x, Word y) { return -(x > y); }
#elif LANES == 8
#define KERNEL avx2
typedef __m256i Word;
static inline Word read_word(const int32_t *p)
{
    return _mm256_loadu_si256((const __m256i_u *)p);
}
static inline void write_word(int32_t *p, Word v)
{
    _mm256_storeu_si256((__m256i_u *)p, v);
}
#define splat _mm256_set1_epi32
#define add _mm256_add_epi32
#define mul _mm256_mullo_epi32
#define both _mm256_and_si256
#define either _mm256_or_si256
#define xor_bits _mm256_xor_si256
#define eq _mm256_cmpeq_epi32
#define gt _mm256_cmpgt_epi32
#elif LANES == 16
#define KERNEL avx512f
typedef __m512i Word;
#define read_word _mm512_loadu_si512
#define write_word _mm512_storeu_si512
#define splat _mm512_set1_epi32
#define add _mm512_add_epi32
#define mul _mm512_mullo_epi32
#define both _mm512_and_si512
#define either _mm512_or_si512
#define xor_bits _mm512_xor_si512
static inline Word eq(Word x, Word y)
{
    return _mm512_maskz_set1_epi32(_mm512_cmpeq_epi32_mask(x, y), -1);
}
static inline Word gt(Word x, Word y)
{
    return _mm512_maskz_set1_epi32(_mm512_cmpgt_epi32_mask(x, y), -1);
}
#else
#error "Select 1, 8 or 16 lanes"
#endif

/* Return 0 or 1, including equality on the passing side. */
static inline Word ge(Word x, Word y)
{
    return add(splat(1), gt(y, x));
}

#endif
