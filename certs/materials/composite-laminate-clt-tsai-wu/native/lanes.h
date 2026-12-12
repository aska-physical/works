#ifndef LAMINATE_LANES_H
#define LAMINATE_LANES_H

#include "engine.h"

#if defined(__AVX512F__)
#include <immintrin.h>
#define EVALUATE avx512f
enum { LANES = 16 };
typedef __m512i V;
typedef __m512i Wide;
#define load _mm512_loadu_si512
#define store _mm512_storeu_si512
#define fill _mm512_set1_epi32
#define add _mm512_add_epi32
#define sub _mm512_sub_epi32
#define mul _mm512_mullo_epi32
#define widen _mm512_mul_epi32
#define plus64 _mm512_add_epi64
#define odd(v) _mm512_srli_epi64((v), 32)
static inline Wide greater(Wide a, int64_t limit)
{
    __mmask8 mask = _mm512_cmpgt_epi64_mask(a, _mm512_set1_epi64(limit));
    return _mm512_maskz_mov_epi64(mask, _mm512_set1_epi64(-1));
}
#elif defined(__AVX2__)
#include <immintrin.h>
#define EVALUATE avx2
enum { LANES = 8 };
typedef __m256i V;
typedef __m256i Wide;
static inline V load(const int32_t *p) { return _mm256_loadu_si256((const V *)p); }
static inline void store(void *p, V v) { _mm256_storeu_si256((V *)p, v); }
#define fill _mm256_set1_epi32
#define add _mm256_add_epi32
#define sub _mm256_sub_epi32
#define mul _mm256_mullo_epi32
#define widen _mm256_mul_epi32
#define plus64 _mm256_add_epi64
#define odd(v) _mm256_srli_epi64((v), 32)
static inline Wide greater(Wide a, int64_t limit)
{
    return _mm256_cmpgt_epi64(a, _mm256_set1_epi64x(limit));
}
#else
#define EVALUATE scalar
enum { LANES = 1 };
typedef int32_t V;
typedef int64_t Wide;
static inline V load(const int32_t *p) { return *p; }
#define store(p, v) (*(p) = (v))
static inline V fill(int32_t x) { return x; }
static inline V add(V x, V y) { return x + y; }
static inline V sub(V x, V y) { return x - y; }
static inline V mul(V x, V y) { return x * y; }
static inline Wide widen(V x, V y) { return (int64_t)x * y; }
static inline Wide plus64(Wide x, Wide y) { return x + y; }
static inline Wide greater(Wide a, int64_t limit) { return -(a > limit); }
#endif

#endif
