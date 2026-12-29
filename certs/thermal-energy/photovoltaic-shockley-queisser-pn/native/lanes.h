#ifndef LANES_H
#define LANES_H

#include <stddef.h>
#include <stdint.h>

/* Full blocks are unaligned. Masked loads and stores cover partial blocks
   without reading another column or writing past the requested interval. */
#if defined(__AVX512F__)
#include <immintrin.h>
enum { WIDTH = 16 };
typedef __m512i Word;
#define ENGINE avx512f
#define LABEL "AVX-512F"

static inline __mmask16 mask(size_t n)
{
    return (__mmask16)((1u << n) - 1u);
}

static inline Word load(const int32_t *p, size_t n)
{
    return n == WIDTH ? _mm512_loadu_si512(p) : _mm512_maskz_loadu_epi32(mask(n), p);
}

static inline void store(int32_t *p, size_t n, Word v)
{
    if (n == WIDTH) _mm512_storeu_si512(p, v);
    else _mm512_mask_storeu_epi32(p, mask(n), v);
}

static inline Word broadcast(int32_t a) { return _mm512_set1_epi32(a); }
static inline Word add(Word a, Word b) { return _mm512_add_epi32(a, b); }
static inline Word sub(Word a, Word b) { return _mm512_sub_epi32(a, b); }
static inline Word mul(Word a, Word b) { return _mm512_mullo_epi32(a, b); }
static inline Word minimum(Word a, Word b) { return _mm512_min_epi32(a, b); }
static inline Word magnitude(Word a) { return _mm512_abs_epi32(a); }
static inline Word take_if_less(Word a, Word b, Word value)
{
    return _mm512_maskz_mov_epi32(_mm512_cmplt_epi32_mask(a, b), value);
}

#elif defined(__AVX2__)
#include <immintrin.h>
enum { WIDTH = 8 };
typedef __m256i Word;
#define ENGINE avx2
#define LABEL "AVX2"

static inline Word mask(size_t n)
{
    Word indices = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    return _mm256_cmpgt_epi32(_mm256_set1_epi32((int)n), indices);
}

static inline Word load(const int32_t *p, size_t n)
{
    if (n == WIDTH) return _mm256_loadu_si256((const __m256i_u *)p);
    return _mm256_maskload_epi32(p, mask(n));
}

static inline void store(int32_t *p, size_t n, Word v)
{
    if (n == WIDTH) _mm256_storeu_si256((__m256i_u *)p, v);
    else _mm256_maskstore_epi32(p, mask(n), v);
}

static inline Word broadcast(int32_t a) { return _mm256_set1_epi32(a); }
static inline Word add(Word a, Word b) { return _mm256_add_epi32(a, b); }
static inline Word sub(Word a, Word b) { return _mm256_sub_epi32(a, b); }
static inline Word mul(Word a, Word b) { return _mm256_mullo_epi32(a, b); }
static inline Word minimum(Word a, Word b) { return _mm256_min_epi32(a, b); }
static inline Word magnitude(Word a) { return _mm256_abs_epi32(a); }
static inline Word take_if_less(Word a, Word b, Word value)
{
    return _mm256_and_si256(_mm256_cmpgt_epi32(b, a), value);
}

#else
enum { WIDTH = 1 };
typedef int32_t Word;
#define ENGINE scalar
#define LABEL "scalar"
static inline Word load(const int32_t *p, size_t n) { (void)n; return *p; }
static inline void store(int32_t *p, size_t n, Word v) { (void)n; *p = v; }
static inline Word broadcast(int32_t a) { return a; }
static inline Word add(Word a, Word b) { return a + b; }
static inline Word sub(Word a, Word b) { return a - b; }
static inline Word mul(Word a, Word b) { return a * b; }
static inline Word minimum(Word a, Word b) { return a < b ? a : b; }
static inline Word magnitude(Word a) { return a < 0 ? -a : a; }
static inline Word take_if_less(Word a, Word b, Word value)
{
    return a < b ? value : 0;
}
#endif
#endif
