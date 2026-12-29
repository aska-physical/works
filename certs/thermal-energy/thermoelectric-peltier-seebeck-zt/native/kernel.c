#include "engine.h"

/* Each translation unit is compiled for just one instruction set. */
#if WIDTH == 1
typedef int32_t word;
static inline word load(const int32_t *p) { return *p; }
static inline void store(int32_t *p, word x) { *p = x; }
static inline word add(word x, word y) { return x + y; }
static inline word sub(word x, word y) { return x - y; }
static inline word mul(word x, word y) { return x * y; }
static inline word broadcast(int32_t x) { return x; }

#elif WIDTH == 8
#include <immintrin.h>
typedef __m256i word;
static inline word load(const int32_t *p) {
    return _mm256_loadu_si256((const __m256i_u *)p);
}
static inline void store(int32_t *p, word x) {
    _mm256_storeu_si256((__m256i_u *)p, x);
}
static inline word add(word x, word y) { return _mm256_add_epi32(x, y); }
static inline word sub(word x, word y) { return _mm256_sub_epi32(x, y); }
static inline word mul(word x, word y) { return _mm256_mullo_epi32(x, y); }
static inline word broadcast(int32_t x) { return _mm256_set1_epi32(x); }

#elif WIDTH == 16
#include <immintrin.h>
typedef __m512i word;
static inline word load(const int32_t *p) { return _mm512_loadu_si512(p); }
static inline void store(int32_t *p, word x) { _mm512_storeu_si512(p, x); }
static inline word add(word x, word y) { return _mm512_add_epi32(x, y); }
static inline word sub(word x, word y) { return _mm512_sub_epi32(x, y); }
static inline word mul(word x, word y) { return _mm512_mullo_epi32(x, y); }
static inline word broadcast(int32_t x) { return _mm512_set1_epi32(x); }
#else
#error "Choose WIDTH equal to 1, 8 or 16"
#endif

static inline word twice(word x) { return add(x, x); }
static inline word square(word x) { return mul(x, x); }
#define READ(field) load(&in->col[field][j])
#define WRITE(field, value) store(&out->col[field][j], (value))

#include "equations.inc"

#ifdef TEST_MUTATIONS
#include "mutants.inc"
#endif
