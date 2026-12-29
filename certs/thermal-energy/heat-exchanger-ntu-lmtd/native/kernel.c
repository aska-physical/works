#include "exchanger.h"

#if WIDTH == 1
typedef int32_t lane;
#define LOAD(p) (*(p))
#define STORE(p, x) (*(p) = (x))
#define BROADCAST(x) (x)
#define ADD(a, b) ((a) + (b))
#define SUB(a, b) ((a) - (b))
#define MUL(a, b) ((a) * (b))
#define MIN(a, b) ((a) < (b) ? (a) : (b))
#define MAX(a, b) ((a) > (b) ? (a) : (b))
#define EQ(a, b) ((a) == (b))
#define GT(a, b) ((a) > (b))
#define SELECT(test, yes, no) ((test) ? (yes) : (no))
#elif WIDTH == 8
#include <immintrin.h>
typedef __m256i lane;
#define LOAD(p) _mm256_loadu_si256((const void *)(p))
#define STORE(p, x) _mm256_storeu_si256((void *)(p), (x))
#define BROADCAST _mm256_set1_epi32
#define ADD _mm256_add_epi32
#define SUB _mm256_sub_epi32
#define MUL _mm256_mullo_epi32
#define MIN _mm256_min_epi32
#define MAX _mm256_max_epi32
#define EQ _mm256_cmpeq_epi32
#define GT _mm256_cmpgt_epi32
#define SELECT(test, yes, no) _mm256_blendv_epi8((no), (yes), (test))
#elif WIDTH == 16
#include <immintrin.h>
typedef __m512i lane;
#define LOAD _mm512_loadu_si512
#define STORE _mm512_storeu_si512
#define BROADCAST _mm512_set1_epi32
#define ADD _mm512_add_epi32
#define SUB _mm512_sub_epi32
#define MUL _mm512_mullo_epi32
#define MIN _mm512_min_epi32
#define MAX _mm512_max_epi32
#define EQ _mm512_cmpeq_epi32_mask
#define GT _mm512_cmpgt_epi32_mask
#define SELECT(test, yes, no) _mm512_mask_blend_epi32((test), (no), (yes))
#else
#error "Unknown lane count"
#endif

#define READ(field) LOAD(&in->value[field][i])
#define WRITE(field, x) STORE(&out->value[field][i], (x))
#define BOOL(test) SELECT((test), one, zero)

#if WIDTH != 1
/* The scalar translation unit also handles partial vectors without overreading. */
void scalar_tail(const inputs *in, outputs *out, size_t i, size_t n);
#endif

#include "evaluate.inc"
#ifdef MUTATION_TEST
#include "mutants.inc"
#endif
