#include "kernel.h"

#include <immintrin.h>

#if defined(__AVX512F__)
#define KERNEL avx512f
enum { WIDTH = 16 };
typedef __m512i block;
typedef __mmask16 mask;

static inline mask lanes(size_t left)
{
    return (mask)(left >= WIDTH ? 0xffffU : (1U << left) - 1U);
}

static inline block read_block(const int32_t *p, mask valid)
{
    return _mm512_maskz_loadu_epi32(valid, p);
}

static inline void write_block(int32_t *p, mask valid, block value)
{
    _mm512_mask_storeu_epi32(p, valid, value);
}

static inline block multiply(block a, block b)
{
    return _mm512_mullo_epi32(a, b);
}

static inline block classify(block pp, block e, block pit)
{
    const mask above = _mm512_cmpgt_epi32_mask(e, pp);
    const mask below = _mm512_cmpgt_epi32_mask(pit, e);
    const block pass = _mm512_maskz_set1_epi32(above, PASSIVE);
    return _mm512_mask_mov_epi32(_mm512_set1_epi32(BREAKDOWN), below, pass);
}

#elif defined(__AVX2__)
#define KERNEL avx2
enum { WIDTH = 8 };
typedef __m256i block;
typedef __m256i mask;

static inline mask lanes(size_t left)
{
    const block index = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    const int used = left >= WIDTH ? WIDTH : (int)left;
    return _mm256_cmpgt_epi32(_mm256_set1_epi32(used), index);
}

static inline block read_block(const int32_t *p, mask valid)
{
    return _mm256_maskload_epi32(p, valid);
}

static inline void write_block(int32_t *p, mask valid, block value)
{
    _mm256_maskstore_epi32(p, valid, value);
}

static inline block multiply(block a, block b)
{
    return _mm256_mullo_epi32(a, b);
}

static inline block classify(block pp, block e, block pit)
{
    const mask above = _mm256_cmpgt_epi32(e, pp);
    const mask below = _mm256_cmpgt_epi32(pit, e);
    const block pass = _mm256_and_si256(above, _mm256_set1_epi32(PASSIVE));
    return _mm256_blendv_epi8(_mm256_set1_epi32(BREAKDOWN), pass, below);
}
#else
#error "Select AVX2 or AVX-512F"
#endif

#define READ(field) read_block(x->col[field] + i, valid)
#define WRITE(field, value) write_block(y->col[field] + i, valid, value)

void KERNEL(const inputs *x, outputs *y, size_t count)
{
    for (size_t i = 0; i < count; i += WIDTH) {
        const mask valid = lanes(count - i);
        const block current = multiply(READ(LIMIT), READ(CATHODE));
        const block area = READ(ANODE);
        const block n = READ(VALENCE);
        const block divisor = multiply(multiply(area, n), READ(DENSITY));
        const block capacity = multiply(READ(MASS), READ(CAPACITY));

        WRITE(CURRENT, current);
        WRITE(AREA, area);
        WRITE(LOSS, multiply(current, READ(MOLAR)));
        WRITE(CHARGE, n);
        WRITE(DEPTH_DIVISOR, divisor);
        WRITE(STATE, classify(READ(E_PP), READ(E_CORR), READ(E_PIT)));
        WRITE(BUDGET, multiply(capacity, READ(UTILISATION)));
        WRITE(LOAD, READ(DEMAND));
    }
}
