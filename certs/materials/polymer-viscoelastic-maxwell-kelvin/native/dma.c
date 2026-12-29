/* SPDX-License-Identifier: Apache-2.0 */
#include "dma.h"

#ifndef SIMD
#error "Compile with SIMD set to 0, 2 or 512"
#endif

#if SIMD != 0
#include <immintrin.h>
#include <string.h>
#endif

#if SIMD == 0
#define KERNEL dma_scalar
enum { WIDTH = 1 };
typedef uint32_t word;
static inline word load(const uint32_t *p) { return *p; }
static inline void store(uint32_t *p, word v) { *p = v; }
static inline word add(word a, word b) { return a + b; }
static inline word sub(word a, word b) { return a - b; }
static inline word mul(word a, word b) { return a * b; }
#elif SIMD == 2
#define KERNEL dma_avx2
enum { WIDTH = 8 };
typedef __m256i word;
static inline word load(const uint32_t *p) { return _mm256_loadu_si256((const __m256i_u *)p); }
static inline void store(uint32_t *p, word v) { _mm256_storeu_si256((__m256i_u *)p, v); }
#define add _mm256_add_epi32
#define sub _mm256_sub_epi32
#define mul _mm256_mullo_epi32
#elif SIMD == 512
#define KERNEL dma_avx512
enum { WIDTH = 16 };
typedef __m512i word;
#define load _mm512_loadu_si512
#define store _mm512_storeu_si512
#define add _mm512_add_epi32
#define sub _mm512_sub_epi32
#define mul _mm512_mullo_epi32
#else
#error "Unknown SIMD selection"
#endif

/* Storage and loss share a positive denominator in each lane. */
typedef struct {
    word storage;
    word loss;
    word denominator;
} modulus;

static inline modulus branch(word g, word a, word b)
{
    const word aa = mul(a, a);
    return (modulus){mul(g, aa), mul(g, mul(a, b)), add(aa, mul(b, b))};
}

static inline modulus parallel(modulus x, modulus y)
{
    return (modulus){
        add(mul(x.storage, y.denominator), mul(y.storage, x.denominator)),
        add(mul(x.loss, y.denominator), mul(y.loss, x.denominator)),
        mul(x.denominator, y.denominator)
    };
}

static inline void block(size_t n, const uint32_t *input, uint32_t *output)
{
    const word equilibrium = load(input);
    const word h = load(input + n);
    const word g1 = load(input + 2 * n);
    modulus z = branch(g1, load(input + 3 * n), load(input + 4 * n));
    z.storage = add(z.storage, mul(equilibrium, z.denominator));
    const word hl = mul(h, z.loss);
    const word gap = sub(mul(g1, z.storage), add(hl, hl));

    const modulus second = branch(load(input + 5 * n), load(input + 6 * n), load(input + 7 * n));
    const modulus third = branch(load(input + 8 * n), load(input + 9 * n), load(input + 10 * n));
    const modulus total = parallel(z, parallel(second, third));
    const word strain = load(input + 11 * n);
    const word energy = mul(strain, mul(strain, total.loss));

    store(output, z.storage);
    store(output + n, z.loss);
    store(output + 2 * n, z.denominator);
    store(output + 3 * n, gap);
    store(output + 4 * n, total.storage);
    store(output + 5 * n, total.loss);
    store(output + 6 * n, total.denominator);
    store(output + 7 * n, energy);
}

void KERNEL(size_t n, const uint32_t *restrict input, uint32_t *restrict output)
{
    size_t i = 0;
    for (; n - i >= WIDTH; i += WIDTH) {
        block(n, input + i, output + i);
    }
#if SIMD != 0
    /* Zero padding keeps the final partial vector within the array bounds. */
    if (i != n) {
        uint32_t in[DMA_INPUTS * WIDTH] = {0};
        uint32_t out[DMA_OUTPUTS * WIDTH];
        const size_t bytes = (n - i) * sizeof(uint32_t);
        for (size_t j = 0; j < DMA_INPUTS; ++j) {
            memcpy(in + j * WIDTH, input + j * n + i, bytes);
        }
        block(WIDTH, in, out);
        for (size_t j = 0; j < DMA_OUTPUTS; ++j) {
            memcpy(output + j * n + i, out + j * WIDTH, bytes);
        }
    }
#endif
}
