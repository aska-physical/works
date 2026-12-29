#include "kernels.h"
#include <immintrin.h>

/* Compile twice. Every lane is one independent design. The small wrappers
   keep the integer algebra identical across the two instruction sets. */
#if defined(__AVX512F__)
typedef __m512i lanes;
#define VESSELS vessels_avx512f
#define COLUMNS columns_avx512f
#define splat _mm512_set1_epi32
#define add _mm512_add_epi32
#define sub _mm512_sub_epi32
#define mul _mm512_mullo_epi32
#define absolute _mm512_abs_epi32
#define load _mm512_loadu_si512
#define store _mm512_storeu_si512

static inline lanes ge(lanes x, lanes y)
{
    return _mm512_maskz_set1_epi32(_mm512_cmpge_epi32_mask(x, y), 1);
}
#elif defined(__AVX2__)
typedef __m256i lanes;
#define VESSELS vessels_avx2
#define COLUMNS columns_avx2
#define splat _mm256_set1_epi32
#define add _mm256_add_epi32
#define sub _mm256_sub_epi32
#define mul _mm256_mullo_epi32
#define absolute _mm256_abs_epi32
#define load(p) _mm256_loadu_si256((const void *)(p))
#define store(p, x) _mm256_storeu_si256((void *)(p), (x))

static inline lanes ge(lanes x, lanes y)
{
    return _mm256_andnot_si256(_mm256_cmpgt_epi32(y, x), splat(1));
}
#else
#error "Select AVX2 or AVX-512F"
#endif

enum { WIDTH = sizeof(lanes) / sizeof(int32_t) };

void VESSELS(size_t count, size_t pitch,
             const int32_t *restrict input, int32_t *restrict output)
{
    size_t i = 0;
    for (; count - i >= WIDTH; i += WIDTH) {
        const lanes a = load(input + A * pitch + i);
        const lanes b = load(input + B * pitch + i);
        const lanes pi = load(input + P_IN * pitch + i);
        const lanes po = load(input + P_OUT * pitch + i);
        const lanes a2 = mul(a, a), b2 = mul(b, b);
        const lanes d = sub(b2, a2);
        const lanes axial = sub(mul(pi, a2), mul(po, b2));
        const lanes inner = mul(sub(pi, po), b2);
        const lanes outer = mul(sub(pi, po), a2);
        const lanes tresca = mul(splat(2), absolute(inner));
        const lanes limit = mul(load(input + V_YIELD * pitch + i), d);
        const lanes vm2 = mul(splat(3), mul(inner, inner));

        store(output + D * pitch + i, d);
        store(output + RADIAL_A * pitch + i, sub(axial, inner));
        store(output + HOOP_A * pitch + i, add(axial, inner));
        store(output + RADIAL_B * pitch + i, sub(axial, outer));
        store(output + HOOP_B * pitch + i, add(axial, outer));
        store(output + AXIAL * pitch + i, axial);
        store(output + TRESCA * pitch + i, tresca);
        store(output + TRESCA_MARGIN * pitch + i, sub(limit, tresca));
        store(output + MISES_MARGIN_SQ * pitch + i, sub(mul(limit, limit), vm2));
    }
    if (i < count) {
        vessels_scalar(count - i, pitch, input + i, output + i);
    }
}

void COLUMNS(size_t count, size_t pitch,
             const int32_t *restrict input, int32_t *restrict output)
{
    size_t i = 0;
    for (; count - i >= WIDTH; i += WIDTH) {
        const lanes m = load(input + E_DIV_10 * pitch + i);
        const lanes x = load(input + LENGTH_RATIO * pitch + i);
        const lanes q = load(input + TEN_K * pitch + i);
        const lanes y = load(input + C_YIELD * pitch + i);
        const lanes qx = mul(q, x);
        const lanes lo = mul(splat(98696), m), hi = mul(splat(98697), m);
        const lanes limit = mul(mul(splat(10), y), mul(qx, qx));

        store(output + LOWER * pitch + i, lo);
        store(output + UPPER * pitch + i, hi);
        store(output + LIMIT * pitch + i, limit);
        store(output + REGIME * pitch + i, sub(ge(lo, limit), ge(limit, hi)));
    }
    if (i < count) {
        columns_scalar(count - i, pitch, input + i, output + i);
    }
}
