#include "heat.h"

#include <string.h>

#if !defined(HEAT_NO_SIMD) && (defined(__x86_64__) || defined(__i386__)) && \
    (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>
#define HEAT_X86 1
#define AVX2 __attribute__((target("avx2")))
#define AVX512F __attribute__((target("avx512f")))
#else
#define HEAT_X86 0
#endif

/* The validated range keeps differences and their magnitudes in int64_t.
 * Shifting a nonnegative magnitude gives truncation on either sign. */
static inline int64_t flux(int64_t difference, int shift)
{
    int64_t magnitude = difference < 0 ? -difference : difference;
    int64_t units = magnitude >> shift;
    return difference < 0 ? -units : units;
}

/* Horizontal edge j carries flux from j+1 into j. Reuse it with opposite
 * sign for cell j+1. The vertical terms are zero for a one-row grid. */
static inline void finish_row(int64_t *out, const int64_t *row,
                              const int64_t *up, const int64_t *down,
                              size_t x, size_t n, int shift, int periodic)
{
    size_t previous = x ? x - 1 : (periodic ? n - 1 : 0);
    int64_t left = flux(row[x] - row[previous], shift);
    for (; x < n; ++x) {
        size_t next = x + 1 < n ? x + 1 : (periodic ? 0 : x);
        int64_t center = row[x];
        int64_t right = flux(row[next] - center, shift);
        int64_t update = right - left;
        if (up) {
            update += flux(up[x] - center, shift) + flux(down[x] - center, shift);
        }
        out[x] = center + update;
        left = right;
    }
}

typedef void (*row_fn)(int64_t *, const int64_t *, const int64_t *,
                       const int64_t *, size_t, int, int);

static void scalar_row(int64_t *out, const int64_t *row,
                       const int64_t *up, const int64_t *down,
                       size_t n, int shift, int periodic)
{
    finish_row(out, row, up, down, 0, n, shift, periodic);
}

#if HEAT_X86
static inline AVX2 __m256i flux4(__m256i difference, __m128i count)
{
    __m256i sign = _mm256_cmpgt_epi64(_mm256_setzero_si256(), difference);
    __m256i magnitude = _mm256_sub_epi64(_mm256_xor_si256(difference, sign), sign);
    __m256i units = _mm256_srl_epi64(magnitude, count);
    return _mm256_sub_epi64(_mm256_xor_si256(units, sign), sign);
}

static inline AVX2 __m256i load4(const int64_t *p)
{
    return _mm256_loadu_si256((const __m256i_u *)p);
}

static AVX2 void avx2_row(int64_t *out, const int64_t *row,
                          const int64_t *up, const int64_t *down,
                          size_t n, int shift, int periodic)
{
    __m128i count = _mm_cvtsi32_si128(shift);
    __m256i previous = _mm256_set1_epi64x(periodic ? flux(row[0] - row[n - 1], shift) : 0);
    size_t x = 0;
    /* Leave the right boundary and at most three more cells to the tail. */
    for (; x + 4 < n; x += 4) {
        __m256i center = load4(row + x);
        __m256i right = flux4(_mm256_sub_epi64(load4(row + x + 1), center), count);
        /* Bridge the two 128-bit lanes before shifting by one cell. */
        __m256i bridge = _mm256_permute2x128_si256(previous, right, 0x21);
        __m256i left = _mm256_alignr_epi8(right, bridge, 8);
        __m256i update = _mm256_sub_epi64(right, left);
        if (up) {
            __m256i a = flux4(_mm256_sub_epi64(load4(up + x), center), count);
            __m256i b = flux4(_mm256_sub_epi64(load4(down + x), center), count);
            update = _mm256_add_epi64(update, _mm256_add_epi64(a, b));
        }
        _mm256_storeu_si256((__m256i_u *)(out + x), _mm256_add_epi64(center, update));
        previous = right;
    }
    finish_row(out, row, up, down, x, n, shift, periodic);
}

static inline AVX512F __m512i flux8(__m512i difference, __m128i count, __m512i bias)
{
    /* Arithmetic right shift floors. Add the denominator minus one to
     * negative differences so that both signs round toward zero. */
    __mmask8 negative = _mm512_cmpgt_epi64_mask(_mm512_setzero_si512(), difference);
    __m512i adjusted = _mm512_mask_add_epi64(difference, negative, difference, bias);
    return _mm512_sra_epi64(adjusted, count);
}

static AVX512F void avx512f_row(int64_t *out, const int64_t *row,
                                const int64_t *up, const int64_t *down,
                                size_t n, int shift, int periodic)
{
    __m128i count = _mm_cvtsi32_si128(shift);
    __m512i bias = _mm512_set1_epi64((1 << shift) - 1);
    __m512i previous = _mm512_set1_epi64(periodic ? flux(row[0] - row[n - 1], shift) : 0);
    size_t x = 0;
    for (; x + 8 < n; x += 8) {
        __m512i center = _mm512_loadu_si512(row + x);
        __m512i next = _mm512_loadu_si512(row + x + 1);
        __m512i right = flux8(_mm512_sub_epi64(next, center), count, bias);
        __m512i left = _mm512_alignr_epi64(right, previous, 7);
        __m512i update = _mm512_sub_epi64(right, left);
        if (up) {
            __m512i a = _mm512_sub_epi64(_mm512_loadu_si512(up + x), center);
            __m512i b = _mm512_sub_epi64(_mm512_loadu_si512(down + x), center);
            __m512i y = _mm512_add_epi64(flux8(a, count, bias), flux8(b, count, bias));
            update = _mm512_add_epi64(update, y);
        }
        _mm512_storeu_si512(out + x, _mm512_add_epi64(center, update));
        previous = right;
    }
    finish_row(out, row, up, down, x, n, shift, periodic);
}
#endif

static row_fn select_row(int isa)
{
#if HEAT_X86
    if ((isa == HEAT_AUTO || isa == HEAT_AVX512F) && __builtin_cpu_supports("avx512f"))
        return avx512f_row;
    if ((isa == HEAT_AUTO || isa == HEAT_AVX2) && __builtin_cpu_supports("avx2"))
        return avx2_row;
#endif
    return (isa == HEAT_AUTO || isa == HEAT_SCALAR) ? scalar_row : NULL;
}

int heat_supported(int isa)
{
    return select_row(isa) != NULL;
}

int heat_run(int64_t *grid, int64_t *scratch, size_t width, size_t height,
             size_t steps, int shift, int boundary, int isa)
{
    if (!grid || !scratch || !width || !height ||
        width > (size_t)PTRDIFF_MAX / sizeof(*grid) / height ||
        (shift != 2 && shift != 3) ||
        (boundary != HEAT_NEUMANN && boundary != HEAT_PERIODIC) ||
        isa < HEAT_AUTO || isa > HEAT_AVX512F)
        return HEAT_INVALID;

    size_t cells = width * height;
    size_t bytes = cells * sizeof(*grid);
    uintptr_t a = (uintptr_t)grid, b = (uintptr_t)scratch;
    if (a % _Alignof(int64_t) || b % _Alignof(int64_t) ||
        (a > b ? a - b : b - a) < bytes)
        return HEAT_INVALID;

    row_fn run_row = select_row(isa);
    if (!run_row)
        return HEAT_UNAVAILABLE;
    for (size_t j = 0; j < cells; ++j) {
        if (grid[j] < -HEAT_LIMIT || grid[j] > HEAT_LIMIT)
            return HEAT_INVALID;
    }

    int periodic = boundary == HEAT_PERIODIC;
    int64_t *src = grid, *dst = scratch;
    for (size_t k = 0; k < steps; ++k) {
        for (size_t y = 0; y < height; ++y) {
            size_t before = y ? y - 1 : (periodic ? height - 1 : 0);
            size_t after = y + 1 < height ? y + 1 : (periodic ? 0 : y);
            const int64_t *up = height == 1 ? NULL : src + width * before;
            const int64_t *down = height == 1 ? NULL : src + width * after;
            run_row(dst + y * width, src + y * width, up, down, width, shift, periodic);
        }
        int64_t *temp = src;
        src = dst;
        dst = temp;
    }
    if (src != grid)
        memcpy(grid, src, bytes);
    return HEAT_OK;
}
