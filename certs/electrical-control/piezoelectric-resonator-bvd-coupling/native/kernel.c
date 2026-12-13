#include "bvd.h"

/* Compile the same rational expressions with three sets of lane operations.
   All products and partial sums fit signed 32 bits on the validated domain. */
#if defined(BVD_AVX512F)
#include <immintrin.h>
typedef __m512i lane;
enum { WIDTH = 16 };
#define KERNEL bvd_avx512f
#define READ _mm512_loadu_si512
#define WRITE _mm512_storeu_si512
#define ADD _mm512_add_epi32
#define SUB _mm512_sub_epi32
#define MUL _mm512_mullo_epi32
#define SPLAT _mm512_set1_epi32

static inline lane compare(lane a, lane b)
{
    lane gt = _mm512_maskz_set1_epi32(_mm512_cmpgt_epi32_mask(a, b), 1);
    return _mm512_mask_set1_epi32(gt, _mm512_cmplt_epi32_mask(a, b), -1);
}

static inline lane band(lane imag, lane den)
{
    lane normal = compare(imag, SPLAT(0));
    return _mm512_mask_set1_epi32(normal, _mm512_cmpeq_epi32_mask(den, SPLAT(0)), 2);
}

#elif defined(BVD_AVX2)
#include <immintrin.h>
typedef __m256i lane;
enum { WIDTH = 8 };
#define KERNEL bvd_avx2
#define READ(p) _mm256_loadu_si256((const __m256i_u *)(p))
#define WRITE(p, v) _mm256_storeu_si256((__m256i_u *)(p), (v))
#define ADD _mm256_add_epi32
#define SUB _mm256_sub_epi32
#define MUL _mm256_mullo_epi32
#define SPLAT _mm256_set1_epi32

static inline lane compare(lane a, lane b)
{
    /* A true comparison fills the lane with minus one. */
    return SUB(_mm256_cmpgt_epi32(b, a), _mm256_cmpgt_epi32(a, b));
}

static inline lane band(lane imag, lane den)
{
    lane normal = compare(imag, SPLAT(0));
    return _mm256_blendv_epi8(normal, SPLAT(2), _mm256_cmpeq_epi32(den, SPLAT(0)));
}

#else
typedef int32_t lane;
enum { WIDTH = 1 };
#define KERNEL bvd_scalar
#define READ(p) (*(p))
#define WRITE(p, v) (*(p) = (v))
#define ADD(a, b) ((a) + (b))
#define SUB(a, b) ((a) - (b))
#define MUL(a, b) ((a) * (b))
#define SPLAT(v) (v)

static inline lane compare(lane a, lane b)
{
    return (a > b) - (a < b);
}

static inline lane band(lane imag, lane den)
{
    return den == 0 ? 2 : compare(imag, 0);
}

int bvd_valid(size_t n, const int32_t *input)
{
    if (!input || !n || n > SIZE_MAX / (BVD_OUTPUTS * sizeof(int32_t)))
        return 0;
    for (size_t i = 0; i < n; ++i) {
        const int64_t scale = input[BVD_SCALE * n + i];
        const int64_t d = input[BVD_DETUNING * n + i];
        const int64_t e = input[BVD_LOSS * n + i];
        const int64_t k = input[BVD_SHUNT * n + i];
        const int64_t h = input[BVD_LOAD * n + i];
        if (scale < 1 || scale > 20000 || d <= -scale || d > scale ||
            e < 0 || k < 1 || k > 10000 || h < 1 || h > 10000 ||
            k * d < -scale || k * d > 2 * scale || k * e > scale)
            return 0;
    }
    return 1;
}
#endif

#define GET(field) READ(input + (field) * n + i)
#define PUT(field, value) WRITE(output + (field) * n + i, value)

static inline void sweep(size_t n, size_t start,
                         const int32_t *restrict input, int32_t *restrict output)
{
    size_t i = start;
    for (; n - i >= WIDTH; i += WIDTH) {
        const lane scale = GET(BVD_SCALE);
        const lane d = GET(BVD_DETUNING);
        const lane e = GET(BVD_LOSS);
        const lane k = GET(BVD_SHUNT);
        const lane h = GET(BVD_LOAD);

        /* Y/(omega Cm) and (omega Cm) Z share the two numerators.
           The sign of the imaginary numerator is reversed for Y. */
        const lane residual = SUB(scale, MUL(k, d));
        const lane ke = MUL(k, e);
        const lane norm = MUL(ke, ke);
        const lane d2 = MUL(d, d);
        const lane ideal_den = MUL(residual, residual);
        const lane ideal_imag = MUL(d, residual);
        const lane y_den = ADD(d2, MUL(e, e));
        const lane z_den = ADD(ideal_den, norm);
        const lane imag = SUB(MUL(scale, d), MUL(k, y_den));
        PUT(BVD_REAL, MUL(scale, e));
        PUT(BVD_IMAG, imag);
        PUT(BVD_Y_DEN, y_den);
        PUT(BVD_Z_DEN, z_den);
        PUT(BVD_SIGN, band(imag, z_den));
        PUT(BVD_IDEAL_IMAG, ideal_imag);
        PUT(BVD_IDEAL_Y_DEN, d2);
        PUT(BVD_IDEAL_Z_DEN, ideal_den);
        PUT(BVD_IDEAL_SIGN, band(ideal_imag, ideal_den));

        const lane load = ADD(k, h);
        PUT(BVD_PULL_NUM, ADD(load, SPLAT(1)));
        PUT(BVD_PULL_DEN, load);
        PUT(BVD_PULL_CMP, compare(MUL(d, load), scale));

        const lane m2_num = MUL(scale, ADD(scale, d));
        PUT(BVD_M2_NUM, m2_num);
        PUT(BVD_M2_DEN, norm);
        PUT(BVD_M2_CMP, compare(m2_num, MUL(SPLAT(4), norm)));
    }
#if defined(BVD_AVX2) || defined(BVD_AVX512F)
    if (i < n)
        bvd_tail(n, i, input, output);
#endif
}

void KERNEL(size_t n, const int32_t *restrict input, int32_t *restrict output)
{
    sweep(n, 0, input, output);
}

#if !defined(BVD_AVX2) && !defined(BVD_AVX512F)
void bvd_tail(size_t n, size_t start, const int32_t *restrict input, int32_t *restrict output)
{
    sweep(n, start, input, output);
}
#endif
