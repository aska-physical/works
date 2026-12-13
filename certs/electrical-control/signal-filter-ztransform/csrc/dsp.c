#include "dsp.h"

#include <string.h>

#if (defined(__x86_64__) || defined(__i386__)) && defined(__GNUC__) && !defined(DSP_SCALAR_ONLY)
#include <immintrin.h>
#define SIMD 1
#define AVX2 __attribute__((target("avx2")))
#define AVX512F __attribute__((target("avx512f")))
#else
#define SIMD 0
#endif

int dsp_available(int isa)
{
    switch (isa) {
    case DSP_AUTO:
    case DSP_SCALAR:
        return 1;
#if SIMD
    case DSP_AVX2:
        return __builtin_cpu_supports("avx2") != 0;
    case DSP_AVX512F:
        return __builtin_cpu_supports("avx512f") != 0;
#endif
    default:
        return 0;
    }
}

int dsp_best(void)
{
    if (dsp_available(DSP_AVX512F))
        return DSP_AVX512F;
    return dsp_available(DSP_AVX2) ? DSP_AVX2 : DSP_SCALAR;
}

static int resolve(int isa)
{
    if (isa < DSP_AUTO || isa > DSP_AVX512F)
        return DSP_INVALID;
    if (isa == DSP_AUTO)
        return dsp_best();
    return dsp_available(isa) ? isa : DSP_UNAVAILABLE;
}

/* |product| <= 2^30, so even 65536 taps and the rounding bias fit easily. */
static int16_t round_q14(int64_t sum)
{
    int64_t q = sum < 0 ? -((-sum + 8192) / 16384) : (sum + 8192) / 16384;
    if (q < INT16_MIN)
        return INT16_MIN;
    if (q > INT16_MAX)
        return INT16_MAX;
    return (int16_t)q;
}

static void fir_scalar(const int16_t *x, size_t start, size_t end,
                       const int16_t *taps, size_t ntaps, int16_t *y)
{
    for (size_t n = start; n < end; ++n) {
        size_t count = n + 1 < ntaps ? n + 1 : ntaps;
        int64_t sum = 0;
        for (size_t k = 0; k < count; ++k)
            sum += (int64_t)x[n - k] * taps[k];
        y[n] = round_q14(sum);
    }
}

/* Keep one channel's four delays in registers for the entire block. */
static void sos_scalar(const int16_t *x, size_t frames, size_t channels,
                       const int16_t *b, int16_t *s, int16_t *y, size_t first)
{
    for (size_t c = first; c < channels; ++c) {
        int64_t x1 = s[c], x2 = s[c + channels];
        int64_t y1 = s[c + 2 * channels], y2 = s[c + 3 * channels];
        for (size_t i = c; i < frames * channels; i += channels) {
            int64_t x0 = x[i];
            int64_t sum = b[0] * x0 + b[1] * x1 + b[2] * x2
                        - b[3] * y1 - b[4] * y2;
            y[i] = round_q14(sum);
            x2 = x1;
            x1 = x0;
            y2 = y1;
            y1 = y[i];
        }
        s[c] = (int16_t)x1;
        s[c + channels] = (int16_t)x2;
        s[c + 2 * channels] = (int16_t)y1;
        s[c + 3 * channels] = (int16_t)y2;
    }
}

#if SIMD
/* Each 64-bit lane holds one output. The low signed 32 bits carry one
 * operand for a widening multiply. No intermediate pair sums in 32 bits. */
static AVX2 __m256i load4(const int16_t *x)
{
    __m128i v = _mm_setzero_si128();
    memcpy(&v, x, 4 * sizeof(*x));
    return _mm256_cvtepi16_epi64(v);
}

static AVX2 void store4(int16_t *y, __m256i v)
{
    /* Select low words by pairs of 32-bit lanes, then saturate. */
    __m256i idx = _mm256_setr_epi32(0, 2, 4, 6, 0, 2, 4, 6);
    __m128i lo = _mm256_castsi256_si128(_mm256_permutevar8x32_epi32(v, idx));
    __m128i packed = _mm_packs_epi32(lo, lo);
    memcpy(y, &packed, 4 * sizeof(*y));
}

static AVX2 __m256i round4(__m256i sum)
{
    /* floor((sum + 8192 - (sum < 0)) / 16384). A logical shift is
     * sufficient because store4 keeps only the low 32 bits per lane. */
    __m256i sign = _mm256_cmpgt_epi64(_mm256_setzero_si256(), sum);
    __m256i bias = _mm256_add_epi64(_mm256_set1_epi64x(8192), sign);
    return _mm256_srli_epi64(_mm256_add_epi64(sum, bias), 14);
}

static AVX2 __m256i fir_round4(__m256i sum, size_t ntaps)
{
    /* For long filters the rounded result might not fit signed 32 bits.
     * Clipping here only affects values already beyond both output rails. */
    if (ntaps >= 32768) {
        __m256i hi = _mm256_set1_epi64x(INT32_MAX);
        __m256i lo = _mm256_set1_epi64x(INT32_MIN);
        sum = _mm256_blendv_epi8(sum, hi, _mm256_cmpgt_epi64(sum, hi));
        sum = _mm256_blendv_epi8(sum, lo, _mm256_cmpgt_epi64(lo, sum));
    }
    return round4(sum);
}

static AVX2 size_t fir4(const int16_t *x, size_t n, size_t frames,
                        const int16_t *taps, size_t ntaps, int16_t *y)
{
    /* Broadcast each coefficient once for four independent dot products. */
    for (; n + 16 <= frames; n += 16) {
        __m256i s0 = _mm256_setzero_si256();
        __m256i s1 = s0, s2 = s0, s3 = s0;
        for (size_t k = 0; k < ntaps; ++k) {
            __m256i b = _mm256_set1_epi32(taps[k]);
            const int16_t *u = x + n - k;
            s0 = _mm256_add_epi64(s0, _mm256_mul_epi32(load4(u), b));
            s1 = _mm256_add_epi64(s1, _mm256_mul_epi32(load4(u + 4), b));
            s2 = _mm256_add_epi64(s2, _mm256_mul_epi32(load4(u + 8), b));
            s3 = _mm256_add_epi64(s3, _mm256_mul_epi32(load4(u + 12), b));
        }
        store4(y + n, fir_round4(s0, ntaps));
        store4(y + n + 4, fir_round4(s1, ntaps));
        store4(y + n + 8, fir_round4(s2, ntaps));
        store4(y + n + 12, fir_round4(s3, ntaps));
    }
    for (; n + 4 <= frames; n += 4) {
        __m256i sum = _mm256_setzero_si256();
        for (size_t k = 0; k < ntaps; ++k) {
            __m256i b = _mm256_set1_epi32(taps[k]);
            sum = _mm256_add_epi64(sum, _mm256_mul_epi32(load4(x + n - k), b));
        }
        store4(y + n, fir_round4(sum, ntaps));
    }
    return n;
}

static AVX2 size_t sos4(const int16_t *x, size_t frames, size_t channels,
                        const int16_t *b, int16_t *s, int16_t *y)
{
    __m256i b0 = _mm256_set1_epi32(b[0]);
    __m256i b1 = _mm256_set1_epi32(b[1]);
    __m256i b2 = _mm256_set1_epi32(b[2]);
    __m256i a1 = _mm256_set1_epi32(-b[3]);
    __m256i a2 = _mm256_set1_epi32(-b[4]);
    size_t c = 0;
    for (; c + 4 <= channels; c += 4) {
        __m256i x1 = load4(s + c), x2 = load4(s + c + channels);
        __m256i y1 = load4(s + c + 2 * channels), y2 = load4(s + c + 3 * channels);
        for (size_t i = c; i < frames * channels; i += channels) {
            __m256i x0 = load4(x + i);
            __m256i past = _mm256_add_epi64(_mm256_mul_epi32(x1, b1),
                                            _mm256_mul_epi32(x2, b2));
            __m256i feed = _mm256_add_epi64(_mm256_mul_epi32(x0, b0), past);
            __m256i back = _mm256_add_epi64(_mm256_mul_epi32(y1, a1),
                                            _mm256_mul_epi32(y2, a2));
            store4(y + i, round4(_mm256_add_epi64(feed, back)));
            x2 = x1;
            x1 = x0;
            y2 = y1;
            y1 = load4(y + i);
        }
        store4(s + c, x1);
        store4(s + c + channels, x2);
        store4(s + c + 2 * channels, y1);
        store4(s + c + 3 * channels, y2);
    }
    return c;
}

static AVX512F __m512i load8(const int16_t *x)
{
    __m128i v;
    memcpy(&v, x, sizeof(v));
    return _mm512_cvtepi16_epi64(v);
}

static AVX512F void store8(int16_t *y, __m512i v)
{
    __m128i packed = _mm512_cvtsepi64_epi16(v);
    memcpy(y, &packed, sizeof(packed));
}

static AVX512F __m512i round8(__m512i sum)
{
    __m512i bias = _mm512_sub_epi64(_mm512_set1_epi64(8192), _mm512_srli_epi64(sum, 63));
    return _mm512_srai_epi64(_mm512_add_epi64(sum, bias), 14);
}

static AVX512F size_t fir8(const int16_t *x, size_t n, size_t frames,
                           const int16_t *taps, size_t ntaps, int16_t *y)
{
    /* Broadcast each coefficient once for four independent dot products. */
    for (; n + 32 <= frames; n += 32) {
        __m512i s0 = _mm512_setzero_si512();
        __m512i s1 = s0, s2 = s0, s3 = s0;
        for (size_t k = 0; k < ntaps; ++k) {
            __m512i b = _mm512_set1_epi32(taps[k]);
            const int16_t *u = x + n - k;
            s0 = _mm512_add_epi64(s0, _mm512_mul_epi32(load8(u), b));
            s1 = _mm512_add_epi64(s1, _mm512_mul_epi32(load8(u + 8), b));
            s2 = _mm512_add_epi64(s2, _mm512_mul_epi32(load8(u + 16), b));
            s3 = _mm512_add_epi64(s3, _mm512_mul_epi32(load8(u + 24), b));
        }
        store8(y + n, round8(s0));
        store8(y + n + 8, round8(s1));
        store8(y + n + 16, round8(s2));
        store8(y + n + 24, round8(s3));
    }
    for (; n + 8 <= frames; n += 8) {
        __m512i sum = _mm512_setzero_si512();
        for (size_t k = 0; k < ntaps; ++k) {
            __m512i b = _mm512_set1_epi32(taps[k]);
            sum = _mm512_add_epi64(sum, _mm512_mul_epi32(load8(x + n - k), b));
        }
        store8(y + n, round8(sum));
    }
    return n;
}

static AVX512F size_t sos8(const int16_t *x, size_t frames, size_t channels,
                           const int16_t *b, int16_t *s, int16_t *y)
{
    __m512i b0 = _mm512_set1_epi32(b[0]);
    __m512i b1 = _mm512_set1_epi32(b[1]);
    __m512i b2 = _mm512_set1_epi32(b[2]);
    __m512i a1 = _mm512_set1_epi32(-b[3]);
    __m512i a2 = _mm512_set1_epi32(-b[4]);
    size_t c = 0;
    for (; c + 8 <= channels; c += 8) {
        __m512i x1 = load8(s + c), x2 = load8(s + c + channels);
        __m512i y1 = load8(s + c + 2 * channels), y2 = load8(s + c + 3 * channels);
        for (size_t i = c; i < frames * channels; i += channels) {
            __m512i x0 = load8(x + i);
            __m512i past = _mm512_add_epi64(_mm512_mul_epi32(x1, b1),
                                            _mm512_mul_epi32(x2, b2));
            __m512i feed = _mm512_add_epi64(_mm512_mul_epi32(x0, b0), past);
            __m512i back = _mm512_add_epi64(_mm512_mul_epi32(y1, a1),
                                            _mm512_mul_epi32(y2, a2));
            store8(y + i, round8(_mm512_add_epi64(feed, back)));
            x2 = x1;
            x1 = x0;
            y2 = y1;
            y1 = load8(y + i);
        }
        store8(s + c, x1);
        store8(s + c + channels, x2);
        store8(s + c + 2 * channels, y1);
        store8(s + c + 3 * channels, y2);
    }
    return c;
}
#endif

/* Limit object sizes so both byte counts and traversals fit in ptrdiff_t. */
#define SAMPLE_LIMIT ((size_t)PTRDIFF_MAX / sizeof(int16_t))

int dsp_fir(int isa, const int16_t *x, size_t frames, const int16_t *taps,
            size_t ntaps, int16_t *y)
{
    if (!x || !taps || !y || !ntaps || ntaps > DSP_MAX_TAPS ||
        !frames || frames > SAMPLE_LIMIT)
        return DSP_INVALID;
    int mode = resolve(isa);
    if (mode < 0)
        return mode;
    size_t n = 0;
#if SIMD
    if (mode != DSP_SCALAR && frames >= ntaps) {
        n = ntaps - 1;
        fir_scalar(x, 0, n, taps, ntaps, y);
        if (mode == DSP_AVX512F)
            n = fir8(x, n, frames, taps, ntaps, y);
        else
            n = fir4(x, n, frames, taps, ntaps, y);
    }
#endif
    fir_scalar(x, n, frames, taps, ntaps, y);
    return DSP_OK;
}

int dsp_sos(int isa, const int16_t *x, size_t frames, size_t channels,
            const int16_t *coeff, size_t sections, int16_t *state, int16_t *y)
{
    if (!x || !coeff || !state || !y || !frames || !channels || !sections ||
        frames > SAMPLE_LIMIT / channels || sections > SAMPLE_LIMIT / 5 ||
        sections > SAMPLE_LIMIT / 4 / channels)
        return DSP_INVALID;
    int mode = resolve(isa);
    if (mode < 0)
        return mode;
    for (size_t j = 0; j < sections; ++j) {
        size_t first = 0;
#if SIMD
        if (mode == DSP_AVX512F)
            first = sos8(x, frames, channels, coeff, state, y);
        else if (mode == DSP_AVX2)
            first = sos4(x, frames, channels, coeff, state, y);
#endif
        sos_scalar(x, frames, channels, coeff, state, y, first);
        x = y;
        state += 4 * channels;
        coeff += 5;
    }
    return DSP_OK;
}
