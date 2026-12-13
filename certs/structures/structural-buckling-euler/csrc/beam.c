#include "beam.h"

#if (defined(__x86_64__) || defined(__i386__)) && \
    (defined(__GNUC__) || defined(__clang__)) && !defined(BEAM_SCALAR_ONLY)
#include <immintrin.h>
#define BEAM_X86 1
#else
#define BEAM_X86 0
#endif

int beam_available(enum beam_isa isa)
{
    switch (isa) {
    case BEAM_SCALAR:
    case BEAM_AUTO:
        return 1;
#if BEAM_X86
    case BEAM_AVX2:
        return __builtin_cpu_supports("avx2") != 0;
    case BEAM_AVX512F:
        return __builtin_cpu_supports("avx512f") != 0;
#endif
    default:
        return 0;
    }
}

/* Keep the same input check in each target so the compiler can use the
 * selected vector width even for the validation pass. */
static inline int valid(const int64_t *x, size_t count)
{
    uint64_t bad = 0;
    for (size_t i = 0; i < count; ++i)
        bad |= x[i] < -BEAM_MAX_INPUT || x[i] > BEAM_MAX_INPUT;
    return !bad;
}

/* Only one element contributes at each end. Reverse the coordinate and
 * the sign of both slope DOFs to reuse the left endpoint formula. */
static void endpoint(const int64_t *x, int64_t *a, int64_t *b,
                     struct beam_forms *s, size_t i, size_t j, int64_t sign)
{
    const int64_t dw = x[i] - x[j];
    const int64_t t = x[i+1], u = x[j+1];
    a[i]   = 12*dw + sign*6*(t + u);
    a[i+1] = sign*6*dw + 4*t + 2*u;
    b[i]   = 36*dw + sign*3*(t + u);
    b[i+1] = sign*3*dw + 4*t - u;
    s->numerator   += x[i]*a[i] + t*a[i+1];
    s->denominator += x[i]*b[i] + t*b[i+1];
}

static void interior(size_t i, size_t end, const int64_t *x,
                     int64_t *a, int64_t *b, struct beam_forms *s)
{
    for (; i < end; i += 2) {
        const int64_t w = x[i], t = x[i+1];
        const int64_t dd = 2*w - x[i-2] - x[i+2];
        const int64_t dw = x[i-2] - x[i+2];
        const int64_t dt = x[i+3] - x[i-1];
        const int64_t st = x[i-1] + x[i+3];
        a[i]   = 12*dd + 6*dt;
        a[i+1] = 8*t + 6*dw + 2*st;
        b[i]   = 36*dd + 3*dt;
        b[i+1] = 8*t + 3*dw - st;
        s->numerator   += w*a[i] + t*a[i+1];
        s->denominator += w*b[i] + t*b[i+1];
    }
}

#if BEAM_X86
/* Each adjacent lane pair holds (w, t). Multiplications take the signed
 * low 32 bits of each 64-bit lane and return full 64-bit products.
 * All inputs to these multiplications fit in 32 bits by the bounds below.
 * No 64-bit multiply extension beyond AVX-512F is required.
 * With aligned storage, a short scalar prefix avoids vector stores
 * spanning cache lines. Return the first unprocessed index, or zero
 * for out-of-range data. */
__attribute__((target("avx2")))
static size_t avx2(size_t end, const int64_t *x, int64_t *a, int64_t *b,
                   struct beam_forms *s)
{
    if (!valid(x, end+2))
        return 0;
    const __m256i ca = _mm256_set_epi64x(8, 24, 8, 24);
    const __m256i cb = _mm256_set_epi64x(8, 72, 8, 72);
    const __m256i na = _mm256_set_epi64x(2, -12, 2, -12);
    const __m256i nb = _mm256_set_epi64x(-1, -36, -1, -36);
    const __m256i skew = _mm256_set_epi64x(-3, 3, -3, 3);
    __m256i num = _mm256_setzero_si256(), den = num;
    size_t i = 2;
    if (end >= 8 && !((uintptr_t)a % 32)) {
        interior(i, 4, x, a, b, s);
        i = 4;
    }
    for (; i + 4 <= end; i += 4) {
        const __m256i l = _mm256_loadu_si256((const __m256i_u *)(x+i-2));
        const __m256i c = _mm256_loadu_si256((const __m256i_u *)(x+i));
        const __m256i r = _mm256_loadu_si256((const __m256i_u *)(x+i+2));
        const __m256i sum = _mm256_add_epi64(l, r);
        const __m256i diff = _mm256_sub_epi64(r, l);
        const __m256i cross = _mm256_mul_epi32(skew, _mm256_shuffle_epi32(diff, 0x4e));
        const __m256i ax = _mm256_add_epi64(_mm256_add_epi64(
            _mm256_mul_epi32(ca, c), _mm256_mul_epi32(na, sum)),
            _mm256_add_epi64(cross, cross));
        const __m256i bx = _mm256_add_epi64(_mm256_add_epi64(
            _mm256_mul_epi32(cb, c), _mm256_mul_epi32(nb, sum)), cross);
        _mm256_storeu_si256((__m256i_u *)(a+i), ax);
        _mm256_storeu_si256((__m256i_u *)(b+i), bx);
        num = _mm256_add_epi64(num, _mm256_mul_epi32(c, ax));
        den = _mm256_add_epi64(den, _mm256_mul_epi32(c, bx));
    }
    int64_t n[4], d[4];
    _mm256_storeu_si256((__m256i_u *)n, num);
    _mm256_storeu_si256((__m256i_u *)d, den);
    for (size_t k = 0; k < 4; ++k) {
        s->numerator += n[k];
        s->denominator += d[k];
    }
    return i;
}

__attribute__((target("avx512f")))
static size_t avx512f(size_t end, const int64_t *x, int64_t *a, int64_t *b,
                      struct beam_forms *s)
{
    if (!valid(x, end+2))
        return 0;
    const __m512i ca = _mm512_set_epi64(8, 24, 8, 24, 8, 24, 8, 24);
    const __m512i cb = _mm512_set_epi64(8, 72, 8, 72, 8, 72, 8, 72);
    const __m512i na = _mm512_set_epi64(2, -12, 2, -12, 2, -12, 2, -12);
    const __m512i nb = _mm512_set_epi64(-1, -36, -1, -36, -1, -36, -1, -36);
    const __m512i skew = _mm512_set_epi64(-3, 3, -3, 3, -3, 3, -3, 3);
    __m512i num = _mm512_setzero_si512(), den = num;
    size_t i = 2;
    if (end >= 16 && !((uintptr_t)a % 64)) {
        interior(i, 8, x, a, b, s);
        i = 8;
    }
    for (; i + 8 <= end; i += 8) {
        const __m512i l = _mm512_loadu_si512(x+i-2);
        const __m512i c = _mm512_loadu_si512(x+i);
        const __m512i r = _mm512_loadu_si512(x+i+2);
        const __m512i sum = _mm512_add_epi64(l, r);
        const __m512i diff = _mm512_sub_epi64(r, l);
        const __m512i cross = _mm512_mul_epi32(skew, _mm512_shuffle_epi32(diff, 0x4e));
        const __m512i ax = _mm512_add_epi64(_mm512_add_epi64(
            _mm512_mul_epi32(ca, c), _mm512_mul_epi32(na, sum)),
            _mm512_add_epi64(cross, cross));
        const __m512i bx = _mm512_add_epi64(_mm512_add_epi64(
            _mm512_mul_epi32(cb, c), _mm512_mul_epi32(nb, sum)), cross);
        _mm512_storeu_si512(a+i, ax);
        _mm512_storeu_si512(b+i, bx);
        num = _mm512_add_epi64(num, _mm512_mul_epi32(c, ax));
        den = _mm512_add_epi64(den, _mm512_mul_epi32(c, bx));
    }
    s->numerator += _mm512_reduce_add_epi64(num);
    s->denominator += _mm512_reduce_add_epi64(den);
    return i;
}
#endif

enum beam_status beam_apply(enum beam_isa isa, size_t n, int64_t p, int64_t q,
                            const int64_t *x, int64_t *ax, int64_t *bx,
                            struct beam_forms *forms)
{
    if (n < 1 || n > BEAM_MAX_ELEMENTS || p < 0 || q < 1 ||
        !x || !ax || !bx || !forms || x == ax || x == bx || ax == bx)
        return BEAM_INVALID;
    if (!beam_available(isa))
        return BEAM_UNAVAILABLE;

    /* Absolute row sums are at most 60 and 150. Thus each output entry
     * is at most 150 * 2^20 in magnitude, and even the sum of absolute
     * products is at most 2^15 * 150 * 2^40 < 2^63. */
    const size_t end = 2*n;
    struct beam_forms s = {0};
    size_t i;
#if BEAM_X86
    if (isa == BEAM_AUTO)
        isa = beam_available(BEAM_AVX512F) ? BEAM_AVX512F :
              beam_available(BEAM_AVX2) ? BEAM_AVX2 : BEAM_SCALAR;
    if (isa == BEAM_AVX512F)
        i = avx512f(end, x, ax, bx, &s);
    else if (isa == BEAM_AVX2)
        i = avx2(end, x, ax, bx, &s);
    else
#endif
        i = valid(x, end+2) ? 2 : 0;
    if (!i)
        return BEAM_RANGE;
    endpoint(x, ax, bx, &s, 0, 2, 1);
    endpoint(x, ax, bx, &s, end, end-2, -1);
    interior(i, end, x, ax, bx, &s);

    if (s.numerator < 0 || s.denominator < 0 ||
        s.numerator > INT64_MAX/q || (p && s.denominator > INT64_MAX/p))
        return BEAM_RANGE;
    s.margin = q*s.numerator - p*s.denominator;
    *forms = s;
    return BEAM_OK;
}
