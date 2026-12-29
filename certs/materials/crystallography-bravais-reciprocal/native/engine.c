#include "engine.h"

static void scalar_bragg(const Inputs *x, Results *y, size_t i, size_t end)
{
    for (; i < end; ++i) {
        uint64_t h = (uint64_t)x->v[H][i], k = (uint64_t)x->v[K][i];
        uint64_t l = (uint64_t)x->v[L][i], s = h + k + l;
        int bcc = (s & 1) == 0;
        int fcc = (((h ^ k) | (h ^ l)) & 1) == 0;
        int64_t diamond = fcc ? ((s & 3) == 0 ? 64 : (bcc ? 0 : 32)) : 0;
        y->v[SC][i] = 1;
        y->v[BCC][i] = bcc * 4;
        y->v[FCC][i] = fcc * 16;
        y->v[DIAMOND][i] = diamond;
        y->v[EXTINCT][i] = 2 * !bcc + 4 * !fcc + 8 * (diamond == 0);
    }
}

static void scalar_metric(const Inputs *x, Results *y, size_t i, size_t end)
{
    for (; i < end; ++i) {
        int64_t norm = 0;
        for (int j = M; j < M + 9; j += 3) {
            int64_t q = x->v[j][i] * x->v[H][i]
                      + x->v[j + 1][i] * x->v[K][i]
                      + x->v[j + 2][i] * x->v[L][i];
            norm += q * q;
        }
        y->v[NORM2][i] = norm;
    }
}

static void scalar_basis(const Inputs *x, Results *y, size_t i, size_t end)
{
    for (; i < end; ++i) {
        int64_t a = x->v[U][i],     b = x->v[U + 1][i], c = x->v[U + 2][i];
        int64_t d = x->v[U + 3][i], e = x->v[U + 4][i], f = x->v[U + 5][i];
        int64_t g = x->v[U + 6][i], h = x->v[U + 7][i], k = x->v[U + 8][i];
        int64_t det = a * (e*k - f*h) + b * (f*g - d*k) + c * (d*h - e*g);
        y->v[DET][i] = det;
        y->v[UNIT][i] = det == 1 || det == -1;
    }
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>

#define AVX2 __attribute__((target("avx2")))
#define AVX512 __attribute__((target("avx512f")))

static AVX2 void bragg2(const Inputs *x, Results *y, size_t i, size_t end)
{
    const __m256i zero = _mm256_setzero_si256(), one = _mm256_set1_epi64x(1);
    for (; i + 4 <= end; i += 4) {
        __m256i h = _mm256_loadu_si256((const void *)&x->v[H][i]);
        __m256i k = _mm256_loadu_si256((const void *)&x->v[K][i]);
        __m256i l = _mm256_loadu_si256((const void *)&x->v[L][i]);
        __m256i s = _mm256_add_epi64(h, _mm256_add_epi64(k, l));
        __m256i p = _mm256_or_si256(_mm256_xor_si256(h, k), _mm256_xor_si256(k, l));
        __m256i b = _mm256_cmpeq_epi64(_mm256_and_si256(s, one), zero);
        __m256i f = _mm256_cmpeq_epi64(_mm256_and_si256(p, one), zero);
        __m256i full = _mm256_cmpeq_epi64(_mm256_and_si256(s, _mm256_set1_epi64x(3)), zero);
        __m256i dia = _mm256_and_si256(f, _mm256_or_si256(
            _mm256_andnot_si256(b, _mm256_set1_epi64x(32)),
            _mm256_and_si256(full, _mm256_set1_epi64x(64))));
        __m256i no_b = _mm256_andnot_si256(b, _mm256_set1_epi64x(2));
        __m256i no_f = _mm256_andnot_si256(f, _mm256_set1_epi64x(4));
        __m256i no_d = _mm256_and_si256(_mm256_cmpeq_epi64(dia, zero), _mm256_set1_epi64x(8));
        __m256i absent = _mm256_or_si256(no_b, _mm256_or_si256(no_f, no_d));
        _mm256_storeu_si256((void *)&y->v[SC][i], one);
        _mm256_storeu_si256((void *)&y->v[BCC][i], _mm256_and_si256(b, _mm256_set1_epi64x(4)));
        _mm256_storeu_si256((void *)&y->v[FCC][i], _mm256_and_si256(f, _mm256_set1_epi64x(16)));
        _mm256_storeu_si256((void *)&y->v[DIAMOND][i], dia);
        _mm256_storeu_si256((void *)&y->v[EXTINCT][i], absent);
    }
    scalar_bragg(x, y, i, end);
}

static AVX512 void bragg512(const Inputs *x, Results *y, size_t i, size_t end)
{
    const __m512i one = _mm512_set1_epi64(1);
    for (; i + 8 <= end; i += 8) {
        __m512i h = _mm512_loadu_si512(&x->v[H][i]);
        __m512i k = _mm512_loadu_si512(&x->v[K][i]);
        __m512i l = _mm512_loadu_si512(&x->v[L][i]);
        __m512i s = _mm512_add_epi64(h, _mm512_add_epi64(k, l));
        __m512i p = _mm512_or_si512(_mm512_xor_si512(h, k), _mm512_xor_si512(h, l));
        __mmask8 b = _mm512_testn_epi64_mask(s, one);
        __mmask8 f = _mm512_testn_epi64_mask(p, one);
        __mmask8 full = f & _mm512_testn_epi64_mask(s, _mm512_set1_epi64(3));
        __mmask8 half = f & ~b;
        __m512i dia = _mm512_mask_set1_epi64(_mm512_maskz_set1_epi64(full, 64), half, 32);
        __m512i absent = _mm512_or_si512(_mm512_maskz_set1_epi64(~b, 2),
                         _mm512_or_si512(_mm512_maskz_set1_epi64(~f, 4),
                                         _mm512_maskz_set1_epi64(~(full | half), 8)));
        _mm512_storeu_si512(&y->v[SC][i], one);
        _mm512_storeu_si512(&y->v[BCC][i], _mm512_maskz_set1_epi64(b, 4));
        _mm512_storeu_si512(&y->v[FCC][i], _mm512_maskz_set1_epi64(f, 16));
        _mm512_storeu_si512(&y->v[DIAMOND][i], dia);
        _mm512_storeu_si512(&y->v[EXTINCT][i], absent);
    }
    scalar_bragg(x, y, i, end);
}

/* mul_epi32 widens the signed low word of each 64-bit lane. Every factor
   fits: |(Mh)_j| <= 48,000,000 and |cofactor| <= 2,000,000. The upper
   32 bits of a completed square or triple product are retained. */
#define TARGET AVX2
#define VECTOR __m256i
#define LANES 4
#define LOAD(j) _mm256_loadu_si256((const void *)&x->v[j][i])
#define STORE(j, vout) _mm256_storeu_si256((void *)&y->v[j][i], vout)
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define METRIC_FN metric2
#define BASIS_FN basis2
#define IS_UNIT(d) _mm256_and_si256(_mm256_set1_epi64x(1), _mm256_or_si256( \
    _mm256_cmpeq_epi64(d, _mm256_set1_epi64x(1)), _mm256_cmpeq_epi64(d, _mm256_set1_epi64x(-1))))
#include "linear.h"

#define TARGET AVX512
#define VECTOR __m512i
#define LANES 8
#define LOAD(j) _mm512_loadu_si512(&x->v[j][i])
#define STORE(j, vout) _mm512_storeu_si512(&y->v[j][i], vout)
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define METRIC_FN metric512
#define BASIS_FN basis512
#define IS_UNIT(d) _mm512_maskz_set1_epi64( \
    _mm512_cmpeq_epi64_mask(_mm512_abs_epi64(d), _mm512_set1_epi64(1)), 1)
#include "linear.h"
#endif

size_t dispatch(Engine engines[MAX_ENGINES])
{
    size_t n = 0;
    engines[n++] = (Engine){"scalar", {scalar_bragg, scalar_metric, scalar_basis}};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[n++] = (Engine){"AVX2", {bragg2, metric2, basis2}};
    if (__builtin_cpu_supports("avx512f"))
        engines[n++] = (Engine){"AVX-512F", {bragg512, metric512, basis512}};
#endif
    return n;
}
