#include "optics.h"

/* Let a,b,s be the largest absolute entries of A,B,S, each floored at 1.
 * Require a*b*s <= 2^26 (product of the three maxima). Then A S and B A
 * are bounded by 2^28 and B(A S) by 2^30. All factors of products fit
 * signed 32 bits. Sums of at most four final squares or sixteen product
 * squares fit int64_t. Division here avoids overflow on malformed rows. */
int in_range(const Input *in, size_t lane)
{
    const int stop[] = { B, STOKES, INPUTS };
    int64_t limit = INT64_C(1) << 26;
    int j = 0;
    for (int g = 0; g < 3; ++g) {
        int64_t max = 1;
        for (; j < stop[g]; ++j) {
            int64_t x = in->v[j][lane];
            if (x < -limit || x > limit)
                return 0;
            if (x < 0)
                x = -x;
            if (x > max)
                max = x;
        }
        limit /= max;
    }
    return 1;
}

static void cascade_tail(size_t i, size_t n, const Input *restrict in,
                         Output *restrict out)
{
    for (; i < n; ++i) {
        int64_t u[4];
        for (int j = 0; j < 4; ++j) {
            int row = A + j * 4;
            u[j] = in->v[row][i]     * in->v[STOKES][i]
                 + in->v[row + 1][i] * in->v[STOKES + 1][i]
                 + in->v[row + 2][i] * in->v[STOKES + 2][i]
                 + in->v[row + 3][i] * in->v[STOKES + 3][i];
        }
        for (int j = 0; j < 4; ++j) {
            int row = B + j * 4;
            out->v[j][i] = in->v[row][i]     * u[0]
                         + in->v[row + 1][i] * u[1]
                         + in->v[row + 2][i] * u[2]
                         + in->v[row + 3][i] * u[3];
        }
        int64_t x = out->v[0][i], y = out->v[1][i];
        int64_t z = out->v[2][i], w = out->v[3][i];
        out->v[MARGIN][i] = x*x - y*y - z*z - w*w;
    }
}

static void compose_tail(size_t i, size_t n, const Input *restrict in,
                         Output *restrict out)
{
    for (; i < n; ++i) {
        int64_t norm = 0;
        for (int j = 0; j < 4; ++j) {
            int row = B + j * 4;
            for (int k = 0; k < 4; ++k) {
                int64_t m = in->v[row][i]     * in->v[A + k][i]
                          + in->v[row + 1][i] * in->v[A + 4 + k][i]
                          + in->v[row + 2][i] * in->v[A + 8 + k][i]
                          + in->v[row + 3][i] * in->v[A + 12 + k][i];
                out->v[PRODUCT + j * 4 + k][i] = m;
                norm += m * m;
            }
        }
        int64_t m00 = out->v[PRODUCT][i];
        out->v[DEFECT][i] = 4 * m00 * m00 - norm;
    }
}

static void cascade(size_t n, const Input *in, Output *out)
{
    cascade_tail(0, n, in, out);
}

static void compose(size_t n, const Input *in, Output *out)
{
    compose_tail(0, n, in, out);
}

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#define AVX2 __attribute__((target("avx2")))
#define AVX512 __attribute__((target("avx512f")))

/* The low dword in each lane is a signed factor, not a truncated result.
 * VPMULDQ widens to 64 bits before any sums or differences. */
AVX2 static inline __m256i load4(const int64_t *p)
{
    return _mm256_loadu_si256((const __m256i_u *)p);
}

AVX2 static inline void store4(int64_t *p, __m256i x)
{
    _mm256_storeu_si256((__m256i_u *)p, x);
}

AVX2 static inline __m256i dot4(const __m256i x[4], const __m256i y[4])
{
    __m256i a = _mm256_mul_epi32(x[0], y[0]);
    __m256i b = _mm256_mul_epi32(x[1], y[1]);
    __m256i c = _mm256_mul_epi32(x[2], y[2]);
    __m256i d = _mm256_mul_epi32(x[3], y[3]);
    return _mm256_add_epi64(_mm256_add_epi64(a, b), _mm256_add_epi64(c, d));
}

AVX2 static void cascade4(size_t n, const Input *restrict in, Output *restrict out)
{
    size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        __m256i s[4], t[4], y[4], row[4];
        for (int j = 0; j < 4; ++j)
            s[j] = load4(&in->v[STOKES + j][i]);
        for (int r = 0; r < 4; ++r) {
            for (int k = 0; k < 4; ++k)
                row[k] = load4(&in->v[A + 4*r + k][i]);
            t[r] = dot4(row, s);
        }
        for (int r = 0; r < 4; ++r) {
            for (int k = 0; k < 4; ++k)
                row[k] = load4(&in->v[B + 4*r + k][i]);
            y[r] = dot4(row, t);
            store4(&out->v[r][i], y[r]);
        }
        __m256i m = _mm256_mul_epi32(y[0], y[0]);
        for (int k = 1; k < 4; ++k)
            m = _mm256_sub_epi64(m, _mm256_mul_epi32(y[k], y[k]));
        store4(&out->v[MARGIN][i], m);
    }
    cascade_tail(i, n, in, out);
}

AVX2 static void compose4(size_t n, const Input *restrict in, Output *restrict out)
{
    size_t i = 0;
    for (; i + 4 <= n; i += 4) {
        __m256i norm = _mm256_setzero_si256();
        for (int r = 0; r < 4; ++r) {
            __m256i row[4], cells[4];
            for (int k = 0; k < 4; ++k)
                row[k] = load4(&in->v[B + 4*r + k][i]);
            for (int c = 0; c < 4; ++c) {
                __m256i column[4];
                for (int k = 0; k < 4; ++k)
                    column[k] = load4(&in->v[A + 4*k + c][i]);
                cells[c] = dot4(row, column);
                store4(&out->v[PRODUCT + 4*r + c][i], cells[c]);
            }
            norm = _mm256_add_epi64(norm, dot4(cells, cells));
        }
        __m256i x = load4(&out->v[PRODUCT][i]);
        __m256i d = _mm256_slli_epi64(_mm256_mul_epi32(x, x), 2);
        store4(&out->v[DEFECT][i], _mm256_sub_epi64(d, norm));
    }
    compose_tail(i, n, in, out);
}

AVX512 static void cascade8(size_t n, const Input *restrict in, Output *restrict out)
{
    size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        __m512i s[4];
        for (int k = 0; k < 4; ++k)
            s[k] = _mm512_loadu_si512(&in->v[STOKES + k][i]);
        for (int stage = A; stage <= B; stage += 16) {
            __m512i y[4] = {0};
            for (int k = 0; k < 4; ++k)
                for (int r = 0; r < 4; ++r) {
                    __m512i a = _mm512_loadu_si512(&in->v[stage + 4*r + k][i]);
                    y[r] = _mm512_add_epi64(y[r], _mm512_mul_epi32(a, s[k]));
                }
            for (int r = 0; r < 4; ++r)
                s[r] = y[r];
        }
        __m512i margin = _mm512_mul_epi32(s[0], s[0]);
        for (int k = 1; k < 4; ++k)
            margin = _mm512_sub_epi64(margin, _mm512_mul_epi32(s[k], s[k]));
        for (int k = 0; k < 4; ++k)
            _mm512_storeu_si512(&out->v[k][i], s[k]);
        _mm512_storeu_si512(&out->v[MARGIN][i], margin);
    }
    cascade_tail(i, n, in, out);
}

AVX512 static void compose8(size_t n, const Input *restrict in, Output *restrict out)
{
    size_t i = 0;
    for (; i + 8 <= n; i += 8) {
        __m512i sums[4] = {0};
        for (int c = 0; c < 4; ++c) {
            __m512i column[4] = {0};
            for (int k = 0; k < 4; ++k) {
                __m512i a = _mm512_loadu_si512(&in->v[A + 4*k + c][i]);
                for (int r = 0; r < 4; ++r) {
                    __m512i b = _mm512_loadu_si512(&in->v[B + 4*r + k][i]);
                    column[r] = _mm512_add_epi64(column[r], _mm512_mul_epi32(a, b));
                }
            }
            for (int r = 0; r < 4; ++r) {
                __m512i x = column[r];
                _mm512_storeu_si512(&out->v[PRODUCT + 4*r + c][i], x);
                sums[r] = _mm512_add_epi64(sums[r], _mm512_mul_epi32(x, x));
            }
        }
        __m512i x = _mm512_loadu_si512(&out->v[PRODUCT][i]);
        __m512i d = _mm512_slli_epi64(_mm512_mul_epi32(x, x), 2);
        for (int r = 0; r < 4; ++r)
            d = _mm512_sub_epi64(d, sums[r]);
        _mm512_storeu_si512(&out->v[DEFECT][i], d);
    }
    compose_tail(i, n, in, out);
}
#endif

size_t dispatch(Engine engines[MAX_ENGINES])
{
    size_t n = 0;
    engines[n++] = (Engine){"scalar", cascade, compose};
#if defined(__x86_64__) || defined(__i386__)
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[n++] = (Engine){"AVX2", cascade4, compose4};
    if (__builtin_cpu_supports("avx512f"))
        engines[n++] = (Engine){"AVX-512F", cascade8, compose8};
#endif
    return n;
}
