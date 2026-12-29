#include "filters.h"

/* Preconditions enforced at the input boundary. With b = 512, c = 8,
   u = b + 4 b², absolute bounds including all partial sums are
     |M| <= u,   |MP| <= 4 b u,   |J| <= 16 b (u² + b²),
     |AP| <= 4 c b,    |prediction| <= 16 c² b + b,
     |innovation| <= (1 + 4 b) 2^40,
     |HA^t| <= b (4c)^3,    |Gramian| <= 16 (b (4c)^3)^2.
   All fit signed 64 bits. MP and x need wide multiplicands. */
static inline void scalar_lane(int n, const Inputs *in, Outputs *out, int lane)
{
    const int s = n * n;
    int64_t m[SQUARE], c[SQUARE];
    for (int i = 0; i < n; ++i) {
        int64_t v = in->z[i][lane];
        for (int j = 0; j < n; ++j) {
            const int ij = i * n + j;
            c[ij] = in->h[ij][lane];
            v -= c[ij] * in->x[j][lane];
            m[ij] = i == j ? in->d[lane] : 0;
            for (int t = 0; t < n; ++t)
                m[ij] -= in->k[i*n+t][lane] * in->h[t*n+j][lane];
        }
        out->word[2*s+i][lane] = v;
    }

    for (int i = 0; i < n; ++i) {
        int64_t mp[DIM] = {0}, kr[DIM] = {0}, ap[DIM] = {0};
        for (int t = 0; t < n; ++t) {
            for (int j = 0; j < n; ++j) {
                mp[j] += m[i*n+t] * in->p[t*n+j][lane];
                kr[j] += in->k[i*n+t][lane] * in->r[t*n+j][lane];
                ap[j] += in->a[i*n+t][lane] * in->p[t*n+j][lane];
            }
        }
        for (int j = 0; j < n; ++j) {
            const int ij = i * n + j;
            int64_t joseph = 0, prediction = in->q[ij][lane];
            for (int t = 0; t < n; ++t) {
                joseph += mp[t] * m[j*n+t] + kr[t] * in->k[j*n+t][lane];
                prediction += ap[t] * in->a[j*n+t][lane];
            }
            out->word[ij][lane] = joseph;
            out->word[s+ij][lane] = prediction;
            out->word[2*s+n+ij][lane] = 0;
        }
    }

    /* Accumulate outer products of rows of C = H A^t, then advance C. */
    for (int t = 0; t < n; ++t) {
        for (int r = 0; r < n; ++r) {
            int64_t next[DIM] = {0};
            for (int i = 0; i < n; ++i) {
                const int64_t h = c[r*n+i];
                for (int j = 0; j < n; ++j) {
                    out->word[2*s+n+i*n+j][lane] += h * c[r*n+j];
                    if (t + 1 < n)
                        next[j] += h * in->a[i*n+j][lane];
                }
            }
            if (t + 1 < n)
                for (int i = 0; i < n; ++i)
                    c[r*n+i] = next[i];
        }
    }
}

static void scalar(int n, const Inputs *in, Outputs *out)
{
    for (int lane = 0; lane < LANES; ++lane) {
        if (n == 2)
            scalar_lane(2, in, out, lane);
        else
            scalar_lane(4, in, out, lane);
    }
}

#if (defined(__x86_64__) || defined(__i386__)) && defined(__GNUC__)
#include <immintrin.h>
#define HAVE_DISPATCH

#define ISA __attribute__((target("avx2")))
#define V __m256i
#define NAME(f) avx2_##f
#define OP(f) _mm256_##f
#define ZERO _mm256_setzero_si256()
#define LOAD(p) _mm256_loadu_si256((const __m256i *)(const void *)(p))
#define STORE(p, x) _mm256_storeu_si256((__m256i *)(void *)(p), (x))
#include "simd.h"

#define ISA __attribute__((target("avx512f")))
#define V __m512i
#define NAME(f) avx512f_##f
#define OP(f) _mm512_##f
#define ZERO _mm512_setzero_si512()
#define LOAD(p) _mm512_loadu_si512(p)
#define STORE(p, x) _mm512_storeu_si512((p), (x))
#include "simd.h"
#endif

size_t dispatch(Engine engines[MAX_ENGINES])
{
    size_t count = 0;
    engines[count++] = (Engine){"scalar", scalar};
#ifdef HAVE_DISPATCH
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[count++] = (Engine){"avx2", avx2_run};
    if (__builtin_cpu_supports("avx512f"))
        engines[count++] = (Engine){"avx512f", avx512f_run};
#endif
    return count;
}
