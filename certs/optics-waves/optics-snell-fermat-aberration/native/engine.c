#include "optics.h"

/*
 * Matrices are stored in (y,n*theta), scaled by the positive denominator
 * on their diagonal. Multiply on the left, then convert back to (y,theta).
 * Bounds for the signed 32 x 32 -> 64 products are in check.c.
 */
static void scalar_cascade(const trains *block, matrices out)
{
    for (int i = 0; i < ROWS; ++i) {
        int64_t a = 1, b = 0, c = 0, d = 1, q = 1;
        for (int j = 0; j < block->count; ++j) {
            const step *s = &block->element[j];
            const int64_t next_a = s->a[i]*a + s->b[i]*c;
            const int64_t next_b = s->a[i]*b + s->b[i]*d;
            c = s->c[i]*a + s->d[i]*c;
            d = s->c[i]*b + s->d[i]*d;
            a = next_a;
            b = next_b;
            q *= s->a[i];
        }
        a *= block->no[i];
        b *= block->ni[i] * block->no[i];
        d *= block->ni[i];
        q *= block->no[i];

        const int64_t y1 = a*block->y1[i] + b*block->t1[i];
        const int64_t y2 = a*block->y2[i] + b*block->t2[i];
        const int64_t t1 = c*block->y1[i] + d*block->t1[i];
        const int64_t t2 = c*block->y2[i] + d*block->t2[i];
        out[A][i] = a;
        out[B][i] = b;
        out[C][i] = c;
        out[D][i] = d;
        out[DEN][i] = q;
        out[DET][i] = a*d - b*c;
        out[WEDGE][i] = y1*t2 - y2*t1;
        out[TRACE][i] = a + d;
        out[IN_BAND][i] = (a+d >= -2*q && a+d <= 2*q);
    }
}

static void scalar_geometry(const rays *block, results out)
{
    for (int i = 0; i < ROWS; ++i) {
        const column *r = block->v;
        int64_t incident = r[TI_N1][i]*r[S1][i], limit = r[TI_N2][i]*r[D1][i];
        out[SNELL][i] = r[N1][i]*r[S1][i]*r[D2][i] - r[N2][i]*r[S2][i]*r[D1][i];
        out[CRITICAL][i] = incident*incident - limit*limit;
        out[TIR][i] = out[CRITICAL][i] > 0;
        out[DOT][i] = r[SIN_I][i]*r[SIN_T][i] - r[COS_I][i]*r[COS_T][i];
        out[REFRACT][i] = r[MEDIUM1][i]*r[SIN_I][i] - r[MEDIUM2][i]*r[SIN_T][i];
        out[RP][i] = r[MEDIUM2][i]*r[COS_I][i] - r[MEDIUM1][i]*r[COS_T][i];
        out[RS][i] = r[MEDIUM1][i]*r[COS_I][i] - r[MEDIUM2][i]*r[COS_T][i];

        /* Reflect (-1,0) using normal (-2f,h), scaled by its squared norm. */
        int64_t f2 = 2*r[FOCAL][i], h = r[HEIGHT][i];
        int64_t norm = f2*f2 + h*h;
        int64_t vx = 2*f2*f2 - norm, vy = -2*f2*h;
        out[VX][i] = vx;
        out[VY][i] = vy;
        out[FOCUS][i] = (f2*f2 - r[POINT][i])*vy + 2*f2*h*vx;
    }
}

#if defined(__x86_64__) && (defined(__GNUC__) || defined(__clang__))
#include <immintrin.h>

#define VECTOR_SUPPORT
#define V __m256i
#define ISA __attribute__((target("avx2")))
#define CASCADE avx2_cascade
#define GEOMETRY avx2_geometry
#define LANES 4
#define LOAD(p) _mm256_loadu_si256((const void *)(p))
#define STORE(p,x) _mm256_storeu_si256((void *)(p), (x))
#define ADD _mm256_add_epi64
#define SUB _mm256_sub_epi64
#define MUL _mm256_mul_epi32
#define ONE _mm256_set1_epi64x(1)
#define ZERO _mm256_setzero_si256()
#define GT(x,y) _mm256_and_si256(_mm256_cmpgt_epi64((x), (y)), ONE)
#include "kernels.inc"

#define V __m512i
#define ISA __attribute__((target("avx512f")))
#define CASCADE avx512f_cascade
#define GEOMETRY avx512f_geometry
#define LANES 8
#define LOAD _mm512_loadu_si512
#define STORE _mm512_storeu_si512
#define ADD _mm512_add_epi64
#define SUB _mm512_sub_epi64
#define MUL _mm512_mul_epi32
#define ONE _mm512_set1_epi64(1)
#define ZERO _mm512_setzero_si512()
#define GT(x,y) _mm512_maskz_mov_epi64(_mm512_cmpgt_epi64_mask((x), (y)), ONE)
#include "kernels.inc"
#endif

int engines(engine available[3])
{
    int count = 0;
    available[count++] = (engine){"scalar", scalar_cascade, scalar_geometry};
#ifdef VECTOR_SUPPORT
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        available[count++] = (engine){"AVX2", avx2_cascade, avx2_geometry};
    if (__builtin_cpu_supports("avx512f"))
        available[count++] = (engine){"AVX-512F", avx512f_cascade, avx512f_geometry};
#endif
    return count;
}
