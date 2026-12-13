#include "kinematics.h"

struct batch {
    size_t n, depth;
    const int64_t *links, *jac, *wrench;
    int64_t *pose, *tau;
};

static int bounded(const int64_t *x, size_t len, int64_t limit)
{
    for (size_t i = 0; i < len; ++i)
        if (x[i] < -limit || x[i] > limit)
            return 0;
    return 1;
}

/* Norms plus a right-handed cross product force orthogonality. */
static int proper(const int64_t *x, size_t n)
{
    for (size_t r = 0; r < 3; ++r) {
        int64_t norm = 0;
        for (size_t c = 0; c < 3; ++c) {
            int64_t v = x[(4*r + c)*n];
            norm += v*v;
        }
        if (norm != 25)
            return 0;
    }
    for (size_t i = 0; i < 3; ++i) {
        size_t j = (i + 1) % 3, k = (i + 2) % 3;
        if (x[j*n] * x[(4+k)*n] - x[k*n] * x[(4+j)*n] != 5 * x[(8+i)*n])
            return 0;
    }
    return 1;
}

static void scalar_tail(const struct batch *b, size_t start)
{
    size_t n = b->n;
    for (size_t s = start; s < n; ++s) {
        int64_t pose[12] = {1,0,0,0, 0,1,0,0, 0,0,1,0};
        if (b->depth)
            for (size_t i = 0; i < 12; ++i)
                pose[i] = b->links[i*n + s];
        for (size_t d = 1; d < b->depth; ++d) {
            const int64_t *x = b->links + 12*d*n + s;
            for (size_t i = 0; i < 12; i += 4) {
                int64_t a = pose[i], u = pose[i+1], v = pose[i+2];
                for (size_t j = 0; j < 4; ++j) {
                    int64_t dot = a*x[j*n] + u*x[(4+j)*n] + v*x[(8+j)*n];
                    pose[i+j] = dot + (j == 3 ? 5*pose[i+3] : 0);
                }
            }
        }
        for (size_t i = 0; i < 12; ++i)
            b->pose[i*n + s] = pose[i];

        for (size_t j = 0; j < 6; ++j) {
            int64_t sum = 0;
            for (size_t i = 0; i < 6; ++i)
                sum += b->jac[(6*i + j)*n + s] * b->wrench[i*n + s];
            b->tau[j*n + s] = sum;
        }
    }
}

static int scalar(const struct batch *b)
{
    if (!bounded(b->links, 12*b->depth*b->n, 5) ||
        !bounded(b->jac, 36*b->n, KIN_COMPONENT_LIMIT) ||
        !bounded(b->wrench, 6*b->n, KIN_COMPONENT_LIMIT))
        return KIN_DOMAIN;
    for (size_t d = 0; d < b->depth; ++d)
        for (size_t s = 0; s < b->n; ++s)
            if (!proper(b->links + 12*d*b->n + s, b->n))
                return KIN_DOMAIN;
    scalar_tail(b, 0);
    return KIN_OK;
}

#if (defined(__x86_64__) || defined(__i386__)) && (defined(__GNUC__) || defined(__clang__))
#define KIN_X86 1
#include <immintrin.h>

#define NAME(f) avx2_##f
#define OP(f) _mm256_##f
#define TARGET __attribute__((target("avx2")))
#define V __m256i
#define SPLAT _mm256_set1_epi64x
#define LOAD(p) _mm256_loadu_si256((const __m256i_u *)(p))
#define STORE(p,x) _mm256_storeu_si256((__m256i_u *)(p), (x))
#define ANY_GT(a,b) _mm256_movemask_epi8(_mm256_cmpgt_epi64((a), (b)))
#define ANY_NE(a,b) (_mm256_movemask_epi8(_mm256_cmpeq_epi64((a), (b))) != -1)
#include "lanes.inc"

#define NAME(f) avx512_##f
#define OP(f) _mm512_##f
#define TARGET __attribute__((target("avx512f")))
#define V __m512i
#define SPLAT _mm512_set1_epi64
#define LOAD(p) _mm512_loadu_si512((p))
#define STORE(p,x) _mm512_storeu_si512((p), (x))
#define ANY_GT(a,b) _mm512_cmpgt_epi64_mask((a), (b))
#define ANY_NE(a,b) _mm512_cmpneq_epi64_mask((a), (b))
#include "lanes.inc"
#endif

int kin_supported(int isa)
{
#ifdef KIN_X86
    if (isa == KIN_AVX512F)
        return __builtin_cpu_supports("avx512f") != 0;
    if (isa == KIN_AVX2)
        return __builtin_cpu_supports("avx2") != 0;
#endif
    return isa == KIN_AUTO || isa == KIN_SCALAR;
}

/* Compare distances so no one-past address can overflow. */
static int overlap(const int64_t *a, size_t na, const int64_t *b, size_t nb)
{
    if (!na || !nb)
        return 0;
    uintptr_t u = (uintptr_t)a, v = (uintptr_t)b;
    return u <= v ? v-u < na*sizeof(*a) : u-v < nb*sizeof(*b);
}

static int touches_input(const struct batch *b, const int64_t *out, size_t len)
{
    return overlap(out, len, b->links, 12*b->n*b->depth) ||
           overlap(out, len, b->jac, 36*b->n) ||
           overlap(out, len, b->wrench, 6*b->n);
}

int kin_run(int isa, size_t n, size_t depth, const int64_t *links,
            const int64_t *jac, const int64_t *wrench,
            int64_t *pose, int64_t *tau)
{
    const struct batch b = {n, depth, links, jac, wrench, pose, tau};
    if (!n || n > KIN_MAX_BATCH || depth > KIN_MAX_DEPTH ||
        (depth && !links) || !jac || !wrench || !pose || !tau ||
        overlap(pose, 12*n, tau, 6*n) ||
        touches_input(&b, pose, 12*n) || touches_input(&b, tau, 6*n))
        return KIN_ARGUMENT;
    if (!kin_supported(isa))
        return KIN_UNSUPPORTED;
#ifdef KIN_X86
    if (isa == KIN_AVX512F || (isa == KIN_AUTO && kin_supported(KIN_AVX512F)))
        return avx512_run(&b);
    if (isa == KIN_AVX2 || (isa == KIN_AUTO && kin_supported(KIN_AVX2)))
        return avx2_run(&b);
#endif
    return scalar(&b);
}
