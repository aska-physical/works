#include <immintrin.h>
#include "engine.h"

/* These operations require only AVX-512F in the sixteen-lane build. */
#if defined(__AVX512F__)
#define KERNEL avx512f
typedef __m512i Vec;
typedef __mmask16 Mask;
#define broadcast _mm512_set1_epi32
#define load _mm512_loadu_si512
#define store _mm512_storeu_si512
#define mul _mm512_mullo_epi32
#define sub _mm512_sub_epi32
#define minimum _mm512_min_epi32
#define bit_and _mm512_and_si512
#define greater _mm512_cmpgt_epi32_mask
#define select_lanes _mm512_mask_blend_epi32
#elif defined(__AVX2__)
#define KERNEL avx2
typedef __m256i Vec;
typedef __m256i Mask;
#define broadcast _mm256_set1_epi32
#define mul _mm256_mullo_epi32
#define sub _mm256_sub_epi32
#define minimum _mm256_min_epi32
#define bit_and _mm256_and_si256
#define greater _mm256_cmpgt_epi32

static Vec load(const void *p)
{
    return _mm256_loadu_si256(p);
}

static void store(void *p, Vec v)
{
    _mm256_storeu_si256(p, v);
}

static Vec select_lanes(Mask mask, Vec no, Vec yes)
{
    return _mm256_blendv_epi8(no, yes, mask);
}
#else
#error "Select AVX2 or AVX-512F"
#endif

static Vec sign_of(Vec lhs, Vec rhs)
{
#if defined(__AVX512F__)
    const Vec positive = select_lanes(greater(lhs, rhs), broadcast(0), broadcast(1));
    return select_lanes(greater(rhs, lhs), positive, broadcast(-1));
#else
    /* An AVX2 comparison produces -1 for a true lane. */
    return sub(greater(rhs, lhs), greater(lhs, rhs));
#endif
}

static Vec power(Vec a, Mask odd, Mask high)
{
    const Vec square = mul(a, a);
    const Vec factor = select_lanes(odd, square, a);
    return select_lanes(high, factor, mul(square, factor));
}

static Vec cube(Vec x)
{
    return mul(mul(x, x), x);
}

static Vec rate_power(Vec a, Vec d)
{
    /* Even discarded products are at most 12^5. Apply rate scales later. */
    const Vec p = minimum(d, broadcast(4));
    const Mask odd = greater(bit_and(p, broadcast(1)), broadcast(0));
    const Vec value = power(a, odd, greater(p, broadcast(2)));
    return select_lanes(greater(d, broadcast(4)), value, mul(value, a));
}

void KERNEL(const Schedules *s, Results *out, size_t begin, size_t end)
{
    const size_t lanes = sizeof(Vec) / sizeof(int32_t);
    size_t i = begin;
    for (; i + lanes <= end; i += lanes) {
        const Vec p = load(&s->col[EXPONENT][i]);
        const Mask odd = greater(bit_and(p, broadcast(1)), broadcast(0));
        const Mask high = greater(p, broadcast(2));
        store(&out->col[NUMERATOR][i], power(load(&s->col[A2][i]), odd, high));
        store(&out->col[DENOMINATOR][i], power(load(&s->col[A1][i]), odd, high));

        const Vec surface = mul(load(&s->col[SURFACE_K][i]), load(&s->col[RADIUS][i]));
        const Vec boundary = mul(load(&s->col[BOUNDARY_K][i]), load(&s->col[NECK][i]));
        store(&out->col[CROSSOVER][i],
              sign_of(mul(broadcast(6), surface), mul(broadcast(7), boundary)));

        const Vec mass = mul(load(&s->col[DENSITY][i]), cube(load(&s->col[LENGTH][i])));
        const Vec green_mass = mul(load(&s->col[GREEN_DENSITY][i]),
                                   cube(load(&s->col[GREEN_LENGTH][i])));
        store(&out->col[MASS][i], sign_of(mass, green_mass));

        const Vec r = load(&s->col[PORE][i]);
        const Vec capillary = mul(load(&s->col[GAMMA][i]), mul(r, r));
        const Vec gas = mul(load(&s->col[PRESSURE][i]), cube(load(&s->col[INITIAL_PORE][i])));
        store(&out->col[BALANCE][i], sign_of(mul(broadcast(2), capillary), gas));

        const Vec d = sub(load(&s->col[N_HIGH][i]), load(&s->col[N_LOW][i]));
        const Vec lhs = mul(load(&s->col[C_HIGH][i]), rate_power(load(&s->col[V][i]), d));
        const Vec rhs = mul(load(&s->col[C_LOW][i]), rate_power(load(&s->col[U][i]), d));
        store(&out->col[PAIR][i], sign_of(lhs, rhs));
    }
    if (i < end)
        scalar(s, out, i, end);
}
