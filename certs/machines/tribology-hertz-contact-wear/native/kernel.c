/* Each lane holds a full unsigned product of two bounded 32-bit operands. */
#include "engine.h"

#if LANES == 1
#define FUNCTION scalar
typedef uint64_t word;
static inline word read_word(const uint64_t *p) { return *p; }
static inline void write_word(uint64_t *p, word x) { *p = x; }
static inline word k(int x) { return (word)x; }
static inline word add(word a, word b) { return a + b; }
static inline word sub(word a, word b) { return a - b; }
static inline word mul(word a, word b) { return a * b; }
#elif LANES == 4
#include <immintrin.h>
#define FUNCTION avx2
typedef __m256i word;
static inline word read_word(const uint64_t *p) { return _mm256_loadu_si256((const void *)p); }
static inline void write_word(uint64_t *p, word x) { _mm256_storeu_si256((void *)p, x); }
static inline word k(int x) { return _mm256_set1_epi64x(x); }
#define add _mm256_add_epi64
#define sub _mm256_sub_epi64
#define mul _mm256_mul_epu32
#elif LANES == 8
#include <immintrin.h>
#define FUNCTION avx512f
typedef __m512i word;
static inline word read_word(const uint64_t *p) { return _mm512_loadu_si512(p); }
static inline void write_word(uint64_t *p, word x) { _mm512_storeu_si512(p, x); }
static inline word k(int x) { return _mm512_set1_epi64(x); }
#define add _mm512_add_epi64
#define sub _mm512_sub_epi64
#define mul _mm512_mul_epu32
#else
#error Unexpected lane count
#endif

static inline word square(word x) { return mul(x, x); }

static inline word tenth_power(word x)
{
    return square(mul(square(square(x)), x));
}

/* The correct path and the deliberately changed equations share all loads,
   scaling factors and stores. Faults change laws, never the reference data. */
static inline void evaluate(const inputs *in, results *out, size_t i, enum fault fault)
{
#define GET(field) read_word(&in->column[field][i])
#define PUT(field, value) write_word(&out->column[field][i], value)
    const word f = GET(FORCE), e = GET(MODULUS), r = GET(RADIUS), l = GET(LENGTH);
    PUT(A3_N, mul(mul(k(fault == SPHERE_RADIUS ? 2 : 3), f), r));
    PUT(A3_D, mul(k(4), e));
    PUT(P3_N, mul(mul(mul(k(6), f), e), fault == SPHERE_PRESSURE ? k(1) : e));
    PUT(P3_D, square(r));
    PUT(B2_N, mul(mul(k(fault == LINE_WIDTH ? 2 : 4), f), r));
    PUT(B2_D, mul(l, e));
    PUT(P2_N, mul(f, e));
    PUT(P2_D, fault == LINE_PRESSURE ? r : mul(l, r));

    /* t = z/50. The sign of the arctangent coefficient preserves the bounds. */
    const word z = GET(DEPTH), s = add(k(2500), square(z));
    const word nu = fault == POISSON ? k(100) : add(k(100), GET(NU));
    const word factor = mul(add(s, s), nu);
    const word angle_scale = k(50 * SCALE);
    const word base = mul(k(3 * 2500 * 100), angle_scale);
    const word low = mul(z, GET(ANGLE_LO)), high = mul(z, GET(ANGLE_HI));
    const word term = fault == ANGLE_SWAP ? sub(angle_scale, high) : sub(angle_scale, low);
    PUT(TAU_LO, sub(base, mul(factor, term)));
    PUT(TAU_HI, sub(base, mul(factor, sub(angle_scale, high))));
    PUT(TAU_D, mul(mul(k(4 * 100 * 50), s), k(SCALE)));

    const word kw = mul(GET(COEFFICIENT), f), h = GET(HARDNESS);
    const word volume = mul(kw, GET(SLIDE));
    PUT(VOLUME_N, fault == VOLUME ? kw : volume);
    PUT(VOLUME_D, mul(k(PPM), h));
    PUT(WEAR_N, volume);
    PUT(WEAR_D, mul(k(PPM), fault == DEPTH_AREA ? h : mul(h, GET(AREA))));

    const word c = GET(CAPACITY), p = GET(LOAD);
    PUT(BALL_N, mul(square(c), c));
    PUT(BALL_D, fault == BALL_POWER ? square(p) : mul(square(p), p));
    PUT(ROLLER_N, fault == ROLLER_POWER ? square(square(square(c))) : tenth_power(c));
    PUT(ROLLER_D, tenth_power(p));
#undef GET
#undef PUT
}

void FUNCTION(const inputs *in, results *out, size_t start, size_t end, enum fault fault)
{
    size_t i = start;
    if (fault == CORRECT) {
        for (; i + LANES <= end; i += LANES)
            evaluate(in, out, i, CORRECT);
    } else {
        for (; i + LANES <= end; i += LANES)
            evaluate(in, out, i, fault);
    }
#if LANES != 1
    if (i < end)
        scalar(in, out, i, end, fault);
#endif
}
