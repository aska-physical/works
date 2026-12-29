#ifndef BRAYTON_KERNELS_H
#define BRAYTON_KERNELS_H

#include <immintrin.h>
#include <stddef.h>
#include <stdint.h>

/* Each column has n elements. All input and output storage is disjoint.
   x and y are 64 times the temperature ratios. a and b are 64 times
   the compressor and turbine isentropic efficiencies. */
enum { SCALE = 64 };
enum input_field { X, Y, A, B, INPUTS };
enum output_field {
    WORK_NUM, WORK_DEN, EFF_NUM, EFF_DEN, BWR_NUM, BWR_DEN,
    WORK_SIGN, REGEN_SIGN, OUTPUTS
};
typedef struct { int32_t *col[INPUTS]; } Map;
typedef struct { int32_t *col[OUTPUTS]; } Results;

static inline int in_domain(int32_t x, int32_t y, int32_t a, int32_t b)
{
    return x > SCALE && x <= 8 * SCALE && y > SCALE && y <= 8 * SCALE &&
           a >= 1 && a <= SCALE && b >= 1 && b <= SCALE;
}

/* Require in_domain for every row. Both a*b*y and x*SCALE^2 are in
   [0, 2^21]. Work, heat and the turbine term are bounded in magnitude by
   448*2^21. Even their difference is below 2^31. Each bound holds for
   the injected faults too, including twice the supply margin plus one. */
enum fault {
    SOUND,
    LOSSLESS_TURBINE, REVERSE_WORK, OMIT_COMPRESSOR_FACTOR, IDEAL_HEAT,
    INVERT_BWR, NEUTRAL_AS_PROFIT, REVERSE_TRANSFER, IDEAL_CROSSOVER,
    FAULT_LIMIT
};

/* Instantiate the same integer algebra for one, eight and sixteen lanes.
   Only the test entry points accept a fault selector. */
static inline int32_t sign_one(int32_t x)
{
    return (x > 0) - (x < 0);
}

#define RUN scalar
#define TEST test_scalar
#define LOOP loop_scalar
#define ATTR
#define WIDTH 1
#define LANE int32_t
#define SPLAT(x) (x)
#define LOAD(p) (*(p))
#define STORE(p, v) (*(p) = (v))
#define ADD(x, y) ((x) + (y))
#define SUB(x, y) ((x) - (y))
#define MUL(x, y) ((x) * (y))
#define SIGN sign_one
#include "compute.inc"

#define RUN avx2
#define TEST test_avx2
#define LOOP loop_avx2
#define ATTR __attribute__((target("avx2")))
#define WIDTH 8
#define LANE __m256i
#define SPLAT _mm256_set1_epi32
#define LOAD(p) _mm256_loadu_si256((const __m256i_u *)(p))
#define STORE(p, v) _mm256_storeu_si256((__m256i_u *)(p), (v))
#define ADD _mm256_add_epi32
#define SUB _mm256_sub_epi32
#define MUL _mm256_mullo_epi32
#define SIGN(x) _mm256_sign_epi32(SPLAT(1), (x))
#include "compute.inc"

#define RUN avx512f
#define TEST test_avx512f
#define LOOP loop_avx512f
#define ATTR __attribute__((target("avx512f")))
#define WIDTH 16
#define LANE __m512i
#define SPLAT _mm512_set1_epi32
#define LOAD _mm512_loadu_si512
#define STORE _mm512_storeu_si512
#define ADD _mm512_add_epi32
#define SUB _mm512_sub_epi32
#define MUL _mm512_mullo_epi32
#define SIGN(x) _mm512_min_epi32(SPLAT(1), _mm512_max_epi32(SPLAT(-1), (x)))
#include "compute.inc"

#endif
