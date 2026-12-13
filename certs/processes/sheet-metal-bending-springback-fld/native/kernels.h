#ifndef SHEET_BENDING_KERNELS_H
#define SHEET_BENDING_KERNELS_H

#include <stddef.h>
#include <stdint.h>

/* The caller checks the integer ranges before dispatch. */
enum input_column {
    IN_RADIUS,     /* 1..64 */
    IN_THICKNESS,  /* 1..16 in the same length unit */
    IN_ANGLE,      /* 1..16 in eighths of a radian */
    IN_REDUCTION,  /* 1..63 in sixty-fourths */
    IN_YIELD,      /* 1..16 in sixty-fourths of the effective modulus */
    IN_HARDENING,  /* 1..255 in units of 1/256 */
    IN_MAJOR,      /* 1..512 in units of 1/256 */
    IN_BETA,       /* -15..16 in sixteenths */
    /* Independent Hill comparison in units of 2^-32. */
    IN_X,          /* major strain, 1550000000..1650000000 */
    IN_Y,          /* minor strain, -550000000..-530000000 */
    IN_H,          /* hardening exponent, 1050000000..1100000000 */
    INPUTS
};

/* Unreduced pairs preserve the same integer representation across kernels. */
enum output_column {
    K_NUM, K_DEN,                     /* neutral-axis fraction */
    BA_NUM, BA_DEN,                   /* bend allowance */
    OUTER_NUM, INNER_NUM, STRAIN_DEN, /* signed fibre strains, common divisor */
    MIN_NUM, MIN_DEN,                 /* critical radius / thickness */
    SPRING_NUM, SPRING_DEN,           /* retained curvature fraction */
    LIMIT_NUM, LIMIT_DEN,             /* major strain limit in units of 1/256 */
    CRACK, SPLIT,                     /* strict violations, each 0 or 1 */
    EXACT_SPLIT, ROUNDED_SPLIT,       /* integer and binary32 Hill tests */
    OUTPUTS
};

/* Each column has count elements. Outputs are disjoint from all other
   columns. No alignment beyond that required by int32_t is needed.
   The binary32 comparison assumes the default nearest-even rounding. */
void scalar(const int32_t *const in[], int32_t *const out[], size_t count);
void avx2(const int32_t *const in[], int32_t *const out[], size_t count);
void avx512(const int32_t *const in[], int32_t *const out[], size_t count);

#endif
