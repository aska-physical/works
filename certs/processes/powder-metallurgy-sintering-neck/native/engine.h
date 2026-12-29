#ifndef SINTERING_ENGINE_H
#define SINTERING_ENGINE_H

#include <stddef.h>
#include <stdint.h>

/* Each column holds one quantity, with a common unit across a comparison.
 * The kernel contract is the bounded domain checked in check.c. */
enum {
    A2, A1, EXPONENT, SURFACE_K, BOUNDARY_K, NECK, RADIUS,
    DENSITY, GREEN_DENSITY, LENGTH, GREEN_LENGTH,
    PORE, INITIAL_PORE, PRESSURE, GAMMA,
    N_HIGH, N_LOW, C_HIGH, C_LOW, U, V, INPUTS
};
enum { NUMERATOR, DENOMINATOR, CROSSOVER, MASS, BALANCE, PAIR, OUTPUTS };
enum { MAX_ROWS = 65536 };

typedef struct { int32_t col[INPUTS][MAX_ROWS]; } Schedules;
typedef struct { int32_t col[OUTPUTS][MAX_ROWS]; } Results;

/* Write only rows [begin, end). The time ratio is deliberately unreduced. */
typedef void Kernel(const Schedules *, Results *, size_t begin, size_t end);
Kernel scalar;
Kernel avx2;
Kernel avx512f;

#endif
