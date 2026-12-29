#ifndef WAVEGUIDE_KERNELS_H
#define WAVEGUIDE_KERNELS_H

#include <stddef.h>
#include <stdint.h>

/*
 * Each column has one int64_t per lane. Only validated columns enter the
 * kernels. K, X, Y are nonnegative and at most INT32_MAX, so even the sum
 * X^2 + Y^2 fits in INT64_MAX. The remaining inputs lie in [1, 10000].
 * Every factor supplied to a widening multiply fits in signed 32 bits,
 * including base * denominator <= 10^8. Its square fits in 64 bits.
 */
enum { CAPACITY = 2048, MAX_COMPONENT = 10000, MAX_ENGINES = 3 };
enum {
    K, X, Y, C, H,
    VP_NUM, VP_DEN, VG_NUM, VG_DEN, TE_NUM, TE_DEN, TM_NUM, TM_DEN,
    INPUTS
};
enum { DELTA, STATE, MODES, VELOCITY, IMPEDANCE, OUTPUTS };

typedef struct { int64_t col[INPUTS][CAPACITY]; } Batch;
typedef struct { int64_t col[OUTPUTS][CAPACITY]; } Result;
typedef void (*Kernel)(const Batch *, Result *, size_t);

typedef struct {
    const char *name;
    Kernel classify;
    Kernel conserve;
} Engine;

/* In increasing order of vector width. The last entry is the default. */
size_t detect_engines(Engine engines[MAX_ENGINES]);

#endif
