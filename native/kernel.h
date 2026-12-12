#ifndef CORROSION_KERNEL_H
#define CORROSION_KERNEL_H

#include <stddef.h>
#include <stdint.h>

/* Each column points to count consecutive int32_t elements. The caller checks
   the domain once per batch (see README) and supplies disjoint output storage. */
enum input_column {
    LIMIT, CATHODE, ANODE, MOLAR, VALENCE, DENSITY, E_PP, E_CORR, E_PIT,
    MASS, CAPACITY, UTILISATION, DEMAND, INPUT_COUNT
};

enum output_column {
    CURRENT, AREA, LOSS, CHARGE, DEPTH_DIVISOR, STATE, BUDGET, LOAD, OUTPUT_COUNT
};

enum surface { ACTIVE = 0, PASSIVE = 1, BREAKDOWN = 2 };

typedef struct { int32_t *col[INPUT_COUNT]; } inputs;
typedef struct { int32_t *col[OUTPUT_COUNT]; } outputs;
typedef void kernel(const inputs *x, outputs *y, size_t count);

kernel scalar;
kernel avx2;
kernel avx512f;

#endif
