#ifndef LITHOGRAPHY_ENGINE_H
#define LITHOGRAPHY_ENGINE_H

#include <stddef.h>
#include <stdint.h>

/* One problem per column, one contiguous array per field. The public stream
   reader and the test generator validate the ranges before entering a kernel.
   No input or output alignment beyond that of an int32_t is required. */
enum { CAPACITY = 8208 };
enum {
    MASK,                       /* 9 samples, row-major, scale 4096 */
    DOSE = MASK + 9, THRESHOLD, /* scale 4096 */
    PUPIL,                      /* 5 non-negative samples, at least one nonzero */
    SHIFT = PUPIL + 5,          /* autocorrelation lag 0 to 5 */
    WAVE, NA, MAX_CD, MIN_DOF,  /* lengths in tenths of a nm, NA in hundredths */
    ROW,                        /* 8 adjacency bytes, bit j denotes vertex j */
    COLOURS = ROW + 8,          /* bit i gives the colour of vertex i */
    INPUTS
};
enum { IMAGE, PRINT, OVERLAP, ENERGY, WINDOW, LEGAL, OUTPUTS };

typedef struct { int32_t field[INPUTS][CAPACITY]; } Batch;
typedef struct { int32_t field[OUTPUTS][CAPACITY]; } Results;

/* Disjoint input and output. Write exactly the columns [first, end). */
typedef void Kernel(const Batch *in, Results *out, size_t first, size_t end);
Kernel scalar;
Kernel avx2;
Kernel avx512f;

#endif
