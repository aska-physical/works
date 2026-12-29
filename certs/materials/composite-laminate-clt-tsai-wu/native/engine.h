#ifndef LAMINATE_ENGINE_H
#define LAMINATE_ENGINE_H

#include <stdint.h>

enum { WIDTH = 16, PLIES = 4, FACES = 2 * PLIES };
#define INDEX_LIMIT INT64_C(11250000000)

/* Each column is a separate laminate. Rows are contiguous across schedules.
   The caller guarantees the input bounds in README.md, checked by the driver. */
typedef struct {
    int32_t cos2[PLIES][WIDTH], cossin[PLIES][WIDTH], half_ticks[PLIES][WIDTH];
    int32_t strain[3][WIDTH], curvature[3][WIDTH], thermal[WIDTH];
} Schedules;

typedef struct {
    int32_t abd[3][6][WIDTH];       /* A, B, D in order 11, 12, 16, 22, 26, 66 */
    int32_t stress[FACES][3][WIDTH]; /* local 1, 2, 12 at bottom then top */
    /* Widening products separate even and odd columns. */
    int64_t index[FACES][2][WIDTH / 2], exceeds[FACES][2][WIDTH / 2];
} Results;

typedef void Kernel(const Schedules *in, Results *out);
Kernel scalar, avx2, avx512f;

#endif
