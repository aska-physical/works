#ifndef STRESS_H
#define STRESS_H

#include <stddef.h>
#include <stdint.h>

enum { XX, YY, ZZ, XY, YZ, ZX, COMPONENTS };
enum { A, B, C, TENSORS };
enum {
    TRACE3, J2_6, J3_27, MISES, TRESCA, AB, AC, GAP, SIGN_AC, SIGN_GAP, FIELDS
};
enum {
    ROWS = 4099, STRIDE = (ROWS + 7) / 8 * 8,
    LIMIT = 32, MAX_YIELD = 128
};

/* Each column starts on a cache line. Full-width reads are valid through
   STRIDE, with zero-initialized storage beyond the last input row. */
typedef struct {
    _Alignas(64) int64_t component[COMPONENTS][STRIDE];
} Tensor;

typedef struct {
    Tensor stress[TENSORS];
    int64_t yield[STRIDE];
} Batch;

typedef struct {
    _Alignas(64) int64_t field[FIELDS][STRIDE];
} Result;

typedef void (*Kernel)(const Batch *, Result *, size_t);
void scalar(const Batch *data, Result *out, size_t count);
void avx2(const Batch *data, Result *out, size_t count);
void avx512f(const Batch *data, Result *out, size_t count);

#endif
