#ifndef THERMOELECTRIC_ENGINE_H
#define THERMOELECTRIC_ENGINE_H

#include <stddef.h>
#include <stdint.h>

/* Columns of 32-bit words. See README.md for the required input bounds. */
enum input { S, R, K, TC, DT, I, P, Q, A, B, C, D, X, Y, INPUTS };
enum output {
    QC, WORK, BEST_COP_N, BEST_COP_D,
    POWER_N, POWER_D, MATCHED_ETA_N, MATCHED_ETA_D,
    BEST_ETA_N, BEST_ETA_D, SQUARE_GAP,
    KR_N, KR_D, OPTIMUM, EXCESS, OUTPUTS
};

enum { CAPACITY = 8207 };
typedef struct { int32_t col[INPUTS][CAPACITY]; } inputs;
typedef struct { int32_t col[OUTPUTS][CAPACITY]; } outputs;

/* Compute the half-open row interval [first, end). */
typedef void kernel(const inputs *in, outputs *out, size_t first, size_t end);
kernel scalar, avx2, avx512f;

typedef struct {
    const char *fault;
    kernel *run;
    enum output affected;
} mutation;
extern const mutation scalar_mutants[], avx2_mutants[], avx512f_mutants[];

#endif
