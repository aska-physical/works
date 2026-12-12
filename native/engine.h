#ifndef BRAVAIS_ENGINE_H
#define BRAVAIS_ENGINE_H

#include <stddef.h>
#include <stdint.h>

/* Columns M..M+8 and U..U+8 are in row-major order. */
enum { H, K, L, M, U = M + 9, INPUTS = U + 9 };
enum { SC, BCC, FCC, DIAMOND, NORM2, DET, EXTINCT, UNIT, OUTPUTS };
enum { H_LIMIT = 1000000, M_LIMIT = 16, U_LIMIT = 1000 };
enum { BLOCK = 1024, STRIDE = BLOCK + 8, MAX_ENGINES = 3 };
typedef struct { int64_t v[INPUTS][STRIDE]; } Inputs;
typedef struct { int64_t v[OUTPUTS][STRIDE]; } Results;

/* Kernels process [start, end) within one block of bounded inputs.
   EXTINCT uses bit j for the zero of intensity j (SC through DIAMOND). */
typedef void Kernel(const Inputs *, Results *, size_t start, size_t end);
enum { BRAGG, METRIC, BASIS, KERNELS };
typedef struct {
    const char *name;
    Kernel *run[KERNELS];
} Engine;

/* In increasing order of preference. The last entry is the runtime default. */
size_t dispatch(Engine engines[MAX_ENGINES]);

#endif
