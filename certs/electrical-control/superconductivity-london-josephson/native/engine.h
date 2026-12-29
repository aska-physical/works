#ifndef ENGINE_H
#define ENGINE_H

#include <stddef.h>
#include <stdint.h>

enum { CAPACITY = 4096, INPUTS = 7, MAX_OUTPUTS = 6 };
enum { LEFT, CENTER, RIGHT, ALPHA_N, ALPHA_D, K2_N, K2_D };
enum { P, Q, S, T, IC1, IC2, IB };
enum { RESIDUAL, GL_CLASS, L_OUTPUTS };
enum { DC_N, DC_D, SQ_N, SQ_D, PEAK2_N, BIAS_CLASS, J_OUTPUTS };

typedef struct { int64_t x[INPUTS][CAPACITY + 64]; } Batch;
typedef struct { int64_t y[MAX_OUTPUTS][CAPACITY + 64]; } Results;
typedef void (*Kernel)(const Batch *, Results *, size_t);

typedef struct {
    const char *name;
    Kernel london;
    Kernel josephson;
} Engine;

/* Call kernels only on validated rows. See README.md for the arithmetic bounds. */
size_t discover(Engine engines[3]);

#endif
