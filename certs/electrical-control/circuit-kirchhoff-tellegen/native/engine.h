#ifndef CIRCUIT_ENGINE_H
#define CIRCUIT_ENGINE_H

#include <stddef.h>
#include <stdint.h>

enum { MAX_N = 32, MAX_M = 64, MAX_LANES = 1024, MAX_BATCHES = 128 };
enum { MAX_STATE = 1000000, MAX_WEIGHT = 10000, ENGINE_COUNT = 3 };
#define MAX_INJECTION INT64_C(1000000000000)

/* Each node or edge occupies one row of 'lanes' consecutive int64_t values.
 * A batch owns a single allocation starting at u, including the oracle. */
typedef struct {
    size_t n, m, lanes;
    size_t tail[MAX_M], head[MAX_M];
    int64_t *u, *i, *g, *r, *injection, *oracle;
} Batch;

typedef struct {
    int64_t *divergence, *drop, *tellegen, *power, *residual;
} Result;

typedef struct {
    const char *name;
    void (*run)(const Batch *, Result);
} Engine;

/* List supported engines in increasing vector width, scalar always first. */
size_t dispatch(Engine engines[ENGINE_COUNT]);

#endif
