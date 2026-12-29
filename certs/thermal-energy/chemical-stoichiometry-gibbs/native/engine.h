#ifndef ENGINE_H
#define ENGINE_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

enum { TERMS = 8, CAPACITY = 1024 };
typedef enum { LEFT, RIGHT, MOIETY, ACTION, KINDS } Kind;

/* L/R: x[0..7] dot x[8..15]. M subtracts x[16..23] from x[8..15].
   J: two groups of four factors, each starting with its scaled rate. */
typedef struct {
    int64_t x[3 * TERMS][CAPACITY];
    int64_t claim[CAPACITY];
    size_t n;
} Batch;

typedef struct {
    int64_t residual[CAPACITY];
    int64_t sign[CAPACITY];
    int64_t forward[CAPACITY];
    int64_t backward[CAPACITY];
} Result;

/* Kernels accept only immutable batches that passed preflight. */
typedef void Kernel(Kind, const Batch *, Result *, bool);
typedef struct {
    const char *name;
    Kernel *run;
} Backend;

bool preflight(Kind kind, const Batch *b, Result *oracle, bool *narrow);
size_t dispatch(Backend available[3]);

#endif
