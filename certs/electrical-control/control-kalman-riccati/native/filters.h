#ifndef FILTERS_H
#define FILTERS_H

#include <stddef.h>
#include <stdint.h>

/* Each lane is a different filter. Only the first n² entries of a matrix
   or first n entries of a vector are active, in row-major order. */
enum { LANES = 8, DIM = 4, SQUARE = DIM * DIM, MAX_ENGINES = 3 };

typedef int64_t Packet[LANES];

typedef struct {
    Packet d;
    Packet p[SQUARE], h[SQUARE], k[SQUARE], r[SQUARE], a[SQUARE], q[SQUARE];
    Packet x[DIM], z[DIM];
} Inputs;

/* Joseph numerator, prediction, innovation, Gramian, packed in this order. */
typedef struct {
    Packet word[3 * SQUARE + DIM];
} Outputs;

typedef void (*Kernel)(int n, const Inputs *in, Outputs *out);

typedef struct {
    const char *name;
    Kernel run;
} Engine;

/* Returns all available engines, with the default at index count - 1. */
size_t dispatch(Engine engines[MAX_ENGINES]);

#endif
