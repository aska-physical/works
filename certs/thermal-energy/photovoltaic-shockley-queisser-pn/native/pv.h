#ifndef PV_H
#define PV_H

#include <stddef.h>
#include <stdint.h>

enum { BINS = 16, ROWS = 8191 };
enum { GAP, V, JPH, J0, EXCESS, RS, RSH, VT, VB, JT, JB, INPUTS };
enum { INCIDENT, SUBGAP, HEAT, USEFUL, CURRENT, DEN, POWER,
       LIMIT, SERIES, MISMATCH, INDEPENDENT, GAIN, OUTPUTS };
enum { SPECTRUM, POINT, TANDEM, DOMAINS };

typedef struct {
    int32_t energy[BINS], flux[BINS];
    int32_t x[INPUTS][ROWS];
} Samples;
typedef struct {
    int32_t y[OUTPUTS][ROWS];
} Results;

/* Process the first n validated samples. The caller owns distinct input and
   output buffers, and guarantees n <= ROWS. */
typedef void Kernel(const Samples *, Results *, size_t);
typedef struct {
    const char *name;
    Kernel *domain[DOMAINS];
} Engine;

extern const Engine scalar, avx2, avx512f;

#endif
