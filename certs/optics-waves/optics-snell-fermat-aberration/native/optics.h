#ifndef OPTICS_H
#define OPTICS_H

#include <stdint.h>

enum { ROWS = 256, DEPTH = 12, BLOCKS = 12 };
typedef int64_t column[ROWS];

typedef struct {
    column a, b, c, d;
} step;

typedef struct {
    step element[DEPTH];
    column ni, no, y1, t1, y2, t2;
    int count;
} trains;

enum { A, B, C, D, DEN, DET, WEDGE, TRACE, IN_BAND, MATRIX_FIELDS };
typedef column matrices[MATRIX_FIELDS];

enum {
    S1, D1, S2, D2, N1, N2, TI_N1, TI_N2,
    SIN_I, COS_I, SIN_T, COS_T, MEDIUM1, MEDIUM2,
    FOCAL, HEIGHT, POINT, INPUT_FIELDS
};
typedef struct {
    column v[INPUT_FIELDS];
} rays;

enum {
    SNELL, CRITICAL, TIR, DOT, REFRACT, RP, RS, FOCUS, VX, VY, RAY_FIELDS
};
typedef column results[RAY_FIELDS];

typedef struct {
    const char *name;
    void (*cascade)(const trains *, matrices);
    void (*geometry)(const rays *, results);
} engine;

/* Returns available engines ordered by increasing vector width. */
int engines(engine available[3]);

#endif
