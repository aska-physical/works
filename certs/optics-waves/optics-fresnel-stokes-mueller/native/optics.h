#ifndef OPTICS_H
#define OPTICS_H

#include <stddef.h>
#include <stdint.h>

/* Structure of arrays. Matrix coordinates are row-major, lanes independent.
 * The indices coincide with fields in one line of the verification file. */
enum { CAPACITY = 64, A = 0, B = 16, STOKES = 32, INPUTS = 36 };
enum { MARGIN = 4, PRODUCT = 5, DEFECT = 21, OUTPUTS = 22 };
typedef struct { int64_t v[INPUTS][CAPACITY]; } Input;
typedef struct { int64_t v[OUTPUTS][CAPACITY]; } Output;

typedef void (*Kernel)(size_t, const Input *, Output *);
typedef struct {
    const char *name;
    Kernel cascade;
    Kernel compose;
} Engine;

/* Check before calling either kernel. Buffers must be distinct, n <= CAPACITY. */
int in_range(const Input *in, size_t lane);

/* On return engines[count-1] is the preferred implementation. */
enum { MAX_ENGINES = 3 };
size_t dispatch(Engine engines[MAX_ENGINES]);

#endif
