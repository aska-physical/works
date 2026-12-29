#ifndef KERNEL_H
#define KERNEL_H

#include <stddef.h>
#include <stdint.h>

enum { ROWS = 32771 };
enum field {
    POWER, ETA, SPEED, CONDUCTIVITY, PREHEAT, CRITICAL, RATE_LIMIT,
    TIME_LOW, TIME_HIGH, LASER, SCAN, HATCH, LAYER, WIDTH, DEPTH,
    ENERGY_MIN, ENTHALPY_LIMIT, FIELDS
};

enum flag {
    FAST = 1, SHORT = 2, LONG = 4,
    LOW_ENERGY = 8, NARROW = 16, SHALLOW = 32, KEYHOLE = 64
};

typedef struct {
    uint32_t x[FIELDS][ROWS];
} batch;

/* Reduced rational value n/q of the chosen approximation to pi/5. */
typedef struct {
    uint32_t n, q;
} coefficient;

/* Inputs must meet the bounds in the driver. Write out[begin..end) only.
   The output buffer must not overlap the input columns. */
typedef void kernel(const batch *b, coefficient c, size_t begin, size_t end, uint32_t *out);
kernel scalar, avx2, avx512f;

#endif
