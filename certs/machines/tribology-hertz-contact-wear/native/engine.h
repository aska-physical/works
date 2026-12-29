#ifndef ENGINE_H
#define ENGINE_H

#include <stddef.h>
#include <stdint.h>

/* A non-multiple of both packed widths exercises the scalar remainder. */
enum { ROWS = 8203, STRIDE = 8216, SCALE = 1 << 20, PPM = 1000000 };

enum field {
    FORCE, MODULUS, RADIUS, LENGTH, AREA, HARDNESS, SLIDE, COEFFICIENT,
    CAPACITY, LOAD, NU, DEPTH, ANGLE_LO, ANGLE_HI, INPUTS
};

enum result {
    A3_N, A3_D, P3_N, P3_D, B2_N, B2_D, P2_N, P2_D,
    TAU_LO, TAU_HI, TAU_D, VOLUME_N, VOLUME_D, WEAR_N, WEAR_D,
    BALL_N, BALL_D, ROLLER_N, ROLLER_D, OUTPUTS
};

enum fault {
    CORRECT, SPHERE_RADIUS, SPHERE_PRESSURE, LINE_WIDTH, LINE_PRESSURE,
    POISSON, ANGLE_SWAP, VOLUME, DEPTH_AREA, BALL_POWER, ROLLER_POWER, FAULTS
};

typedef struct { _Alignas(64) uint64_t column[INPUTS][STRIDE]; } inputs;
typedef struct { _Alignas(64) uint64_t column[OUTPUTS][STRIDE]; } results;

typedef void kernel(const inputs *, results *, size_t, size_t, enum fault);
kernel scalar;
kernel avx2;
kernel avx512f;

#endif
