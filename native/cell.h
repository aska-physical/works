#ifndef CELL_H
#define CELL_H

#include <stddef.h>
#include <stdint.h>

/* A spare cache line staggers adjacent columns and gives tail tests a guard. */
enum { MAX_ROWS = 65536, STRIDE = MAX_ROWS + 16 };
enum {
    P_NUM, Q_DEN, J0, NEG_CAP, POS_CAP, U_EQ, AMPS, ANODE_R, ETA,
    LENGTH, INITIAL, RATE, TIME, CELL_R, COOLING, INPUTS
};
enum { BV_NUM, BV_DEN, BALANCE, PLATING, GROWTH, THERMAL, FLAGS, OUTPUTS };

typedef struct { int32_t x[INPUTS][STRIDE]; } Inputs;
typedef struct { int32_t y[OUTPUTS][STRIDE]; } Outputs;

typedef void Kernel(const Inputs *in, Outputs *out, size_t first, size_t end);
Kernel scalar, avx2, avx512;

#endif
