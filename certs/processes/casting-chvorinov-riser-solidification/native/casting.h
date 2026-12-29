#ifndef CASTING_H
#define CASTING_H

#include <stddef.h>
#include <stdint.h>

enum {
    VC, AC, VR, AR, ETA, BETA, V1, A1, VN, AN, D, H, SIDE, ENDS,
    B, TIME, LENGTH, WIDTH, THICK, FIELDS
};

typedef void kernel(const int32_t *const in[], uint32_t *out, size_t n);

kernel scalar, avx2, avx512f;

#endif
