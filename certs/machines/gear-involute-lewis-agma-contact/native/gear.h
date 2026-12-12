#ifndef GEAR_H
#define GEAR_H

#include <stddef.h>
#include <stdint.h>

/* Column order on disk. Each column has stride signed 32-bit words. */
enum field {
    P, Q, M, C2, B1, B2, A, B, OS, OC, OD, V1, V2, T1, T2, X,
    W, WIDTH, Y, J, K, ALLOW, E, H, FORM,
    SUN, RING, PLANET, NP, WS, WR, WC, TS, TR, TC, FIELDS
};

typedef void (*kernel)(const int32_t *, size_t, uint32_t *, size_t);
int valid_table(const int32_t *input, size_t stride, size_t n);
void scalar(const int32_t *, size_t, uint32_t *, size_t);
void avx2(const int32_t *, size_t, uint32_t *, size_t);
void avx512(const int32_t *, size_t, uint32_t *, size_t);

#endif
