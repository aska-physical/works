/* SPDX-License-Identifier: Apache-2.0 */
#ifndef CHATTER_H
#define CHATTER_H

#include <stddef.h>
#include <stdint.h>

/* Each block holds sixteen independent samples. The caller checks the
   domain before dispatch and pads a partial block with valid samples. */
enum { LANES = 16 };
typedef struct {
    int32_t u[LANES], v[LANES], p[LANES];
} Samples;

enum { REAL, IMAG, DENOM, FLOOR_SIGN, LOBE_SIGN, FIELDS };
typedef struct {
    int32_t value[FIELDS][LANES];
} Results;

/* r=u/128, damping=v/128, normalised cutting gain m*Ks*b/k=p/32768.
   Exclude the pole. See README.md for bounds on every intermediate. */
static inline int valid_sample(int32_t u, int32_t v, int32_t p)
{
    return u >= 1 && u <= 224 && v >= 0 && v <= 32 && p >= 0 && p <= 32768
        && !(u == 128 && v == 0);
}

/* k*G = 16384 * (REAL + i*IMAG) / DENOM.
   For each signed depth margin +1 means strictly below its threshold. */
typedef void Kernel(size_t blocks, const Samples *restrict in, Results *restrict out);
Kernel scalar, avx2, avx512f;

#endif
