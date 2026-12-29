/* SPDX-License-Identifier: Apache-2.0 */
#include "chatter.h"

static int32_t sign(int32_t x)
{
    return (x > 0) - (x < 0);
}

void scalar(size_t blocks, const Samples *restrict in, Results *restrict out)
{
    for (size_t i = 0; i < blocks; ++i) {
        for (size_t j = 0; j < LANES; ++j) {
            const int32_t u = in[i].u[j], v = in[i].v[j], p = in[i].p[j];
            const int32_t a = 16384 - u * u;
            const int32_t h = 2 * u * v;
            const int32_t d = a * a + h * h;
            const int32_t floor = 4 * v * (128 + v);
            out[i].value[REAL][j] = a;
            out[i].value[IMAG][j] = -h;
            out[i].value[DENOM][j] = d;
            out[i].value[FLOOR_SIGN][j] = sign(floor - p);
            out[i].value[LOBE_SIGN][j] = sign(d + p * a);
        }
    }
}
