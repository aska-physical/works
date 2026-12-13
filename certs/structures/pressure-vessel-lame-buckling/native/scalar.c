#include "kernels.h"

void vessels_scalar(size_t count, size_t pitch,
                    const int32_t *restrict input, int32_t *restrict output)
{
    for (size_t i = 0; i < count; ++i) {
        const int32_t a = input[A * pitch + i], b = input[B * pitch + i];
        const int32_t pi = input[P_IN * pitch + i], po = input[P_OUT * pitch + i];
        const int32_t d = b * b - a * a;
        const int32_t axial = pi * a * a - po * b * b;
        const int32_t inner = (pi - po) * b * b;
        const int32_t outer = (pi - po) * a * a;
        const int32_t tresca = 2 * (inner < 0 ? -inner : inner);
        const int32_t limit = input[V_YIELD * pitch + i] * d;

        output[D * pitch + i] = d;
        output[RADIAL_A * pitch + i] = axial - inner;
        output[HOOP_A * pitch + i] = axial + inner;
        output[RADIAL_B * pitch + i] = axial - outer;
        output[HOOP_B * pitch + i] = axial + outer;
        output[AXIAL * pitch + i] = axial;
        output[TRESCA * pitch + i] = tresca;
        output[TRESCA_MARGIN * pitch + i] = limit - tresca;
        output[MISES_MARGIN_SQ * pitch + i] = limit * limit - 3 * inner * inner;
    }
}

void columns_scalar(size_t count, size_t pitch,
                    const int32_t *restrict input, int32_t *restrict output)
{
    for (size_t i = 0; i < count; ++i) {
        const int32_t m = input[E_DIV_10 * pitch + i];
        const int32_t qx = input[TEN_K * pitch + i] * input[LENGTH_RATIO * pitch + i];
        const int32_t lo = 98696 * m, hi = 98697 * m;
        const int32_t limit = 10 * input[C_YIELD * pitch + i] * qx * qx;

        output[LOWER * pitch + i] = lo;
        output[UPPER * pitch + i] = hi;
        output[LIMIT * pitch + i] = limit;
        output[REGIME * pitch + i] = (lo >= limit) - (hi <= limit);
    }
}
