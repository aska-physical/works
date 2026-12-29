#include "kernels.h"
#include <float.h>

_Static_assert(FLT_RADIX == 2 && FLT_MANT_DIG == 24 &&
               FLT_MIN_EXP == -125 && FLT_MAX_EXP == 128,
               "The Hill rounding witness requires binary32");

void scalar(const int32_t *const in[], int32_t *const out[], size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        const int32_t r = in[IN_RADIUS][i];
        const int32_t t = in[IN_THICKNESS][i];
        const int32_t p = 2 * r + t;
        const int32_t d = 4 * (r + t);
        const int32_t h = d * r + p * t;
        out[K_NUM][i] = p;
        out[K_DEN][i] = d;
        out[BA_NUM][i] = in[IN_ANGLE][i] * h;
        out[BA_DEN][i] = 8 * d;
        out[OUTER_NUM][i] = (d - p) * t;
        out[INNER_NUM][i] = -p * t;
        out[STRAIN_DEN][i] = h;

        const int32_t reduction = in[IN_REDUCTION][i];
        out[MIN_NUM][i] = 32 - reduction;
        out[MIN_DEN][i] = reduction;
        out[CRACK][i] = reduction * (r + t) < 32 * t;

        /* The positive part excludes the elastic regime before cubing.
           Both (v - 2u)^2 (v + u) on 0 <= 2u <= v and v^3 fit in 2^30. */
        const int32_t u = r * in[IN_YIELD][i];
        const int32_t v = 64 * t;
        const int32_t residual = v > 2 * u ? v - 2 * u : 0;
        out[SPRING_NUM][i] = residual * residual * (v + u);
        out[SPRING_DEN][i] = v * v * v;

        const int32_t b = in[IN_BETA][i];
        const int32_t n = in[IN_HARDENING][i];
        int32_t num, den;
        if (b > 0) {
            num = n * 32 * (256 + 16 * b + b * b);
            den = (16 + b) * (512 - 16 * b + 2 * b * b);
        } else {
            num = 16 * n;
            den = 16 + b;
        }
        out[LIMIT_NUM][i] = num;
        out[LIMIT_DEN][i] = den;
        out[SPLIT][i] = in[IN_MAJOR][i] * den > num;

        /* The common 2^-32 scale preserves every normal rounding step. */
        const int32_t x = in[IN_X][i];
        const int32_t y = in[IN_Y][i];
        const int32_t limit = in[IN_H][i];
        const float rounded = (float)((float)x + (float)y);
        out[EXACT_SPLIT][i] = x + y > limit;
        out[ROUNDED_SPLIT][i] = rounded > (float)limit;
    }
}
