#include "kernel.h"

void scalar(const inputs *x, outputs *y, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        const int32_t current = x->col[LIMIT][i] * x->col[CATHODE][i];
        const int32_t area = x->col[ANODE][i];
        const int32_t n = x->col[VALENCE][i];
        const int32_t e = x->col[E_CORR][i];

        y->col[CURRENT][i] = current;
        y->col[AREA][i] = area;
        y->col[LOSS][i] = current * x->col[MOLAR][i];
        y->col[CHARGE][i] = n;
        y->col[DEPTH_DIVISOR][i] = area * n * x->col[DENSITY][i];

        y->col[STATE][i] = e >= x->col[E_PIT][i] ? BREAKDOWN :
                           e > x->col[E_PP][i] ? PASSIVE : ACTIVE;

        y->col[BUDGET][i] = x->col[MASS][i] * x->col[CAPACITY][i] *
                            x->col[UTILISATION][i];
        y->col[LOAD][i] = x->col[DEMAND][i];
    }
}
