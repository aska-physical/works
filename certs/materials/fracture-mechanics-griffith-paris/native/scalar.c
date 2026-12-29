#include "kernel.h"

/* Sum of strict comparisons at the ends of a closed interval for pi. */
static uint32_t status(uint32_t q, uint32_t capacity)
{
    return (uint32_t)(333u * q < 106u * capacity)
         + (uint32_t)(355u * q < 113u * capacity);
}

void scalar_tail(const inspections *restrict in, results *restrict out,
                 size_t first, size_t count)
{
    for (size_t i = first; i < count; ++i) {
        const uint32_t s = in->col[S][i];
        const uint32_t d = in->col[D][i];
        const uint32_t a = in->col[A][i];
        const uint32_t ac = in->col[AC][i];
        const uint32_t y = in->col[YIELD][i];
        const uint32_t capacity = in->col[TOUGHNESS2][i];
        const uint32_t q = s * s * a;
        const uint32_t w = s * s * in->col[T][i];
        const uint32_t left = 10u * s * s;
        const uint32_t right = (2u + 4u * in->col[STRAIN][i]) * y * y;

        out->col[K_COEFF][i] = q;
        out->col[CAPACITY][i] = capacity;
        out->col[K_STATUS][i] = status(q, capacity);
        out->col[G_STATUS][i] = status(q, in->col[GRIFFITH][i]);
        out->col[SSY_LEFT][i] = left;
        out->col[SSY_RIGHT][i] = right;
        out->col[LIFE_NUM][i] = (ac - a) * 10000000u;
        out->col[LIFE_DEN][i] = d * d * d * d * a * ac;
        out->col[WALL_COEFF][i] = w;
        out->col[WALL_STATUS][i] = status(w, capacity);
        out->col[SSY_PASS][i] = (uint32_t)(left <= right);
    }
}

void scalar(const inspections *in, results *out, size_t count)
{
    scalar_tail(in, out, 0, count);
}
