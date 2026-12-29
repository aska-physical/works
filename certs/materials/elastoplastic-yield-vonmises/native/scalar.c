#include "stress.h"

static int64_t trace(const Tensor *t, size_t i)
{
    return t->component[XX][i] + t->component[YY][i] + t->component[ZZ][i];
}

/* 3 dev(a):dev(b) = 3 a:b - tr(a) tr(b). */
static int64_t dot(const Tensor *a, const Tensor *b, size_t i)
{
    int64_t diagonal = 0, shear = 0;
    for (int j = XX; j <= ZZ; ++j)
        diagonal += a->component[j][i] * b->component[j][i];
    for (int j = XY; j <= ZX; ++j)
        shear += a->component[j][i] * b->component[j][i];
    return 3 * (diagonal + 2 * shear) - trace(a, i) * trace(b, i);
}

static int64_t det_dev3(const Tensor *a, size_t i)
{
    const int64_t t = trace(a, i);
    const int64_t x = 3 * a->component[XX][i] - t;
    const int64_t y = 3 * a->component[YY][i] - t;
    const int64_t z = 3 * a->component[ZZ][i] - t;
    const int64_t r = 3 * a->component[XY][i];
    const int64_t s = 3 * a->component[YZ][i];
    const int64_t u = 3 * a->component[ZX][i];
    return x * (y * z - s * s) - r * (r * z - s * u) + u * (r * s - y * u);
}

static int sign(int64_t n)
{
    return (n > 0) - (n < 0);
}

void scalar(const Batch *data, Result *out, size_t count)
{
    const Tensor *a = &data->stress[A];
    const Tensor *b = &data->stress[B];
    const Tensor *c = &data->stress[C];
    for (size_t i = 0; i < count; ++i) {
        const int64_t k = dot(a, a, i);
        const int64_t h = det_dev3(a, i);
        const int64_t w = data->yield[i] * data->yield[i];
        /* 108 times the monic cubic with the three squared gaps as roots.
           The Mises gate rules out the other interval of positive values. */
        const int64_t p = w * (108 * w * (w - k) + 27 * k * k)
                          - 2 * k * k * k + 4 * h * h;
        const int64_t ac = dot(a, c, i);
        const int64_t gap = ac - dot(b, c, i);
        out->field[TRACE3][i] = 3 * trace(a, i);
        out->field[J2_6][i] = k;
        out->field[J3_27][i] = h;
        out->field[MISES][i] = k <= 2 * w;
        out->field[TRESCA][i] = k <= 2 * w && p >= 0;
        out->field[AB][i] = dot(a, b, i);
        out->field[AC][i] = ac;
        out->field[GAP][i] = gap;
        out->field[SIGN_AC][i] = sign(ac);
        out->field[SIGN_GAP][i] = sign(gap);
    }
}
