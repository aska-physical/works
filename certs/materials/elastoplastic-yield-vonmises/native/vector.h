/* Specialize the same lane arithmetic for four and eight int64_t words.
   mul takes the signed low half of each lane and returns a full 64-bit
   product. Its operands always fit int32_t, including K^2, d^2 and 2H. */
#include "stress.h"

#include <string.h>

enum { WIDTH = sizeof(Lanes) / sizeof(int64_t) };

static inline TARGET Lanes load(const int64_t *column)
{
    Lanes v;
    memcpy(&v, column, sizeof(v));
    return v;
}

static inline TARGET void store(int64_t *column, Lanes v, size_t left)
{
    if (left >= WIDTH)
        memcpy(column, &v, sizeof(v));
    else
        memcpy(column, &v, left * sizeof(*column));
}

/* Project out the pressure via cyclic differences. The diagonal part of
   3 dev(A):dev(B) is the ordinary dot product of these differences. */
typedef struct {
    Lanes dx, dy, dz, r, s, t;
} Projected;

static inline TARGET Projected project(const Tensor *a, size_t i)
{
    Lanes x = load(a->component[XX] + i);
    Lanes y = load(a->component[YY] + i);
    Lanes z = load(a->component[ZZ] + i);
    return (Projected){x - y, y - z, z - x,
                       load(a->component[XY] + i),
                       load(a->component[YZ] + i),
                       load(a->component[ZX] + i)};
}

static inline TARGET Lanes dot(Projected a, Projected b)
{
    Lanes diag = mul(a.dx, b.dx) + mul(a.dy, b.dy) + mul(a.dz, b.dz);
    Lanes shear = mul(a.r, b.r) + mul(a.s, b.s) + mul(a.t, b.t);
    return diag + mul(splat(6), shear);
}

static inline TARGET Lanes determinant(Projected a)
{
    Lanes x = a.dx - a.dz, y = a.dy - a.dx, z = a.dz - a.dy;
    Lanes mixed = mul(x, mul(a.s, a.s)) + mul(y, mul(a.t, a.t))
                  + mul(z, mul(a.r, a.r));
    return mul(x, mul(y, z)) - mul(splat(9), mixed)
           + mul(splat(54), mul(a.r, mul(a.s, a.t)));
}

/* Vector comparisons return all bits set for a true lane. */
static inline TARGET Lanes signs(Lanes v)
{
    return (v < splat(0)) - (v > splat(0));
}

TARGET void KERNEL(const Batch *data, Result *out, size_t count)
{
    const Tensor *stress = &data->stress[A];
    for (size_t i = 0; i < count; i += WIDTH) {
        size_t left = count - i;
        Lanes tr = load(stress->component[XX] + i)
                   + load(stress->component[YY] + i)
                   + load(stress->component[ZZ] + i);
        Projected a = project(stress, i);
        Lanes k = dot(a, a);
        Lanes h = determinant(a);
        Lanes y = load(data->yield + i);
        Lanes w = mul(y, y), d = w + w - k;
        /* 108 P(w) = 27 w d^2 - 2 K^3 + 4 H^2. */
        Lanes p = mul(mul(splat(27), w), mul(d, d))
                  - mul(k + k, mul(k, k)) + mul(h + h, h + h);
        Lanes vm = (d >= splat(0)) & splat(1);
        Lanes tresca = vm & (p >= splat(0));
        store(out->field[TRACE3] + i, tr + tr + tr, left);
        store(out->field[J2_6] + i, k, left);
        store(out->field[J3_27] + i, h, left);
        store(out->field[MISES] + i, vm, left);
        store(out->field[TRESCA] + i, tresca, left);

        Projected b = project(&data->stress[B], i);
        Projected c = project(&data->stress[C], i);
        Lanes ab = dot(a, b), ac = dot(a, c);
        Lanes gap = ac - dot(b, c);
        store(out->field[AB] + i, ab, left);
        store(out->field[AC] + i, ac, left);
        store(out->field[GAP] + i, gap, left);
        store(out->field[SIGN_AC] + i, signs(ac), left);
        store(out->field[SIGN_GAP] + i, signs(gap), left);
    }
}
