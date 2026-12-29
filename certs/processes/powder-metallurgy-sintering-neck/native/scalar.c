#include "engine.h"

static int32_t sign_of(int32_t lhs, int32_t rhs)
{
    return (lhs > rhs) - (rhs > lhs);
}

static int32_t power(int32_t a, int32_t p)
{
    const int32_t square = a * a;
    const int32_t factor = (p % 2 == 0) ? square : a;
    return (p <= 2) ? factor : square * factor;
}

static int32_t cube(int32_t a)
{
    return a * a * a;
}

static int32_t rate_power(int32_t a, int32_t d)
{
    return (d == 5) ? a * power(a, 4) : power(a, d);
}

void scalar(const Schedules *s, Results *out, size_t begin, size_t end)
{
    for (size_t i = begin; i < end; ++i) {
        const int32_t p = s->col[EXPONENT][i];
        out->col[NUMERATOR][i] = power(s->col[A2][i], p);
        out->col[DENOMINATOR][i] = power(s->col[A1][i], p);

        /* At equal y=x/a, compare K_s/(7 a^4 y^6) and K_b/(6 a^4 y^5). */
        out->col[CROSSOVER][i] = sign_of(
            6 * s->col[SURFACE_K][i] * s->col[RADIUS][i],
            7 * s->col[BOUNDARY_K][i] * s->col[NECK][i]);
        out->col[MASS][i] = sign_of(
            s->col[DENSITY][i] * cube(s->col[LENGTH][i]),
            s->col[GREEN_DENSITY][i] * cube(s->col[GREEN_LENGTH][i]));

        /* Multiply capillary minus gas pressure by positive r^3. */
        const int32_t r = s->col[PORE][i];
        out->col[BALANCE][i] = sign_of(
            2 * s->col[GAMMA][i] * r * r,
            s->col[PRESSURE][i] * cube(s->col[INITIAL_PORE][i]));

        /* For y=u/v, compare c_high and c_low*y^d on a common scale. */
        const int32_t d = s->col[N_HIGH][i] - s->col[N_LOW][i];
        out->col[PAIR][i] = sign_of(
            s->col[C_HIGH][i] * rate_power(s->col[V][i], d),
            s->col[C_LOW][i] * rate_power(s->col[U][i], d));
    }
}
