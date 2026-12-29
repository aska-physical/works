#include "pv.h"
#include "lanes.h"

_Static_assert(WIDTH == EXPECTED_WIDTH, "incorrect instruction set");

static inline void spectrum_block(const Samples *s, Results *r, size_t i,
                                  size_t n, Word incident)
{
    Word gap = load(&s->x[GAP][i], n);
    Word subgap = broadcast(0);
    Word absorbed = broadcast(0);
    for (size_t j = 0; j < BINS; ++j) {
        Word energy = broadcast(s->energy[j]);
        Word flux = broadcast(s->flux[j]);
        Word missed = take_if_less(energy, gap, flux);
        subgap = add(subgap, mul(energy, missed));
        absorbed = add(absorbed, sub(flux, missed));
    }
    Word useful = mul(gap, absorbed);
    Word heat = sub(sub(incident, subgap), useful);
    store(&r->y[INCIDENT][i], n, incident);
    store(&r->y[SUBGAP][i], n, subgap);
    store(&r->y[HEAT][i], n, heat);
    store(&r->y[USEFUL][i], n, useful);
}

static void spectrum(const Samples *s, Results *r, size_t count)
{
    int32_t total = 0;
    for (size_t j = 0; j < BINS; ++j) total += s->energy[j] * s->flux[j];
    Word incident = broadcast(total);
    size_t i = 0;
    for (; i + WIDTH <= count; i += WIDTH)
        spectrum_block(s, r, i, WIDTH, incident);
    if (i < count) spectrum_block(s, r, i, count - i, incident);
}

static inline void point_block(const Samples *s, Results *r, size_t i, size_t n)
{
    Word v = load(&s->x[V][i], n);
    Word light = load(&s->x[JPH][i], n);
    Word dark = load(&s->x[J0][i], n);
    Word excess = load(&s->x[EXCESS][i], n);
    Word rs = load(&s->x[RS][i], n);
    Word shunt = load(&s->x[RSH][i], n);
    /* J0 in pA times (E - 1) in billions gives mA per unit area. */
    Word source = sub(light, mul(dark, excess));
    Word numerator = sub(mul(source, shunt), v);
    Word denominator = add(shunt, rs);
    store(&r->y[CURRENT][i], n, numerator);
    store(&r->y[DEN][i], n, denominator);
    store(&r->y[POWER][i], n, mul(v, numerator));
}

static void point(const Samples *s, Results *r, size_t count)
{
    size_t i = 0;
    for (; i + WIDTH <= count; i += WIDTH) point_block(s, r, i, WIDTH);
    if (i < count) point_block(s, r, i, count - i);
}

static inline void tandem_block(const Samples *s, Results *r, size_t i, size_t n)
{
    Word vt = load(&s->x[VT][i], n);
    Word vb = load(&s->x[VB][i], n);
    Word jt = load(&s->x[JT][i], n);
    Word jb = load(&s->x[JB][i], n);
    Word limiting = minimum(jt, jb);
    Word combined = add(vt, vb);
    Word series = mul(combined, limiting);
    Word mismatch = mul(combined, magnitude(sub(jt, jb)));
    Word independent = add(mul(vt, jt), mul(vb, jb));
    store(&r->y[LIMIT][i], n, limiting);
    store(&r->y[SERIES][i], n, series);
    store(&r->y[MISMATCH][i], n, mismatch);
    store(&r->y[INDEPENDENT][i], n, independent);
    store(&r->y[GAIN][i], n, sub(independent, series));
}

static void tandem(const Samples *s, Results *r, size_t count)
{
    size_t i = 0;
    for (; i + WIDTH <= count; i += WIDTH) tandem_block(s, r, i, WIDTH);
    if (i < count) tandem_block(s, r, i, count - i);
}

const Engine ENGINE = { LABEL, { spectrum, point, tandem } };
