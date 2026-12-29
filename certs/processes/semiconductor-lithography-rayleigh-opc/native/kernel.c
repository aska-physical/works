#include "engine.h"
#include "lanes.h"

static inline Word filter(Word left, Word middle, Word right)
{
    return add(add(left, right), mul(splat(2), middle));
}

/* For the five-sample non-negative pupil, the MTF numerator is the
   autocorrelation at the requested lag. Lag five has empty overlap. */
static inline Word correlation(const Word pupil[5], int lag)
{
    Word sum = splat(0);
    for (int j = lag; j < 5; ++j) {
        sum = add(sum, mul(pupil[j - lag], pupil[j]));
    }
    return sum;
}

void KERNEL(const Batch *in, Results *out, size_t first, size_t end)
{
    size_t i = first;
    for (; i + LANES <= end; i += LANES) {
#define LOAD(f) read_word(&in->field[(f)][i])
#define STORE(f, v) write_word(&out->field[(f)][i], (v))
        /* The 3 by 3 separable blur has weight 16. At full scale the
           exposure and threshold products both fit in 2^28. */
        Word top = filter(LOAD(MASK), LOAD(MASK+1), LOAD(MASK+2));
        Word mid = filter(LOAD(MASK+3), LOAD(MASK+4), LOAD(MASK+5));
        Word low = filter(LOAD(MASK+6), LOAD(MASK+7), LOAD(MASK+8));
        Word image = filter(top, mid, low);
        Word exposure = mul(image, LOAD(DOSE));
        Word limit = mul(splat(16 * 4096), LOAD(THRESHOLD));
        STORE(IMAGE, image);
        STORE(PRINT, ge(exposure, limit));

        /* Each dot product is bounded by 5 * 4096^2. */
        Word pupil[5];
        for (int j = 0; j < 5; ++j) {
            pupil[j] = LOAD(PUPIL + j);
        }
        Word lag = LOAD(SHIFT);
        Word energy = correlation(pupil, 0);
        Word overlap = both(eq(lag, splat(0)), energy);
        for (int q = 1; q < 5; ++q) {
            overlap = either(overlap, both(eq(lag, splat(q)), correlation(pupil, q)));
        }
        STORE(OVERLAP, overlap);
        STORE(ENERGY, energy);

        /* k1=1/4, k2=1/2. The largest product is the focus requirement,
           bounded by 2 * 20000 * 150^2 = 900000000. */
        Word wave = LOAD(WAVE);
        Word na = LOAD(NA);
        Word cd = mul(mul(splat(4), LOAD(MAX_CD)), na);
        Word focus = mul(mul(splat(2), LOAD(MIN_DOF)), mul(na, na));
        Word resolved = ge(cd, mul(splat(100), wave));
        Word deep = ge(mul(splat(10000), wave), focus);
        STORE(WINDOW, both(resolved, deep));

        /* Complement the colour byte when the vertex has colour zero.
           Each row then selects just its same-colour neighbours. */
        Word colours = LOAD(COLOURS);
        Word conflicts = splat(0);
        for (int v = 0; v < 8; ++v) {
            Word zero = eq(both(colours, splat(1 << v)), splat(0));
            Word same = xor_bits(colours, zero);
            conflicts = either(conflicts, both(LOAD(ROW + v), same));
        }
        STORE(LEGAL, both(splat(1), eq(conflicts, splat(0))));
#undef STORE
#undef LOAD
    }
#if LANES > 1
    if (i < end) {
        scalar(in, out, i, end);
    }
#endif
}
