/* Included once per lane width. Inlining the sound variant removes
   all fault selection from the production loops. */
static inline ATTR __attribute__((always_inline))
void LOOP(const Map *m, Results *out, size_t i, size_t n, enum fault fault)
{
    const LANE s = SPLAT(SCALE);
    const LANE ss = SPLAT(SCALE * SCALE);
    for (; n - i >= WIDTH; i += WIDTH) {
        const LANE x = LOAD(m->col[X] + i);
        const LANE y = LOAD(m->col[Y] + i);
        const LANE a = LOAD(m->col[A] + i);
        const LANE b = fault == LOSSLESS_TURBINE ? s : LOAD(m->col[B] + i);

        const LANE rise = SUB(x, s);
        const LANE supply = MUL(MUL(a, b), y);
        const LANE demand = MUL(x, ss);
        const LANE margin = SUB(supply, demand);
        const LANE work = MUL(rise, fault == REVERSE_WORK ? SUB(demand, supply) : margin);
        const LANE normaliser = fault == OMIT_COMPRESSOR_FACTOR ? demand : MUL(a, demand);
        const LANE heat_in = MUL(fault == IDEAL_HEAT ? s : a, SUB(y, s));
        const LANE heat = MUL(MUL(x, s), SUB(heat_in, MUL(s, rise)));
        const LANE drop = MUL(rise, supply);
        LANE exchange = fault == REVERSE_TRANSFER ? SUB(drop, heat) : SUB(heat, drop);
        if (fault == IDEAL_CROSSOVER)
            exchange = SUB(MUL(s, y), MUL(x, x));

        /* Heat can be zero or negative. Preserve it as a signed denominator
           so the caller can distinguish those rows from heat-engine cases. */
        STORE(out->col[WORK_NUM] + i, work);
        STORE(out->col[WORK_DEN] + i, normaliser);
        STORE(out->col[EFF_NUM] + i, work);
        STORE(out->col[EFF_DEN] + i, heat);
        STORE(out->col[BWR_NUM] + i, fault == INVERT_BWR ? supply : demand);
        STORE(out->col[BWR_DEN] + i, fault == INVERT_BWR ? demand : supply);
        const LANE test = fault == NEUTRAL_AS_PROFIT ? ADD(ADD(margin, margin), SPLAT(1)) : margin;
        STORE(out->col[WORK_SIGN] + i, SIGN(test));
        STORE(out->col[REGEN_SIGN] + i, SIGN(exchange));
    }
#if WIDTH > 1
    loop_scalar(m, out, i, n, fault);
#endif
}

static ATTR void RUN(const Map *m, Results *out, size_t n)
{
    LOOP(m, out, 0, n, SOUND);
}

static ATTR void TEST(const Map *m, Results *out, size_t n, enum fault fault)
{
    LOOP(m, out, 0, n, fault);
}

#undef RUN
#undef TEST
#undef LOOP
#undef ATTR
#undef WIDTH
#undef LANE
#undef SPLAT
#undef LOAD
#undef STORE
#undef ADD
#undef SUB
#undef MUL
#undef SIGN
