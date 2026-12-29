/* Three translations of the same bounded integer operations. All divisions
   remain explicit numerator and denominator pairs until the oracle checks. */
#define READ(col) LOAD(&in->field[col][i])
#define WRITE(col, x) SAVE(&out->field[col][i], (x))

void NAME(run)(const struct inputs *in, struct outputs *out, size_t begin, size_t end)
{
    size_t i = begin;
    for (; i + LANES <= end; i += LANES) {
        const word a = READ(LOW), b = READ(HIGH), x = READ(BULK), e = READ(EUT);
        const word alpha = SUB(b, x), beta = SUB(x, a), w = SUB(b, a);
        const word zero = VALUE(0), one = VALUE(1);
        WRITE(ALPHA, alpha);
        WRITE(BETA, beta);
        WRITE(SPAN, w);
        WRITE(ADMISSIBLE, CHOOSE(LT(x, a), zero, CHOOSE(LT(b, x), zero, one)));

        /* Above e the primary solid is beta. Exactly at e it has zero mass. */
        const mask rich = LT(e, x);
        const word side = CHOOSE(rich, SUB(b, e), SUB(e, a));
        const word primary = CHOOSE(rich, SUB(x, e), SUB(e, x));
        const word eutectic = SUB(side, primary);
        const word scaled = MUL(primary, w);
        WRITE(PRIMARY, primary);
        WRITE(EUTECTIC, eutectic);
        WRITE(SIDE_SPAN, side);
        WRITE(FINAL_ALPHA, ADD(MUL(eutectic, SUB(b, e)), CHOOSE(rich, zero, scaled)));
        WRITE(FINAL_BETA, ADD(MUL(eutectic, SUB(e, a)), CHOOSE(rich, scaled, zero)));

        /* Freeze r/100 of a unit liquid parcel at composition k C_L / 100.
           The enriched liquid is the endpoint for the equilibrium comparison. */
        const word c = READ(LIQUID), k = READ(K), r = READ(R);
        const word hundred = VALUE(100), remaining = SUB(hundred, r);
        const word factor = SUB(VALUE(10000), MUL(k, r));
        const word next = MUL(c, factor), scale = MUL(hundred, remaining);
        WRITE(SOLID, MUL(c, k));
        WRITE(NEXT_LIQUID, next);
        WRITE(NEXT_SCALE, scale);
        WRITE(ENRICHMENT, SUB(next, MUL(c, scale)));

        /* (C_L - k C'_L/100) / ((1 - k/100) C'_L), cancelling C_L. */
        const word n = SUB(MUL(hundred, scale), MUL(k, factor));
        const word d = MUL(SUB(hundred, k), factor);
        WRITE(EQ_NUM, n);
        WRITE(EQ_DEN, d);
        WRITE(EXCESS, SUB(MUL(remaining, d), MUL(hundred, n)));

        /* The two branches meet at sqrt(d) = 1/10. The sufficient wall
           comparison uses pi > 3 and the *uncapped* classical numerator. */
        const word p = READ(ROOT_P), q = READ(ROOT_Q);
        const mask fine = LT(MUL(VALUE(10), p), q);
        const word classical = ADD(MUL(hundred, p), MUL(VALUE(300), q));
        const word inverse = ADD(MUL(hundred, q), MUL(VALUE(30000), p));
        WRITE(CLASSICAL, classical);
        WRITE(YIELD_NUM, CHOOSE(fine, inverse, classical));
        WRITE(YIELD_DEN, CHOOSE(fine, q, p));
        WRITE(ABOVE_WALL, CHOOSE(LT(MUL(VALUE(26000), p), MUL(VALUE(6), classical)),
                                 one, zero));
    }
#if LANES > 1
    if (i < end)
        scalar_run(in, out, i, end);
#endif
}
#undef READ
#undef WRITE
