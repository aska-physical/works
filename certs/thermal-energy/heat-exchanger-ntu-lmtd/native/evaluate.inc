#if WIDTH == 1
void scalar_tail(const inputs *in, outputs *out, size_t i, size_t n)
#else
void FUNCTION(const inputs *in, outputs *out, size_t n)
#endif
{
#if WIDTH != 1
    size_t i = 0;
#endif
    const lane zero = BROADCAST(0), one = BROADCAST(1);
    const lane scale = BROADCAST(EXP_SCALE), unit = BROADCAST(RES_SCALE);
    for (; i + WIDTH <= n; i += WIDTH) {
        const lane ch = READ(CH), cc = READ(CC);
        const lane lo = MIN(ch, cc), hi = MAX(ch, cc);
        const lane ua = READ(UA), x = READ(X), e = READ(E);

        /* Exact fraction pairs, with the removable singularity handled first. */
        WRITE(CF_NUM, SELECT(EQ(ch, cc), ua, MUL(hi, SUB(scale, x))));
        WRITE(CF_DEN, SELECT(EQ(ch, cc), ADD(ua, lo), SUB(MUL(scale, hi), MUL(x, lo))));
        WRITE(PF_NUM, MUL(hi, SUB(scale, e)));
        WRITE(PF_DEN, MUL(scale, ADD(hi, lo)));
        const lane den = ADD(unit, MUL(ua, READ(RESISTANCE)));
        WRITE(UA_NUM, MUL(unit, ua));
        WRITE(UA_DEN, den);
        WRITE(NTU_DEN, MUL(den, lo));

        const lane h0 = READ(TH_IN), h1 = READ(TH_OUT);
        const lane c0 = READ(TC_IN), c1 = READ(TC_OUT);
        const lane parallel = READ(PARALLEL);
        const lane d0 = SUB(h0, SELECT(EQ(parallel, one), c0, c1));
        const lane d1 = SUB(h1, SELECT(EQ(parallel, one), c1, c0));
        const lane gap = MIN(d0, d1);
        const lane qh = MUL(ch, SUB(h0, h1)), qc = MUL(cc, SUB(c1, c0));
        WRITE(HOT_DUTY, qh);
        WRITE(COLD_DUTY, qc);
        WRITE(MIN_GAP, gap);
        WRITE(PINCH_OK, SELECT(GT(READ(REQUIRED_GAP), gap), zero, one));
        /* Numerators of q_h (1/T_c - 1/T_h) at the two hot-stream ends. */
        WRITE(ENTROPY_IN, MUL(qh, d0));
        WRITE(ENTROPY_OUT, MUL(qh, d1));
        WRITE(TERMINALS_OK, SELECT(EQ(qh, qc), BOOL(GT(MIN(qh, gap), zero)), zero));
    }
#if WIDTH != 1
    if (i != n)
        scalar_tail(in, out, i, n);
#endif
}

#if WIDTH == 1
void FUNCTION(const inputs *in, outputs *out, size_t n)
{
    scalar_tail(in, out, 0, n);
}
#endif
