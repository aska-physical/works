/* Instantiate once per instruction set. All vectors contain 64-bit lanes. */
static TARGET void METRIC_FN(const Inputs *x, Results *y, size_t i, size_t end)
{
    for (; i + LANES <= end; i += LANES) {
        VECTOR h = LOAD(H), k = LOAD(K), l = LOAD(L);
        VECTOR norm = SUB(h, h);
        for (int j = M; j < M + 9; j += 3) {
            VECTOR q = ADD(MUL(LOAD(j), h), ADD(MUL(LOAD(j + 1), k), MUL(LOAD(j + 2), l)));
            norm = ADD(norm, MUL(q, q));
        }
        STORE(NORM2, norm);
    }
    scalar_metric(x, y, i, end);
}

static TARGET void BASIS_FN(const Inputs *x, Results *y, size_t i, size_t end)
{
    for (; i + LANES <= end; i += LANES) {
        VECTOR a = LOAD(U),     b = LOAD(U + 1), c = LOAD(U + 2);
        VECTOR d = LOAD(U + 3), e = LOAD(U + 4), f = LOAD(U + 5);
        VECTOR g = LOAD(U + 6), h = LOAD(U + 7), k = LOAD(U + 8);
        VECTOR x0 = MUL(a, SUB(MUL(e, k), MUL(f, h)));
        VECTOR x1 = MUL(b, SUB(MUL(f, g), MUL(d, k)));
        VECTOR x2 = MUL(c, SUB(MUL(d, h), MUL(e, g)));
        VECTOR det = ADD(ADD(x0, x1), x2);
        STORE(DET, det);
        STORE(UNIT, IS_UNIT(det));
    }
    scalar_basis(x, y, i, end);
}

#undef TARGET
#undef VECTOR
#undef LANES
#undef LOAD
#undef STORE
#undef ADD
#undef SUB
#undef MUL
#undef METRIC_FN
#undef BASIS_FN
#undef IS_UNIT
