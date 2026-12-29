/* Instantiate for four or eight full 64-bit lanes. */
_Static_assert(ROWS % LANES == 0, "need complete vectors");
#define GET(col) LOAD(&(col)[i])
#define PUT(col, value) STORE(&out[col][i], (value))

static ISA void CASCADE(const trains *block, matrices out)
{
    for (int i = 0; i < ROWS; i += LANES) {
        V a = ONE, b = ZERO, c = ZERO, d = ONE, q = ONE;
        for (int j = 0; j < block->count; ++j) {
            const step *s = &block->element[j];
            V u = GET(s->a), v = GET(s->b), w = GET(s->c), x = GET(s->d);
            V na = ADD(MUL(u, a), MUL(v, c));
            V nb = ADD(MUL(u, b), MUL(v, d));
            V nc = ADD(MUL(w, a), MUL(x, c));
            V nd = ADD(MUL(w, b), MUL(x, d));
            a = na;
            b = nb;
            c = nc;
            d = nd;
            q = MUL(q, u);
        }
        V ni = GET(block->ni), no = GET(block->no);
        a = MUL(a, no);
        b = MUL(MUL(b, ni), no);
        d = MUL(d, ni);
        q = MUL(q, no);
        V y1 = GET(block->y1), y2 = GET(block->y2);
        V t1 = GET(block->t1), t2 = GET(block->t2);
        V h1 = ADD(MUL(a, y1), MUL(b, t1));
        V h2 = ADD(MUL(a, y2), MUL(b, t2));
        V k1 = ADD(MUL(c, y1), MUL(d, t1));
        V k2 = ADD(MUL(c, y2), MUL(d, t2));
        V trace = ADD(a, d), twice = ADD(q, q);
        V outside = ADD(GT(trace, twice), GT(SUB(ZERO, trace), twice));
        PUT(A, a);
        PUT(B, b);
        PUT(C, c);
        PUT(D, d);
        PUT(DEN, q);
        PUT(DET, SUB(MUL(a, d), MUL(b, c)));
        PUT(WEDGE, SUB(MUL(h1, k2), MUL(h2, k1)));
        PUT(TRACE, trace);
        PUT(IN_BAND, SUB(ONE, outside));
    }
}

#define READ(col) GET(block->v[col])
static ISA void GEOMETRY(const rays *block, results out)
{
    for (int i = 0; i < ROWS; i += LANES) {
        V a = MUL(READ(N1), READ(S1)), b = MUL(READ(N2), READ(S2));
        V u = MUL(READ(TI_N1), READ(S1)), v = MUL(READ(TI_N2), READ(D1));
        V diff = SUB(MUL(u, u), MUL(v, v));
        PUT(SNELL, SUB(MUL(a, READ(D2)), MUL(b, READ(D1))));
        PUT(CRITICAL, diff);
        PUT(TIR, GT(diff, ZERO));

        V si = READ(SIN_I), ci = READ(COS_I), st = READ(SIN_T), ct = READ(COS_T);
        V n1 = READ(MEDIUM1), n2 = READ(MEDIUM2);
        PUT(DOT, SUB(MUL(si, st), MUL(ci, ct)));
        PUT(REFRACT, SUB(MUL(n1, si), MUL(n2, st)));
        PUT(RP, SUB(MUL(n2, ci), MUL(n1, ct)));
        PUT(RS, SUB(MUL(n1, ci), MUL(n2, ct)));

        V f = READ(FOCAL), h = READ(HEIGHT), f2 = ADD(f, f);
        V ff = MUL(f2, f2), fh = MUL(f2, h);
        V vx = SUB(ADD(ff, ff), ADD(ff, MUL(h, h)));
        V vy = SUB(ZERO, ADD(fh, fh));
        PUT(VX, vx);
        PUT(VY, vy);
        PUT(FOCUS, ADD(MUL(SUB(ff, READ(POINT)), vy), MUL(ADD(fh, fh), vx)));
    }
}

#undef GET
#undef PUT
#undef READ
#undef V
#undef ISA
#undef CASCADE
#undef GEOMETRY
#undef LANES
#undef LOAD
#undef STORE
#undef ADD
#undef SUB
#undef MUL
#undef ONE
#undef ZERO
#undef GT
