/* Instantiate once per ISA. Every lane is an independent sample.
 * Signed low words multiply into full 64-bit products. Only the running
 * translation can outgrow 32 bits, so its scale update uses shift/add. */
#define WIDTH (sizeof(V) / sizeof(int64_t))
#define ADD OP(add_epi64)
#define SUB OP(sub_epi64)
#define MUL OP(mul_epi32)

static TARGET int NAME(bounded)(const int64_t *x, size_t len, int64_t limit)
{
    const V lo = SPLAT(-limit), hi = SPLAT(limit);
    size_t i = 0;
    for (; i + WIDTH <= len; i += WIDTH) {
        V v = LOAD(x + i);
        if (ANY_GT(v, hi) || ANY_GT(lo, v))
            return 0;
    }
    return i == len || bounded(x + i, len - i, limit);
}

static TARGET inline V NAME(dot)(V a, V b, V c, V x, V y, V z)
{
    return ADD(ADD(MUL(a,x), MUL(b,y)), MUL(c,z));
}

static TARGET int NAME(proper)(const int64_t *x, size_t n)
{
    const V norm = SPLAT(25), scale = SPLAT(5);
    size_t s = 0;
    for (; s + WIDTH <= n; s += WIDTH) {
        V r[3][3];
        for (size_t i = 0; i < 3; ++i) {
            for (size_t j = 0; j < 3; ++j)
                r[i][j] = LOAD(x + (4*i+j)*n + s);
            V a = r[i][0], b = r[i][1], c = r[i][2];
            if (ANY_NE(NAME(dot)(a,b,c,a,b,c), norm))
                return 0;
        }
        for (size_t i = 0; i < 3; ++i) {
            size_t j = (i + 1) % 3, k = (i + 2) % 3;
            V cross = SUB(MUL(r[0][j], r[1][k]), MUL(r[0][k], r[1][j]));
            if (ANY_NE(cross, MUL(scale, r[2][i])))
                return 0;
        }
    }
    for (; s < n; ++s)
        if (!proper(x+s, n))
            return 0;
    return 1;
}

static TARGET int NAME(run)(const struct batch *b)
{
    size_t n = b->n;
    if (!NAME(bounded)(b->links, 12*b->depth*n, 5) ||
        !NAME(bounded)(b->jac, 36*n, KIN_COMPONENT_LIMIT) ||
        !NAME(bounded)(b->wrench, 6*n, KIN_COMPONENT_LIMIT))
        return KIN_DOMAIN;
    for (size_t d = 0; d < b->depth; ++d)
        if (!NAME(proper)(b->links + 12*d*n, n))
            return KIN_DOMAIN;

    size_t s = 0;
    for (; s + WIDTH <= n; s += WIDTH) {
        V t[12];
        for (size_t i = 0; i < 12; ++i)
            t[i] = b->depth ? LOAD(b->links + i*n + s) : SPLAT(i % 5 == 0);
        for (size_t d = 1; d < b->depth; ++d) {
            V x[12];
            for (size_t i = 0; i < 12; ++i)
                x[i] = LOAD(b->links + (12*d+i)*n + s);
            for (size_t i = 0; i < 12; i += 4) {
                V a = t[i], u = t[i+1], v = t[i+2], p = t[i+3];
                for (size_t j = 0; j < 4; ++j)
                    t[i+j] = NAME(dot)(a,u,v,x[j],x[4+j],x[8+j]);
                t[i+3] = ADD(t[i+3], ADD(p, OP(slli_epi64)(p, 2)));
            }
        }
        for (size_t i = 0; i < 12; ++i)
            STORE(b->pose + i*n + s, t[i]);

        V f[6];
        for (size_t i = 0; i < 6; ++i)
            f[i] = LOAD(b->wrench + i*n + s);
        for (size_t j = 0; j < 6; ++j) {
            V sum = SPLAT(0);
            for (size_t i = 0; i < 6; ++i)
                sum = ADD(sum, MUL(LOAD(b->jac + (6*i+j)*n + s), f[i]));
            STORE(b->tau + j*n + s, sum);
        }
    }
    scalar_tail(b, s);
    return KIN_OK;
}

#undef WIDTH
#undef ADD
#undef SUB
#undef MUL
#undef SPLAT
#undef NAME
#undef OP
#undef TARGET
#undef V
#undef LOAD
#undef STORE
#undef ANY_GT
#undef ANY_NE
