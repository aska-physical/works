/* Instantiated separately for 256- and 512-bit registers. */
#define ADD OP(add_epi64)
#define SUB OP(sub_epi64)
#define MUL OP(mul_epi32)

/* AVX2 and AVX-512F both have unsigned 32x32 -> 64 multiply.
   Expand (lo + 2^32 hi) on both operands modulo 2^64. The high-high
   term vanishes. Bounds in kernels.c make the signed result exact. */
static inline ISA V NAME(wide)(V x, V y)
{
    const V low = OP(mul_epu32)(x, y);
    const V xy = OP(mul_epu32)(x, OP(srli_epi64)(y, 32));
    const V yx = OP(mul_epu32)(y, OP(srli_epi64)(x, 32));
    return ADD(low, OP(slli_epi64)(ADD(xy, yx), 32));
}

static inline ISA void NAME(product)(int n, const V *x, const V *y, V *z)
{
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            V sum = ZERO;
            for (int t = 0; t < n; ++t)
                sum = ADD(sum, MUL(x[i*n+t], y[t*n+j]));
            z[i*n+j] = sum;
        }
    }
}

static inline ISA void NAME(batch)(int n, const Inputs *in, Outputs *out, int lane)
{
    V p[SQUARE], h[SQUARE], k[SQUARE], a[SQUARE], r[SQUARE], x[DIM];
    V m[SQUARE], mp[SQUARE], kr[SQUARE], ap[SQUARE];
    const int s = n * n;
    const V d = LOAD(in->d + lane);
    for (int i = 0; i < s; ++i) {
        p[i] = LOAD(in->p[i] + lane);
        h[i] = LOAD(in->h[i] + lane);
        k[i] = LOAD(in->k[i] + lane);
        r[i] = LOAD(in->r[i] + lane);
        a[i] = LOAD(in->a[i] + lane);
    }
    for (int i = 0; i < n; ++i)
        x[i] = LOAD(in->x[i] + lane);
    for (int i = 0; i < n; ++i) {
        V v = LOAD(in->z[i] + lane);
        for (int j = 0; j < n; ++j)
            v = SUB(v, NAME(wide)(h[i*n+j], x[j]));
        STORE(out->word[2*s+i] + lane, v);
    }

    NAME(product)(n, k, h, m);
    for (int i = 0; i < s; ++i)
        m[i] = SUB(i % (n + 1) == 0 ? d : ZERO, m[i]);
    NAME(product)(n, m, p, mp);
    NAME(product)(n, k, r, kr);
    NAME(product)(n, a, p, ap);
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            const int ij = i * n + j;
            V joseph = ZERO, prediction = LOAD(in->q[ij] + lane);
            for (int t = 0; t < n; ++t) {
                joseph = ADD(joseph, NAME(wide)(mp[i*n+t], m[j*n+t]));
                joseph = ADD(joseph, MUL(kr[i*n+t], k[j*n+t]));
                prediction = ADD(prediction, MUL(ap[i*n+t], a[j*n+t]));
            }
            STORE(out->word[ij] + lane, joseph);
            STORE(out->word[s+ij] + lane, prediction);
        }
    }

    V gram[SQUARE], tmp[SQUARE];
    V *current = h, *next = tmp;
    for (int i = 0; i < s; ++i)
        gram[i] = ZERO;
    for (int t = 0; t < n; ++t) {
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int r0 = 0; r0 < n; ++r0)
                    gram[i*n+j] = ADD(gram[i*n+j],
                                      MUL(current[r0*n+i], current[r0*n+j]));
        if (t + 1 < n) {
            NAME(product)(n, current, a, next);
            V *swap = current;
            current = next;
            next = swap;
        }
    }
    for (int i = 0; i < s; ++i)
        STORE(out->word[2*s+n+i] + lane, gram[i]);
}

static ISA void NAME(run)(int n, const Inputs *in, Outputs *out)
{
    const int width = sizeof(V) / sizeof(int64_t);
    for (int lane = 0; lane < LANES; lane += width) {
        if (n == 2)
            NAME(batch)(2, in, out, lane);
        else
            NAME(batch)(4, in, out, lane);
    }
}

#undef ZERO
#undef MUL
#undef SUB
#undef ADD
#undef STORE
#undef LOAD
#undef OP
#undef NAME
#undef V
#undef ISA
