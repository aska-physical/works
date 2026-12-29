#include "lanes.h"

enum { Q11 = 140, Q12 = 3, Q22 = 10, Q66 = 5 };

static inline V scale(int32_t k, V a) { return mul(fill(k), a); }

/* Expanded engineering-shear transform. c, s and p are 50 times
   cos², sin² and cos sin. The result has scale 2500. */
static inline void rotate(V c, V s, V p, V q[6])
{
    V cc = mul(c, c), ss = mul(s, s), pp = mul(p, p);
    V common = scale(2 * (Q12 + 2 * Q66), pp);
    V squares = add(cc, ss);
    const int u = Q11 - Q12 - 2 * Q66, v = Q22 - Q12 - 2 * Q66;

    q[0] = add(add(scale(Q11, cc), scale(Q22, ss)), common);
    q[1] = add(scale(Q12, squares), scale(Q11 + Q22 - 4 * Q66, pp));
    q[2] = mul(p, sub(scale(u, c), scale(v, s)));
    q[3] = add(add(scale(Q22, cc), scale(Q11, ss)), common);
    q[4] = mul(p, sub(scale(u, s), scale(v, c)));
    q[5] = add(scale(Q66, squares), scale(Q11 + Q22 - 2 * Q12 - 2 * Q66, pp));
}

static inline void failure(Results *out, int f, int j, V x, V y, V t)
{
    /* Cleared Tsai-Wu polynomial. Only the last three products need widening. */
    V a = sub(sub(scale(3, x), scale(30, y)), fill(75000));
    V b = add(scale(600, y), fill(3000000));
    V d = scale(800, t);
    Wide fi = plus64(plus64(widen(x, a), widen(y, b)), widen(t, d));
    store(&out->index[f][j % 2][j / 2], fi);
    store(&out->exceeds[f][j % 2][j / 2], greater(fi, INDEX_LIMIT));
#if defined(__AVX2__) || defined(__AVX512F__)
    Wide hi = plus64(plus64(widen(odd(x), odd(a)), widen(odd(y), odd(b))),
                     widen(odd(t), odd(d)));
    store(&out->index[f][1][j / 2], hi);
    store(&out->exceeds[f][1][j / 2], greater(hi, INDEX_LIMIT));
#endif
}

static inline void recover(const Schedules *in, Results *out, int f, int j,
                           V z, V c, V s, V p)
{
    V e[3];
    for (int k = 0; k < 3; ++k)
        e[k] = add(load(&in->strain[k][j]), mul(z, load(&in->curvature[k][j])));

    V shear = mul(p, e[2]);
    V e1 = add(add(mul(c, e[0]), mul(s, e[1])), shear);
    V e2 = sub(sub(add(mul(s, e[0]), mul(c, e[1])), shear),
               scale(50, load(&in->thermal[j])));
    V g = add(mul(sub(c, s), e[2]), mul(scale(2, p), sub(e[1], e[0])));
    V x = add(scale(Q11, e1), scale(Q12, e2));
    V y = add(scale(Q12, e1), scale(Q22, e2));
    V t = scale(Q66, g);
    store(&out->stress[f][0][j], x);
    store(&out->stress[f][1][j], y);
    store(&out->stress[f][2][j], t);
    failure(out, f, j, x, y, t);
}

void EVALUATE(const Schedules *in, Results *out)
{
    for (int j = 0; j < WIDTH; j += LANES) {
        V sum[3][6];
        for (int k = 0; k < 3; ++k)
            for (int m = 0; m < 6; ++m)
                sum[k][m] = fill(0);

        /* Store half-thicknesses on input to centre the exact z grid. */
        V z = fill(0);
        for (int i = 0; i < PLIES; ++i)
            z = sub(z, load(&in->half_ticks[i][j]));

        for (int i = 0; i < PLIES; ++i) {
            V c = load(&in->cos2[i][j]), s = sub(fill(50), c);
            V p = load(&in->cossin[i][j]);
            V q[6];
            rotate(c, s, p, q);
            V dz = scale(2, load(&in->half_ticks[i][j]));
            V top = add(z, dz);
            V moments[3] = {dz, sub(mul(top, top), mul(z, z)),
                            sub(mul(mul(top, top), top), mul(mul(z, z), z))};
            for (int k = 0; k < 3; ++k)
                for (int m = 0; m < 6; ++m)
                    sum[k][m] = add(sum[k][m], mul(q[m], moments[k]));

            recover(in, out, 2 * i, j, z, c, s, p);
            recover(in, out, 2 * i + 1, j, top, c, s, p);
            z = top;
        }
        for (int k = 0; k < 3; ++k)
            for (int m = 0; m < 6; ++m)
                store(&out->abd[k][m][j], sum[k][m]);
    }
}
