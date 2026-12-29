#include "core.h"

typedef struct { Q re, im; } Z;

static Z realz(Q x) { return (Z){x, qi(0)}; }
static Z readz(const Q *v) { return (Z){v[0], v[1]}; }
static Z adj(Z a) { return (Z){a.re, neg(a.im)}; }
static Z times_i(Z a) { return (Z){neg(a.im), a.re}; }
static Z plus(Z a, Z b) { return (Z){add(a.re, b.re), add(a.im, b.im)}; }
static Z minus(Z a, Z b) { return (Z){sub(a.re, b.re), sub(a.im, b.im)}; }
static Z scale(Z a, Q t) { return (Z){mul(a.re, t), mul(a.im, t)}; }
static bool same(Z a, Z b) { return eq(a.re, b.re) && eq(a.im, b.im); }

static Z times(Z a, Z b) {
    return (Z){sub(mul(a.re, b.re), mul(a.im, b.im)),
               add(mul(a.re, b.im), mul(a.im, b.re))};
}

/* Expand each row in the conjugate Pauli basis, then combine the four
 * blocks in the ordinary Pauli basis on the output index. */
static void coherency(const Q *m, Z h[4][4]) {
    Z blocks[4][2][2];
    for (int k = 0; k < 4; ++k) {
        const Q *r = m + 4*k;
        blocks[k][0][0] = realz(add(r[0], r[1]));
        blocks[k][1][1] = realz(sub(r[0], r[1]));
        blocks[k][0][1] = (Z){r[2], r[3]};
        blocks[k][1][0] = adj(blocks[k][0][1]);
    }
    const Q quarter = q(1, 4);
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            Z a = blocks[0][i][j], b = blocks[1][i][j];
            Z c = blocks[2][i][j], d = times_i(blocks[3][i][j]);
            h[i][j] = scale(plus(a, b), quarter);
            h[i+2][j+2] = scale(minus(a, b), quarter);
            h[i][j+2] = scale(minus(c, d), quarter);
            h[i+2][j] = scale(plus(c, d), quarter);
        }
    }
}

static void check_jones(const Q *train, size_t count, Z h[4][4]) {
    Z one = realz(qi(1)), zero = realz(qi(0));
    Z j[4] = {one, zero, zero, one};
    for (size_t k = 0; k < count; ++k) {
        const Q *p = train + k*8;
        for (int col = 0; col < 2; ++col) {
            Z x = j[col], y = j[col+2];
            j[col] = plus(times(readz(p), x), times(readz(p+2), y));
            j[col+2] = plus(times(readz(p+4), x), times(readz(p+6), y));
        }
    }
    /* Row vectorization gives 2H = vec(J) vec(J)*. */
    for (int a = 0; a < 4; ++a)
        for (int b = 0; b < 4; ++b)
            check(same(times(j[a], adj(j[b])), scale(h[a][b], qi(2))),
                  "Jones outer product");
}

static void check_psd(const Q *proof, Z h[4][4], bool pure) {
    const Q *d = proof + 1, *p = proof + 5;
    Z lower[4][4];
    int rank = 0;
    for (int i = 0; i < 4; ++i) {
        check(d[i].n >= 0, "negative Cloude weight");
        if (d[i].n > 0) ++rank;
        for (int j = 0; j < 4; ++j) {
            if (i <= j) {
                lower[i][j] = realz(qi(i == j));
            } else {
                lower[i][j] = readz(p);
                p += 2;
                if (d[j].n == 0)
                    check(same(lower[i][j], realz(qi(0))), "unused LDL column");
            }
        }
    }
    check(eq(qi(rank), proof[0]), "Cloude rank mismatch");
    check(pure ? rank == 1 : rank >= 2, "unexpected Cloude class");
    /* Each weighted outer product is the coherency of one Jones channel. */
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            Z sum = realz(qi(0));
            for (int k = 0; k <= i && k <= j; ++k) {
                Z term = times(scale(lower[i][k], d[k]), adj(lower[j][k]));
                sum = plus(sum, term);
            }
            check(same(h[i][j], sum), "Cloude LDL mismatch");
        }
    }
}

static void check_negative(const Q *proof, Z h[4][4]) {
    Z v[4], form = realz(qi(0));
    for (int i = 0; i < 4; ++i) v[i] = readz(proof + 1 + 2*i);
    for (int i = 0; i < 4; ++i) {
        Z out = realz(qi(0));
        for (int j = 0; j < 4; ++j)
            out = plus(out, times(h[i][j], v[j]));
        check(same(out, scale(v[i], proof[0])), "incorrect Cloude eigenpair");
        form = plus(form, times(adj(v[i]), out));
    }
    check(form.im.n == 0 && form.re.n < 0, "no negative Cloude direction");
}

static void axes(const Q *m) {
    for (int j = 1; j <= 3; ++j) {
        for (int sign = -1; sign <= 1; sign += 2) {
            Q intensity = add(m[0], mul(qi(sign), m[j]));
            Q margin = sq(intensity);
            for (int i = 4; i < 16; i += 4)
                margin = sub(margin, sq(add(m[i], mul(qi(sign), m[i+j]))));
            check(intensity.n >= 0 && margin.n >= 0, "Stokes axis outside cone");
        }
    }
}

void polar(const char *tag, const Q *v, size_t n) {
    bool pure = strcmp(tag, "JONES") == 0;
    bool negative = strcmp(tag, "REJECT") == 0;
    check(pure || negative || strcmp(tag, "POLAR") == 0, "polarization type");
    size_t count = 0, offset = 0;
    if (pure) {
        check(n > 0, "missing Jones count");
        I k = integer(v[0]);
        check(k >= 1 && k <= 27, "Jones train length");
        count = (size_t)k;
        offset = 1 + count*8;
    }
    check(n == offset + (negative ? 25 : 33), "polarization fields");
    const Q *m = v + offset;
    check(m[0].n > 0, "nonpositive mean intensity");
    axes(m);
    Q norm = qi(0);
    for (int i = 0; i < 16; ++i) norm = add(norm, sq(m[i]));
    int purity = cmp(norm, mul(qi(4), sq(m[0])));
    check(pure ? purity == 0 : (negative ? purity <= 0 : purity < 0),
          "Mueller norm inconsistent with class");

    Z h[4][4];
    coherency(m, h);
    if (pure) check_jones(v+1, count, h);
    if (negative) check_negative(m+16, h);
    else check_psd(m+16, h, pure);
}
