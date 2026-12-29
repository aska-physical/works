#include "core.h"

typedef struct { Q a, b, c, d; } Matrix;
typedef struct { Q h, t; } Ray;

static Matrix identity(void) {
    return (Matrix){qi(1), qi(0), qi(0), qi(1)};
}

static bool scalar(Matrix m, Q s) {
    return eq(m.a, s) && eq(m.d, s) && !m.b.n && !m.c.n;
}

static void verify_transfer(Matrix m, const Q *v) {
    check(eq(m.a, v[0]) && eq(m.b, v[1]) && eq(m.c, v[2]) && eq(m.d, v[3]),
          "transfer mismatch");
    check(eq(sub(mul(m.a, m.d), mul(m.b, m.c)), qi(1)), "transfer area");
}

/* Trace two linearly independent rays through each propagation and reflection. */
static Matrix advance(Matrix m, Q length, Q curvature) {
    check(length.n > 0, "mirror length");
    m.a = add(m.a, mul(length, m.c));
    m.b = add(m.b, mul(length, m.d));
    Q power = mul(qi(2), curvature);
    m.c = sub(m.c, mul(power, m.a));
    m.d = sub(m.d, mul(power, m.b));
    return m;
}

static void element(const Q *v, size_t n) {
    check(n == 8, "element fields");
    I kind = integer(v[0]);
    Q u = v[1], x = v[2], y = v[3];
    Matrix m = identity();
    if (kind == 3) {
        check(u.n > 0 && eq(add(sq(x), sq(y)), qi(1)), "gradient index");
        m = (Matrix){x, divq(y, u), neg(mul(y, u)), x};
    } else {
        check(eq(x, qi(1)) && !y.n, "element phase");
        if (kind == 0) {
            check(u.n >= 0, "negative propagation");
            m.b = u;
        } else if (kind == 1) {
            m.c = divq(qi(-1), u);
        } else {
            check(kind == 2, "unknown ray element");
            m.c = mul(qi(-2), u);
        }
    }
    verify_transfer(m, v+4);
}

static int classify(Q trace) {
    return cmp(sq(trace), qi(4));
}

static Matrix linear_cavity(Q length, Q k1, Q k2, Q g1, Q g2) {
    Q one = qi(1);
    check(eq(add(g1, mul(k1, length)), one) && eq(add(g2, mul(k2, length)), one),
          "mirror g factors");
    Matrix leg = advance(identity(), length, k2);
    Matrix m = advance(leg, length, k1);
    Q tr = add(m.a, m.d);
    Q product = mul(g1, g2);
    check(eq(add(tr, qi(2)), mul(qi(4), product)), "g trace relation");
    check((classify(tr) < 0) == (product.n > 0 && cmp(product, one) < 0),
          "g stability");
    if (eq(g1, g2)) {
        if (!g1.n) {
            check(!add(leg.a, leg.d).n && scalar(m, qi(-1)), "confocal order four");
        } else if (eq(g1, one)) {
            check(eq(m.a, one) && eq(m.b, add(length, length)) && !m.c.n &&
                  eq(m.d, one), "planar shear");
        } else if (eq(g1, qi(-1))) {
            check(eq(tr, qi(2)) && m.c.n, "concentric boundary");
        }
    }
    return m;
}

static Ray ray_map(Matrix m, Ray v) {
    return (Ray){add(mul(m.a, v.h), mul(m.b, v.t)),
                 add(mul(m.c, v.h), mul(m.d, v.t))};
}

static Q bilinear(const Q *form, Ray x, Ray y) {
    return add(mul(x.h, add(mul(form[0], y.h), mul(form[1], y.t))),
               mul(x.t, add(mul(form[1], y.h), mul(form[2], y.t))));
}

static void stable(Matrix m, Q tr, const Q *w) {
    Ray left = {m.a, m.c}, right = {m.b, m.d};
    check(w[0].n > 0 && eq(w[0], m.c.n < 0 ? neg(m.c) : m.c) &&
          cmp(mul(w[0], w[2]), sq(w[1])) > 0, "positive normalized form");
    check(eq(bilinear(w, left, left), w[0]) && eq(bilinear(w, left, right), w[1]) &&
          eq(bilinear(w, right, right), w[2]), "form pullback");

    Q x = w[3], z2 = w[4], inv = w[5];
    Q cr = add(mul(m.c, x), m.d);
    check(z2.n > 0 && eq(mul(sq(add(m.c, m.c)), z2), sub(qi(4), sq(tr))),
          "beam range");
    check(eq(add(mul(m.a, x), m.b), sub(mul(cr, x), mul(m.c, z2))) &&
          eq(m.a, add(cr, mul(m.c, x))), "beam self-consistency");
    check(eq(inv, divq(x, add(z2, sq(x)))), "beam curvature");

    int order = eq(tr, qi(-1)) ? 3 : !tr.n ? 4 : eq(tr, qi(1)) ? 6 : 0;
    check(eq(w[6], qi(order)), "elliptic order");
    if (!order) {
        check(!w[7].n && !w[8].n, "no periodic endpoint");
        return;
    }
    Ray state = {qi(2), qi(-1)};
    Q energy = bilinear(w, state, state);
    for (int step = 1; step <= 1000; ++step) {
        state = ray_map(m, state);
        check(eq(bilinear(w, state, state), energy), "invariant drift");
        bool returned = eq(state.h, qi(2)) && eq(state.t, qi(-1));
        check(returned == (step % order == 0), "periodic orbit");
    }
    check(eq(state.h, w[7]) && eq(state.t, w[8]), "orbit endpoint");
}

static void boundary(Matrix m, Q tr, Q order) {
    Q sign = qi(tr.n < 0 ? -1 : 1);
    Matrix nil = {sub(m.a, sign), m.b, m.c, sub(m.d, sign)};
    Ray first = ray_map(nil, (Ray){nil.a, nil.c});
    Ray second = ray_map(nil, (Ray){nil.b, nil.d});
    check(!first.h.n && !first.t.n && !second.h.n && !second.t.n, "parabolic map");
    check(eq(order, qi(scalar(m, sign) ? (sign.n < 0 ? 2 : 1) : 0)), "boundary class");
}

static void unstable(Matrix m, Q tr, Q disc, Q a, Q b) {
    /* The shifted map S = M - a I squares to b^2 Delta I. Its trace
       vanishes, so the two opposite eigenvalues of S occur once each. */
    check(eq(add(a, a), tr) && eq(b, tr.n > 0 ? q(1, 2) : q(-1, 2)),
          "growing branch");
    Q shift = mul(sq(b), disc);
    check(cmp(sq(a), qi(1)) > 0 && eq(sub(sq(a), shift), qi(1)), "growth rate");
    Matrix s = {sub(m.a, a), m.b, m.c, sub(m.d, a)};
    Ray x = ray_map(s, (Ray){s.a, s.c}), y = ray_map(s, (Ray){s.b, s.d});
    check(eq(x.h, shift) && !x.t.n && !y.h.n && eq(y.t, shift), "hyperbolic map");
}

void cavity(const char *tag, const Q *v, size_t n) {
    if (strcmp(tag, "RAY") == 0) {
        element(v, n);
        return;
    }
    bool bow = strcmp(tag, "BOW") == 0;
    check(bow || strcmp(tag, "CAVITY") == 0, "resonator tag");
    size_t prefix = bow ? 8 : 5;
    check(n >= prefix + 6, "short resonator");
    Matrix m = identity();
    if (bow) {
        for (size_t j = 0; j < 8; j += 2) m = advance(m, v[j], v[j+1]);
    } else {
        m = linear_cavity(v[0], v[1], v[2], v[3], v[4]);
    }
    verify_transfer(m, v + prefix);
    Q tr = add(m.a, m.d);
    int kind = classify(tr);
    check(eq(v[prefix+4], qi(kind)), "resonator class");
    Q disc = v[prefix+5];
    check(eq(disc, sub(sq(tr), qi(4))), "resonator discriminant");
    const Q *w = v + prefix + 6;
    check(n == prefix + 6 + (kind < 0 ? 9 : kind > 0 ? 2 : 1), "witness width");
    if (kind < 0) stable(m, tr, w);
    else if (kind == 0) boundary(m, tr, w[0]);
    else unstable(m, tr, disc, w[0], w[1]);
}

void cavity_point(int i, const Q *v, size_t n) {
    check(i >= 0 && i < 10000 && n == 3, "cavity sweep domain");
    Matrix m = linear_cavity(qi(1), qi(0), q(5000-i, 10000000), qi(1), v[0]);
    check(eq(v[1], add(m.a, m.d)), "cavity sweep trace");
    check(eq(v[2], qi(classify(v[1]))), "cavity sweep class");
}
