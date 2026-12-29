#include "core.h"

/* Continuity of the two tangential fields determines the amplitudes.
 * ci and ct stand for cosines with a common positive scale removed. */
static void fields(Q a, Q b, Q ci, Q ct, const Q *w) {
    Q one = qi(1), f = mul(a, ci), g = mul(b, ct);
    Q rs = w[0], ts = w[1], rp = w[2], tp = w[3];
    check(eq(add(one, rs), ts), "s electric field");
    check(eq(mul(f, sub(one, rs)), mul(g, ts)), "s magnetic field");
    check(eq(mul(ci, sub(one, rp)), mul(ct, tp)), "p electric field");
    check(eq(mul(a, add(one, rp)), mul(b, tp)), "p magnetic field");
    for (size_t j = 0; j < 2; ++j) {
        Q r = w[2*j], t = w[2*j+1], R = w[4+2*j], T = w[5+2*j];
        check(eq(R, sq(r)), "reflected power");
        check(eq(mul(f, T), mul(g, sq(t))), "transmitted power");
        check(eq(add(R, T), one), "power balance");
    }
}

/* Eliminate both radicals in
 *   (x+i y ci sqrt(K)) (u ci+i w sqrt(K)) = u ci-i w sqrt(K)
 * by comparing the two components and dividing by ci and sqrt(K). */
static void unit_phase(Q u, Q w, Q c2, Q k, Q d, Q x, Q y) {
    check(eq(mul(u, sub(x, qi(1))), mul(mul(w, k), y)), "phase real part");
    check(eq(mul(w, add(x, qi(1))), neg(mul(mul(u, c2), y))), "phase imaginary part");
    check(eq(add(sq(x), mul(d, sq(y))), qi(1)), "TIR norm");
}

static void evanescent(Q a, Q b, Q s, Q k, const Q *p) {
    check(cmp(a, b) > 0 && cmp(mul(a, s), b) > 0 && cmp(s, qi(1)) < 0,
          "supercritical incidence");
    check(k.n > 0 && eq(add(k, sq(b)), sq(mul(a, s))), "decay constant");
    Q c2 = sub(qi(1), sq(s)), d = p[0];
    check(eq(mul(c2, k), d), "imaginary basis");
    unit_phase(a, qi(1), c2, k, d, p[1], p[2]);
    unit_phase(sq(b), a, c2, k, d, p[3], p[4]);
}

void fresnel(const char *tag, const Q *v, size_t n) {
    check(n >= 2, "missing interface");
    Q a = v[0], b = v[1], one = qi(1);
    check(a.n > 0 && b.n > 0, "positive indices");
    if (strcmp(tag, "FRESNEL") == 0) {
        check(n == 14, "FRESNEL length");
        Q ci = v[2], si = v[3], ct = v[4], st = v[5];
        check(ci.n > 0 && si.n > 0 && ct.n > 0 && st.n > 0, "acute angles");
        check(eq(add(sq(ci), sq(si)), one), "unit incidence");
        check(eq(add(sq(ct), sq(st)), one), "unit refraction");
        check(eq(mul(a, si), mul(b, st)), "tangential wavevector");
        fields(a, b, ci, ct, v+6);
    } else if (strcmp(tag, "BREWSTER") == 0) {
        check(n == 16, "BREWSTER length");
        Q t = v[2], scale = v[3], ci2 = v[4], si2 = v[5];
        check(eq(mul(a, t), b), "zero-reflection tangent");
        check(eq(mul(scale, ci2), sq(a)) && eq(mul(scale, si2), sq(b)), "scale");
        check(eq(add(ci2, si2), one) && eq(ci2, v[7]) && eq(si2, v[6]), "angles");
        check(eq(mul(sq(a), si2), mul(sq(b), v[7])), "squared Snell law");
        fields(a, b, one, t, v+8);
        check(v[10].n == 0 && v[14].n == 0 && eq(v[15], one), "Brewster zero");
        check(v[12].n > 0 && eq(v[12], sq(sub(si2, ci2))), "s power");
    } else if (strcmp(tag, "TIR") == 0) {
        check(n == 9, "TIR length");
        evanescent(a, b, v[2], v[3], v+4);
    } else if (strcmp(tag, "CRITICAL") == 0) {
        check(n == 21, "CRITICAL length");
        Q eta = v[2], lower = v[3], upper = v[4], step = q(1, 10000000);
        check(eq(mul(a, eta), b) && lower.n > 0, "critical angle");
        check(eq(add(lower, step), eta) && eq(sub(upper, step), eta), "bracket");
        check(v[5].n < 0 && eq(add(v[5], sq(b)), sq(mul(a, lower))), "propagating");
        check(v[6].n == 0 && eq(sq(mul(a, eta)), sq(b)), "grazing");
        fields(a, b, one, qi(0), v+8);
        check(v[13].n == 0 && v[15].n == 0, "grazing normal flux");
        evanescent(a, b, upper, v[7], v+16);
    } else {
        fail("unknown interface record");
    }
}
