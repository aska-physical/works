#include "wide.h"

/* Matrix [[a, i b], [i c, d]] / k. Each appended layer clears
 * denominators before multiplication, including the two admittances. */
typedef struct { Big a, b, c, d, k; } Film;

static Big difference(Big x, Big y) { return plus(x, opposite(y)); }
static Big squared(Big x) { return times(x, x); }
static Big norm(Big x, Big y) { return plus(squared(x), squared(y)); }

static Film append(Film m, Q y, Q co, Q si) {
    check(y.n > 0, "layer index");
    check(eq(add(sq(co), sq(si)), qi(1)), "phase circle");
    Big p = wide(y.n), r = wide(y.d);
    Big base = times(wide(si.d), times(p, r));
    Big scale = times(wide(co.d), base);
    Big u = times(wide(co.n), base);
    Big v = times(wide(si.n), wide(co.d));
    Big b = times(v, squared(r)), c = times(v, squared(p));
    check(!compare(plus(squared(u), times(b,c)), squared(scale)), "layer determinant");
    return (Film){
        difference(times(m.a,u), times(m.b,c)),
        plus(times(m.a,b), times(m.b,u)),
        plus(times(m.c,u), times(m.d,c)),
        difference(times(m.d,u), times(m.c,b)),
        times(m.k, scale)
    };
}

static size_t consume(const Q *v, size_t n, size_t pos, Big expected) {
    check(expected.sign >= 0 && pos < n, "missing power");
    check(integer(v[pos++]) == expected.len, "power width");
    check(n-pos >= (size_t)expected.len, "short power");
    for (int i = expected.len-1; i >= 0; --i)
        check(integer(v[pos++]) == expected.digit[i], "power digit");
    return pos;
}

static Big power(Big x, int n) {
    Big y = wide(1);
    for (int i = 0; i < n; ++i) y = times(y,x);
    return y;
}

void stack(const char *tag, const Q *v, size_t n) {
    check(n >= 3, "short stack");
    Q n0 = v[0], ns = v[1];
    check(n0.n > 0 && ns.n > 0, "boundary media");
    Q zero = qi(0), one = qi(1);
    Film m = {wide(1), wide(0), wide(0), wide(1), wide(1)};
    size_t pos = 3;
    bool ar = !strcmp(tag, "AR"), defect = !strcmp(tag, "DEFECT");
    bool dbr = !strcmp(tag, "DBR"), drift = !strcmp(tag, "DRIFT");
    bool flank = !strcmp(tag, "FLANK");
    int pairs = 0;

    if (ar) {
        check(eq(sq(v[2]), mul(n0, ns)), "AR index");
        m = append(m, v[2], zero, one);
    } else if (!strcmp(tag, "STACK")) {
        I layers = integer(v[2]);
        check(layers >= 1 && layers <= 64, "layer count");
        for (int i = 0; i < layers; ++i) {
            check(n-pos >= 3, "truncated layer");
            m = append(m, v[pos], v[pos+1], v[pos+2]);
            pos += 3;
        }
    } else {
        pos = (drift || flank) ? 8 : defect ? 7 : 6;
        check(n >= pos, "short Bragg cell");
        Q hi = v[2], lo = v[3];
        check(cmp(hi, lo) > 0 && lo.n > 0, "index order");
        check(integer(v[4]) >= 1 && integer(v[4]) <= 32, "pair count");
        pairs = (int)v[4].n;
        Q co = drift ? v[6] : zero, si = drift ? v[7] : one;
        if (drift) check(pairs == 32, "drift size");
        Q contrast = add(divq(hi,lo), divq(lo,hi));
        Q trace = sub(mul(qi(2),sq(co)), mul(contrast,sq(si)));
        check(eq(v[5], trace) && cmp(trace, qi(-2)) < 0, "cell trace");
        for (int j = 0; j < pairs; ++j) {
            m = append(m, lo, co, si);
            m = append(m, hi, co, si);
        }
        if (defect || flank) {
            check(eq(n0,ns), "defect port match");
            Q cc = qi(-1), ss = zero;
            if (flank) {
                Q t = v[7];
                check(eq(sq(t),q(1,100000000)), "defect offset");
                cc = divq(sub(sq(t),one),add(sq(t),one));
                ss = divq(mul(qi(-2),t),add(sq(t),one));
            }
            m = append(m, v[6], cc, ss);
            for (int j = 0; j < pairs; ++j) {
                m = append(m, hi, co, si);
                m = append(m, lo, co, si);
            }
            if (defect) check(!m.b.sign && !m.c.sign && !compare(m.a, opposite(m.k))
                  && !compare(m.d, m.a), "half-wave defect");
        }
    }
    check(pos < n && eq(v[pos++], one), "claimed determinant");
    Big det = plus(times(m.a,m.d), times(m.b,m.c));
    check(!compare(det,squared(m.k)), "multilayer determinant");

    Big e = times(wide(n0.n),wide(ns.d)), f = times(wide(ns.n),wide(n0.d));
    Big x = times(m.a,e), y = times(m.d,f);
    Big u = times(m.b, times(wide(n0.n),wide(ns.n)));
    Big w = times(m.c, times(wide(n0.d),wide(ns.d)));
    Big r = norm(difference(x,y), difference(u,w));
    Big t = times(times(wide(4),squared(m.k)), times(e,f));
    Big den = norm(plus(x,y), plus(u,w));
    check(den.sign > 0 && !compare(plus(r,t),den), "power balance");
    if (defect || ar) check(!r.sign && !compare(t,den), "perfect transmission");
    if (flank) check(compare(plus(t,t),den) < 0, "detuned transmission");
    if (dbr) {
        Big h = times(wide(v[2].n),wide(v[3].d));
        Big l = times(wide(v[3].n),wide(v[2].d));
        Big p = times(e,power(h,2*pairs)), s = times(f,power(l,2*pairs));
        check(!compare(times(r,squared(plus(p,s))), times(den,squared(difference(p,s)))),
              "DBR power law");
        check(t.sign > 0 && compare(times(t,p),times(wide(4),times(s,den))) <= 0,
              "DBR decay bound");
    }
    pos = consume(v,n,pos,r);
    pos = consume(v,n,pos,t);
    pos = consume(v,n,pos,den);
    check(pos == n, "trailing stack terms");
}

/* For one 1:2 cell the symbolic entries can be evaluated in the
 * ordinary rational domain, with no extended products. */
void bragg_point(int i, const Q *v, size_t n) {
    check(n == 4, "Bragg point width");
    I p = 5001+i, k = 10000, d = k*k+p*p;
    Q co = q(k*k-p*p,d), si = q(2*p*k,d);
    Q a = sub(sq(co), mul(qi(2),sq(si)));
    Q f = sub(sq(co), mul(q(1,2),sq(si)));
    Q b = mul(q(3,2),mul(co,si)), c = mul(qi(2),b);
    check(eq(add(mul(a,f),mul(b,c)),qi(1)), "sweep determinant");
    Q tr = add(a,f);
    check(eq(v[0],tr) && integer(v[1]) == (cmp(sq(tr),qi(4)) > 0), "sweep gap");
    Q den = add(sq(tr),sq(add(b,c)));
    Q r = divq(add(sq(sub(a,f)),sq(sub(b,c))), den);
    Q t = divq(qi(4),den);
    check(eq(add(r,t),qi(1)) && eq(v[2],r) && eq(v[3],t), "sweep flux");
}
