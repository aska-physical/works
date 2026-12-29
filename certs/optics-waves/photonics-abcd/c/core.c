#include "core.h"
#include <stdio.h>
#include <stdlib.h>

_Noreturn void fail(const char *msg) {
    fprintf(stderr, "rejected: %s\n", msg);
    exit(EXIT_FAILURE);
}

void check(bool condition, const char *msg) {
    if (!condition) fail(msg);
}

static I admissible(I a) {
    const I minimum = -((I)1 << 126) * 2;
    if (a == minimum) fail("reserved signed minimum");
    return a;
}

I checked_mul(I a, I b) {
    I product;
    if (__builtin_mul_overflow(a, b, &product)) fail("product overflow");
    return admissible(product);
}

I checked_add(I a, I b) {
    I sum;
    if (__builtin_add_overflow(a, b, &sum)) fail("sum overflow");
    return admissible(sum);
}

static I gcd(I a, I b) {
    if (a < 0) a = -a;
    while (b != 0) {
        I rem = a % b;
        a = b;
        b = rem;
    }
    return a;
}

Q q(I n, I d) {
    admissible(n);
    admissible(d);
    if (d == 0) fail("zero denominator");
    if (d < 0) { n = -n; d = -d; }
    I g = gcd(n, d);
    return (Q){n/g, d/g};
}

Q qi(I n) { return (Q){admissible(n), 1}; }

I integer(Q a) {
    check(a.d == 1, "integer required");
    return a.n;
}

Q neg(Q a) { return (Q){-a.n, a.d}; }

Q add(Q a, Q b) {
    I g = gcd(a.d, b.d);
    I s = checked_add(checked_mul(a.n, b.d/g), checked_mul(b.n, a.d/g));
    /* Only a factor of g can still cancel from a reduced pair. */
    I h = gcd(s, g);
    return (Q){s/h, checked_mul(a.d/h, b.d/g)};
}

Q sub(Q a, Q b) { return add(a, neg(b)); }

Q mul(Q a, Q b) {
    I g = gcd(a.n, b.d), h = gcd(b.n, a.d);
    return (Q){checked_mul(a.n/g, b.n/h), checked_mul(a.d/h, b.d/g)};
}

Q divq(Q a, Q b) {
    check(b.n != 0, "division by zero");
    Q reciprocal = b.n < 0 ? (Q){-b.d, -b.n} : (Q){b.d, b.n};
    return mul(a, reciprocal);
}

Q sq(Q a) { return mul(a, a); }
bool eq(Q a, Q b) { return a.n == b.n && a.d == b.d; }

int cmp(Q a, Q b) {
    if (a.d == b.d) return (a.n > b.n) - (a.n < b.n);
    /* Compare continued fractions without an overflowing cross product. */
    int sign = 1;
    if (a.n < 0 && b.n >= 0) return -1;
    if (b.n < 0 && a.n >= 0) return 1;
    if (a.n < 0) { a = neg(a); b = neg(b); sign = -1; }
    for (;;) {
        I x = a.n/a.d, y = b.n/b.d;
        if (x != y) return (x > y) ? sign : -sign;
        x = a.n % a.d;
        y = b.n % b.d;
        if (!x || !y) return sign * ((x != 0) - (y != 0));
        a = (Q){a.d, x};
        b = (Q){b.d, y};
        sign = -sign;
    }
}
