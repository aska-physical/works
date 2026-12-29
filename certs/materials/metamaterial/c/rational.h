#ifndef RATIONAL_H
#define RATIONAL_H

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Symmetric signed range. Excluding INT128_MIN makes negation total. */
typedef __int128 I;
typedef struct { I n, d; } Q;
#define IMAX ((I)(((unsigned __int128)1 << 127) - 1))

static unsigned line_no;
static inline void require(bool ok, const char *message) {
    if (!ok) {
        fprintf(stderr, "line %u: %s\n", line_no, message);
        exit(EXIT_FAILURE);
    }
}

static inline I checked_add(I a, I b) {
    I r;
    bool overflow = __builtin_add_overflow(a, b, &r);
    require(!overflow && r >= -IMAX, "integer addition overflow");
    return r;
}

static inline I checked_mul(I a, I b) {
    I r;
    bool overflow = __builtin_mul_overflow(a, b, &r);
    require(!overflow && r >= -IMAX, "integer multiplication overflow");
    return r;
}

/* Keep the checked rational operations out of line to limit code expansion. */
static __attribute__((noinline)) I gcd128(I a, I b) {
    if (a < 0) a = -a;
    while (b != 0) {
        I r = a % b;
        a = b;
        b = r;
    }
    return a;
}

static __attribute__((noinline)) Q q(I n, I d) {
    require(n >= -IMAX && d >= -IMAX && d != 0, "invalid rational");
    if (d < 0) {
        n = -n;
        d = -d;
    }
    I g = gcd128(n, d);
    return (Q){n / g, d / g};
}

static inline Q qi(I n) {
    require(n >= -IMAX, "invalid integer");
    return (Q){n, 1};
}

static inline Q neg(Q x) { return (Q){-x.n, x.d}; }
static inline bool eq(Q x, Q y) { return x.n == y.n && x.d == y.d; }

static __attribute__((noinline)) Q add(Q x, Q y) {
    I g = gcd128(x.d, y.d);
    I a = x.d / g, b = y.d / g;
    I n = checked_add(checked_mul(x.n, b), checked_mul(y.n, a));
    I h = gcd128(n, g);
    return (Q){n / h, checked_mul(a, y.d / h)};
}

static inline Q sub(Q x, Q y) { return add(x, neg(y)); }

static __attribute__((noinline)) Q mul(Q x, Q y) {
    I g = gcd128(x.n, y.d), h = gcd128(y.n, x.d);
    return (Q){checked_mul(x.n / g, y.n / h),
               checked_mul(x.d / h, y.d / g)};
}

static __attribute__((noinline)) Q divq(Q x, Q y) {
    require(y.n != 0, "division by zero");
    return mul(x, q(y.d, y.n));
}

/* Compare continued fractions, reversing the order at each inversion. */
static __attribute__((noinline)) int cmp(Q x, Q y) {
    if (x.n < 0 && y.n >= 0) return -1;
    if (x.n >= 0 && y.n < 0) return 1;
    int sign = x.n < 0 ? -1 : 1;
    if (sign < 0) {
        x = neg(x);
        y = neg(y);
    }
    for (;;) {
        I a = x.n / x.d, b = y.n / y.d;
        if (a != b) return a < b ? -sign : sign;
        I r = x.n % x.d, s = y.n % y.d;
        if (!r || !s) return sign * ((r != 0) - (s != 0));
        x = (Q){x.d, r};
        y = (Q){y.d, s};
        sign = -sign;
    }
}
#endif
