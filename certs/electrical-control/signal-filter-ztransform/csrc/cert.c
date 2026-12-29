#include "cert.h"

#include <stdint.h>

/* Signed base 10^9 arithmetic, bounded at the public input boundary.
 * A Schur entry sums at most 16 products of two 72-digit numbers.
 * Each partial determinant is bounded by 8! * (16 * 10^144)^8
 * (< 10^1167). Bilinear evaluation needs fewer than 180 digits. */
enum { DEG = 8, BASE = 1000000000, LIMBS = 132 };
typedef struct {
    int sign, used;
    uint32_t v[LIMBS];
} integer;

static integer small(unsigned value)
{
    integer a = {0};
    if (value) {
        a.sign = 1;
        a.v[0] = value % BASE;
        a.v[1] = value / BASE;
        a.used = a.v[1] ? 2 : 1;
    }
    return a;
}

static integer neg(integer a)
{
    a.sign = -a.sign;
    return a;
}

static integer add(integer a, integer b)
{
    if (!a.sign) return b;
    if (!b.sign) return a;
    if (a.used < b.used) return add(b, a);
    if (a.sign == b.sign) {
        uint32_t carry = 0;
        for (int i = 0; i < a.used; ++i) {
            uint32_t x = a.v[i] + b.v[i] + carry;
            carry = x >= BASE;
            a.v[i] = x - carry * BASE;
        }
        if (carry) a.v[a.used++] = carry;
        return a;
    }
    if (a.used == b.used) {
        int i = a.used - 1;
        while (i >= 0 && a.v[i] == b.v[i]) --i;
        if (i < 0) return small(0);
        if (a.v[i] < b.v[i]) return add(b, a);
    }
    uint32_t borrow = 0;
    for (int i = 0; i < a.used; ++i) {
        uint32_t d = b.v[i] + borrow;
        borrow = a.v[i] < d;
        a.v[i] = a.v[i] + borrow * BASE - d;
    }
    while (!a.v[a.used - 1]) --a.used;
    return a;
}

static integer mul(integer a, integer b)
{
    integer p = {0};
    if (!a.sign || !b.sign) return p;
    p.sign = a.sign * b.sign;
    for (int i = 0; i < a.used; ++i) {
        uint64_t carry = 0;
        for (int j = 0; j < b.used; ++j) {
            uint64_t x = (uint64_t)a.v[i] * b.v[j] + p.v[i+j] + carry;
            p.v[i+j] = x % BASE;
            carry = x / BASE;
        }
        p.v[i + b.used] = (uint32_t)carry;
    }
    p.used = a.used + b.used;
    if (!p.v[p.used-1]) --p.used;
    return p;
}

static int read_values(integer a[], const char *const text[], int count)
{
    if (!text) return 0;
    for (int i = 0; i < count; ++i) {
        const char *s = text[i];
        if (!s) return 0;
        int negative = *s == '-';
        s += negative;
        if (!*s || (*s == '0' && (negative || s[1]))) return 0;
        a[i] = small(0);
        for (int j = 0; s[j]; ++j) {
            if (j >= 72 || s[j] < '0' || s[j] > '9') return 0;
            a[i] = add(mul(a[i], small(10)), small((unsigned)(s[j] - '0')));
        }
        if (negative) a[i] = neg(a[i]);
    }
    return 1;
}

static int parse(integer a[], const char *const text[], int n)
{
    return n >= 1 && n <= DEG && read_values(a, text, n + 1) && a[0].sign;
}

/* Expand along the last row. Each subset retains the indicated columns
 * and the first |subset| rows. The low contiguous masks are leading minors. */
static int minors(integer m[DEG][DEG], int n)
{
    integer dp[1 << DEG];
    dp[0] = small(1);
    for (unsigned mask = 1; mask < (1u << n); ++mask) {
        int row = -1;
        for (unsigned bits = mask; bits; bits &= bits - 1) ++row;
        integer sum = small(0);
        int sign = 1;
        for (int j = n - 1; j >= 0; --j) {
            if (!(mask & (1u << j))) continue;
            integer term = mul(m[row][j], dp[mask ^ (1u << j)]);
            sum = add(sum, sign > 0 ? term : neg(term));
            sign = -sign;
        }
        if (!(mask & (mask + 1)) && sum.sign <= 0) return sum.sign;
        dp[mask] = sum;
    }
    return 1;
}

int cert_schur(const char *const text[], int n)
{
    integer a[DEG+1], m[DEG][DEG];
    if (!parse(a, text, n)) return -2;
    /* Difference of lower triangular Toeplitz Gram matrices. */
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            integer v = small(0);
            for (int k = 0; k <= j; ++k) {
                v = add(v, mul(a[i-k], a[j-k]));
                v = add(v, neg(mul(a[n-i+k], a[n-j+k])));
            }
            m[i][j] = v;
            if (i != j) m[j][i] = v;
        }
    }
    return minors(m, n);
}

int cert_hurwitz(const char *const text[], int n)
{
    integer a[DEG+1], m[DEG][DEG];
    if (!parse(a, text, n) || a[0].sign < 0) return -2;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            int k = 2*j + 1 - i;
            m[i][j] = k >= 0 && k <= n ? a[k] : small(0);
        }
    }
    return minors(m, n);
}

int cert_tustin(const char *const analog[], const char *const digital[],
                int n, int num, int den)
{
    integer a[DEG+1], d[DEG+1];
    if (!parse(a, analog, n) || !parse(d, digital, n) || num <= 0 || den <= 0)
        return -2;
    /* Equality at n+1 integers proves the cleared polynomial identity.
     * Period num/den, x=z^-1. Evaluate num^n D(x) independently. */
    for (int x = 0; x <= n; ++x) {
        integer u = mul(small(2), small((unsigned)den));
        if (x) u = neg(mul(u, small((unsigned)(x-1))));
        integer v = mul(small((unsigned)num), small((unsigned)(1+x)));
        integer p = a[0], q = d[n], power = small(1);
        for (int i = 1; i <= n; ++i) {
            power = mul(power, v);
            p = add(mul(p, u), mul(a[i], power));
            q = add(mul(q, small((unsigned)x)), d[n-i]);
        }
        for (int i = 0; i < n; ++i) q = mul(q, small((unsigned)num));
        if (add(p, neg(q)).sign) return 0;
    }
    return 1;
}

int cert_reflections(const char *const text[], int n,
                     const char *const num[], const char *const den[])
{
    integer a[DEG+1], p[DEG], q[DEG], row[DEG+1], next[DEG+1];
    if (!parse(a, text, n) || !read_values(p, num, n) || !read_values(q, den, n))
        return -2;
    /* Products contain at most n + 1 input factors and 2^n summands. */
    row[0] = small(1);
    for (int j = 0; j < n; ++j) {
        if (q[j].sign <= 0) return -2;
        row[j+1] = small(0);
        for (int i = 0; i <= j+1; ++i)
            next[i] = add(mul(row[i], q[j]), mul(row[j+1-i], p[j]));
        for (int i = 0; i <= j+1; ++i) row[i] = next[i];
    }
    for (int i = 1; i <= n; ++i)
        if (add(mul(a[0], row[i]), neg(mul(a[i], row[0]))).sign) return 0;
    return 1;
}

int cert_response(const char *const at[], const char *const bt[], int n,
                  const char *const xt[], const char *const yt[], int length)
{
    integer a[DEG+1], b[DEG+1], x[32], y[32];
    if (length < 1 || length > 32 || !parse(a, at, n) || !read_values(b, bt, n+1) ||
        !read_values(x, xt, length) || !read_values(y, yt, length)) return -2;
    for (int t = 0; t < length; ++t) {
        integer residual = small(0);
        for (int i = 0; i <= n && i <= t; ++i) {
            residual = add(residual, mul(a[i], y[t-i]));
            residual = add(residual, neg(mul(b[i], x[t-i])));
        }
        if (residual.sign) return 0;
    }
    return 1;
}

int cert_bank(const char *const matrix[], const char *scale,
              const char *const xt[], const char *const yt[], int n)
{
    integer m[DEG*DEG], x[DEG], y[DEG], s;
    if (n < 1 || n > DEG || !read_values(m, matrix, n*n) ||
        !read_values(x, xt, n) || !read_values(y, yt, n) ||
        !read_values(&s, &scale, 1) || s.sign <= 0) return -2;
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j <= i; ++j) {
            integer dot = small(0);
            for (int k = 0; k < n; ++k)
                dot = add(dot, mul(m[i*n+k], m[j*n+k]));
            if (dot.sign != (i == j)) return 0;
        }
        integer residual = neg(mul(s, y[i]));
        for (int k = 0; k < n; ++k)
            residual = add(residual, mul(m[i*n+k], x[k]));
        if (residual.sign) return 0;
    }
    return 1;
}
