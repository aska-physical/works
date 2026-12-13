#include "wide.h"

#define BASE 1000000000

Big wide(I x) {
    Big b = {0};
    x = qi(x).n;
    b.sign = (x > 0) - (x < 0);
    if (x < 0) x = -x;
    while (x) {
        b.digit[b.len++] = (uint32_t)(x % BASE);
        x /= BASE;
    }
    return b;
}

Big opposite(Big x) {
    x.sign = -x.sign;
    return x;
}

static int magnitude(const Big *a, const Big *b) {
    if (a->len != b->len) return a->len > b->len ? 1 : -1;
    for (int i = a->len - 1; i >= 0; --i)
        if (a->digit[i] != b->digit[i]) return a->digit[i] > b->digit[i] ? 1 : -1;
    return 0;
}

int compare(Big x, Big y) {
    if (x.sign != y.sign) return x.sign > y.sign ? 1 : -1;
    return x.sign * magnitude(&x, &y);
}

Big plus(Big x, Big y) {
    if (x.sign == 0) return y;
    if (y.sign == 0) return x;
    if (magnitude(&x, &y) < 0) return plus(y, x);
    int carry = 0;
    for (int i = 0; i < x.len; ++i) {
        /* Two digits and one carry lie strictly between -2B and 2B. */
        int z = (int)x.digit[i] + carry;
        if (i < y.len) z += x.sign * y.sign * (int)y.digit[i];
        carry = (z >= BASE) - (z < 0);
        x.digit[i] = (uint32_t)(z - carry * BASE);
    }
    if (carry) {
        check(carry == 1 && x.len < LIMBS, "wide sum capacity");
        x.digit[x.len++] = 1;
    }
    while (x.len && x.digit[x.len-1] == 0) --x.len;
    if (x.len == 0) x.sign = 0;
    return x;
}

Big times(Big x, Big y) {
    if (!x.sign || !y.sign) return wide(0);
    check(x.len + y.len <= LIMBS, "wide product capacity");
    Big z = {.sign = x.sign*y.sign, .len = x.len+y.len};
    for (int i = 0; i < x.len; ++i) {
        I carry = 0;
        for (int j = 0; j < y.len; ++j) {
            I p = checked_mul(x.digit[i], y.digit[j]);
            I s = checked_add(checked_add(p, carry), z.digit[i+j]);
            z.digit[i+j] = (uint32_t)(s % BASE);
            carry = s / BASE;
        }
        z.digit[i+y.len] = (uint32_t)carry;
    }
    if (z.digit[z.len-1] == 0) --z.len;
    return z;
}
