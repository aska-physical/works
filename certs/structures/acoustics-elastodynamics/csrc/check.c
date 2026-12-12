#include "check.h"

/* Expand along the last row. At most 6! * 100^6 or 3! * 90000^3
 * bounds every absolute partial sum, including indefinite matrices. */
static int64_t det(const int64_t *m, int stride, int size, unsigned cols)
{
    if (!size)
        return 1;
    int sign = size % 2 ? 1 : -1;
    int64_t value = 0;
    for (int j = 0; j < stride; ++j) {
        unsigned mask = 1u << j;
        if (cols & mask) {
            int64_t entry = m[(size - 1) * stride + j];
            if (entry)
                value += sign * entry * det(m, stride, size - 1, cols ^ mask);
            sign = -sign;
        }
    }
    return value;
}

int ev_minors(const int64_t *c, const int64_t *n,
              int64_t *gamma, int64_t *cm, int64_t *gm)
{
    if (!c || !n || !gamma || !cm || !gm || !(n[0] || n[1] || n[2]))
        return 0;
    for (int i = 0; i < 3; ++i)
        if (n[i] < -10 || n[i] > 10)
            return 0;
    for (int i = 0; i < 36; ++i)
        if (c[i] < -100 || c[i] > 100 || c[i] != c[6*(i%6) + i/6])
            return 0;

    /* B maps a displacement amplitude to an engineering strain. */
    const int64_t x = n[0], y = n[1], z = n[2];
    const int64_t b[6][3] = {
        {x,0,0}, {0,y,0}, {0,0,z}, {0,z,y}, {z,0,x}, {y,x,0}
    };
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            int64_t v = 0;
            for (int k = 0; k < 6; ++k)
                for (int l = 0; l < 6; ++l)
                    v += b[k][i] * c[6*k+l] * b[l][j];
            gamma[3*i+j] = v;
        }
    for (int k = 1; k <= 6; ++k)
        cm[k-1] = det(c, 6, k, (1u << k) - 1);
    for (int k = 1; k <= 3; ++k)
        gm[k-1] = det(gamma, 3, k, (1u << k) - 1);
    return 1;
}

/* Unsigned radix 2^14. Each product has at most 184 bits. A limb times
 * a factor <= 2^49, including carry, fits in 63 bits. */
enum { DIGITS = 14 };
typedef struct { uint64_t d[DIGITS]; } number;

static void add_term(number *sum, uint64_t coeff, uint64_t x, uint64_t y, uint64_t z)
{
    const uint64_t factors[] = {coeff, x, y, z};
    number t = {{1}};
    for (int j = 0; j < 4; ++j) {
        uint64_t carry = 0;
        for (int i = 0; i < DIGITS; ++i) {
            uint64_t v = t.d[i]*factors[j] + carry;
            t.d[i] = v & 16383;
            carry = v >> 14;
        }
    }
    uint64_t carry = 0;
    for (int i = 0; i < DIGITS; ++i) {
        uint64_t v = sum->d[i] + t.d[i] + carry;
        sum->d[i] = v & 16383;
        carry = v >> 14;
    }
}

static int sign_at(int64_t p, int64_t q, uint64_t x)
{
    const uint64_t d = UINT64_C(1) << 49;
    number pos = {{0}}, neg = {{0}};
    /* Evaluate 2(q-p) d^3 P(x/d) by comparing nonnegative sums. */
    add_term(&pos, 2*(q-p), x, x, x);
    add_term(&pos, 16*(2*q-p), x, d, d);
    add_term(&neg, 16*(q-p), x, x, d);
    add_term(&neg, 16*q, d, d, d);
    for (int i = DIGITS - 1; i >= 0; --i)
        if (pos.d[i] != neg.d[i])
            return pos.d[i] > neg.d[i] ? 1 : -1;
    return 0;
}

int ev_rayleigh(int64_t p, int64_t q, int64_t lo, int64_t hi)
{
    if (q <= 0 || q > 1000000000 || p <= -q || p > (q-1)/2 ||
        lo <= 0 || hi <= lo || hi >= (INT64_C(1) << 49) || hi-lo != 2)
        return 0;
    /* r=t/(1+t): the transformed cubic has signs +,?,−,− in
     * descending degree for every admissible p/q, hence one positive root. */
    return sign_at(p, q, lo) < 0 && sign_at(p, q, hi) > 0;
}

int ev_scattering(int64_t z1, int64_t z2, const int64_t *layers, int count,
                  const int64_t *a, int64_t d)
{
    if (z1 < 1 || z1 > 10 || z2 < 1 || z2 > 10 || count < 0 || count > 3 ||
        !a || (count && !layers) || d < 1 || d > 1000000)
        return 0;
    for (int i = 0; i < 4; ++i)
        if (a[i] < -1000000 || a[i] > 1000000)
            return 0;
    if (z2*(a[0]*a[0] + a[1]*a[1]) + z1*(a[2]*a[2] + a[3]*a[3]) != z2*d*d)
        return 0;
    /* Track pressure and particle velocity multiplied by scale*d.
     * Even including exit impedance: 2e7 * 1430^3 * 10 < INT64_MAX. */
    int64_t scale = z1;
    int64_t pr = z1*(d+a[0]), pi = z1*a[1], ur = d-a[0], ui = -a[1];
    for (int i = 0; i < count; ++i, layers += 4) {
        int64_t z = layers[0], c = layers[1], s = layers[2], den = layers[3];
        if (z < 1 || z > 10 || den < 1 || den > 13 ||
            c < -den || c > den || s < -den || s > den || c*c + s*s != den*den)
            return 0;
        int64_t r = z*(c*pr - z*s*ui), im = z*(c*pi + z*s*ur);
        ur = z*c*ur - s*pi;
        ui = z*c*ui + s*pr;
        pr = r;
        pi = im;
        scale *= z*den;
    }
    return pr == scale*a[2] && pi == scale*a[3] && z2*ur == pr && z2*ui == pi;
}
