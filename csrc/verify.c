/* Exact checker for regular chains. Frame columns and displaced joint axes
 * suffice here. The checker does not read DH or screw-axis parameters. */
#include <stdbool.h>
#include <stddef.h>

/* Reduced fractions with a positive denominator. Denominator zero is
 * sticky on overflow and fails all comparisons, even against itself. */
typedef __int128 Integer;
typedef struct { Integer num, den; } Rat;
static const Rat zero = {0, 1}, one = {1, 1}, invalid = {0, 0};

static Integer gcd(Integer a, Integer b)
{
    /* b is positive. Even the most negative numerator gives a remainder
     * of magnitude strictly below b, so its negation is representable. */
    while (b != 0) {
        Integer r = a % b;
        a = b;
        b = r < 0 ? -r : r;
    }
    return a;
}

static bool equal(Rat a, Rat b)
{
    return a.den && a.den == b.den && a.num == b.num;
}

static Rat neg(Rat a)
{
    if (__builtin_sub_overflow(0, a.num, &a.num))
        return invalid;
    return a;
}

static Rat add(Rat a, Rat b)
{
    if (!a.den || !b.den)
        return invalid;
    Integer g = gcd(a.den, b.den), left, right, num, den;
    if (__builtin_mul_overflow(a.num, b.den / g, &left) ||
        __builtin_mul_overflow(b.num, a.den / g, &right) ||
        __builtin_add_overflow(left, right, &num))
        return invalid;
    Integer common = gcd(num, g);
    if (__builtin_mul_overflow(a.den / g, b.den / common, &den))
        return invalid;
    return (Rat){num / common, den};
}

static Rat mul(Rat a, Rat b)
{
    if (!a.den || !b.den)
        return invalid;
    Integer g = gcd(a.num, b.den), h = gcd(b.num, a.den), num, den;
    if (__builtin_mul_overflow(a.num / g, b.num / h, &num) ||
        __builtin_mul_overflow(a.den / h, b.den / g, &den))
        return invalid;
    return (Rat){num, den};
}

static Rat square(Rat a)
{
    return mul(a, a);
}

static bool decimal(const char **text, Integer *value)
{
    const char *p = *text;
    if (*p < '1' || *p > '9')
        return false;
    Integer v = 0;
    do {
        if (__builtin_mul_overflow(v, 10, &v) ||
            __builtin_add_overflow(v, *p - '0', &v))
            return false;
        ++p;
    } while (*p >= '0' && *p <= '9');
    *text = p;
    *value = v;
    return true;
}

static Rat parse(const char *s)
{
    if (!s)
        return invalid;
    if (*s == '0' && s[1] == '\0')
        return zero;
    bool negative = *s == '-';
    if (negative)
        ++s;
    Rat value = one;
    if (!decimal(&s, &value.num))
        return invalid;
    if (*s == '/') {
        ++s;
        if (!decimal(&s, &value.den) || value.den == 1 ||
            gcd(value.num, value.den) != 1)
            return invalid;
    }
    if (*s != '\0')
        return invalid;
    return negative ? neg(value) : value;
}

typedef struct { Rat v[3]; } Vector;

static Vector combine(Rat a, Vector u, Rat b, Vector v)
{
    Vector out;
    for (int i = 0; i < 3; ++i)
        out.v[i] = add(mul(a, u.v[i]), mul(b, v.v[i]));
    return out;
}

static void spin(Vector *u, Vector *v, Rat cosine, Rat sine)
{
    Vector first = combine(cosine, *u, sine, *v);
    *v = combine(neg(sine), *u, cosine, *v);
    *u = first;
}

/* Cauchy-Binet over every maximal column subset. The entry for a k-column
 * subset is a determinant using the first k task rows. Expand along row k
 * from right to left, so the first cofactor always has positive sign. */
static Rat manipulability(unsigned n, Rat jac[6][7], Rat normal[7])
{
    unsigned task = n < 6 ? n : 6;
    Rat minors[1 << 7], total = zero;
    minors[0] = one;
    for (unsigned subset = 1; subset < (1u << n); ++subset) {
        unsigned k = (unsigned)__builtin_popcount(subset);
        if (k > task)
            continue;
        Rat det = zero;
        bool positive = true;
        for (unsigned j = n; j > 0; --j) {
            unsigned bit = 1u << (j - 1);
            if (subset & bit) {
                Rat term = mul(jac[k - 1][j - 1], minors[subset ^ bit]);
                det = add(det, positive ? term : neg(term));
                positive = !positive;
            }
        }
        minors[subset] = det;
        if (k == task)
            total = add(total, square(det));
    }
    if (n == 7) {
        for (unsigned j = 0; j < 7; ++j) {
            Rat minor = minors[127u ^ (1u << j)];
            normal[j] = j % 2 ? neg(minor) : minor;
        }
    }
    return total;
}

/* For 6 × 7 full row rank, the signed maximal minors form a null vector
 * v with vᵀv = w². Certify P = vvᵀ/w² and motion = P rates without inversion. */
static bool projection(Rat jac[6][7], const Rat v[7], Rat w2,
                       const Rat *rates, const Rat *projector)
{
    const Rat *motion = projector + 49;
    Rat component = zero;
    for (int i = 0; i < 7; ++i)
        component = add(component, mul(v[i], rates[i]));
    if (component.num == 0)
        return false;
    for (int i = 0; i < 6; ++i) {
        Rat velocity = zero;
        for (int j = 0; j < 7; ++j)
            velocity = add(velocity, mul(jac[i][j], v[j]));
        if (!equal(velocity, zero))
            return false;
    }
    for (int i = 0; i < 7; ++i) {
        for (int j = 0; j < 7; ++j)
            if (!equal(mul(w2, projector[7*i+j]), mul(v[i], v[j])))
                return false;
        if (!equal(mul(w2, motion[i]), mul(v[i], component)))
            return false;
    }
    return true;
}

enum { MAX_FIELDS = 10*7 + 26 + 56 };

/* NUL-terminated canonical rational fields in row-major order
 * q[n][2], pose[3][4], J[6][n], wrench[6], tau[n], w2, rates[n], twist[6],
 * power, then target position (2R,3R), pose (6R) or projector and motion (7R).
 * Return zero only if every field passes. */
int verify_chain(unsigned n, size_t count, const char *const fields[])
{
    unsigned extra = n == 7 ? 56 : n == 6 ? 12 : 3;
    if ((n != 2 && n != 3 && n != 6 && n != 7) || count != 10*n + 26 + extra || !fields)
        return 1;
    Rat input[MAX_FIELDS];
    for (size_t i = 0; i < count; ++i) {
        input[i] = parse(fields[i]);
        if (!input[i].den)
            return 2;
    }
    const Rat *q = input;
    const Rat *pose = q + 2*n;
    const Rat *expected_j = pose + 12;
    const Rat *wrench = expected_j + 6*n;
    const Rat *tau = wrench + 6;
    const Rat *rates = tau + n + 1;
    const Rat *twist = rates + n;
    const Rat *tail = twist + 7;

    Vector x = {{one, zero, zero}}, y = {{zero, one, zero}}, z = {{zero, zero, one}};
    Vector p = {{zero, zero, n == 2 ? zero : one}};
    Vector axes[7], origins[7];
    for (unsigned i = 0; i < n; ++i) {
        Rat c = q[2*i], s = q[2*i + 1];
        if (!equal(add(square(c), square(s)), one))
            return 3;
        origins[i] = p;
        if (n == 2 || i == 0 || i == 3 || i == 5) {
            axes[i] = z;
            spin(&x, &y, c, s);
        } else {
            /* Only the middle joint of the wrist uses positive local Y. */
            axes[i] = y;
            if (i != 4) {
                for (int k = 0; k < 3; ++k)
                    axes[i].v[k] = neg(y.v[k]);
                s = neg(s);
            }
            spin(&z, &x, c, s);
        }

        if (n == 2 || i == 1 || i == 2) {
            int length = i == (n == 2 ? 0u : 1u) ? 3 : 2;
            p = combine(one, p, (Rat){length, 1}, x);
        } else if (i == 5) {
            p = combine(one, p, (Rat){1, 2}, z);
        } else if (i == 6) {
            p = combine(one, p, one, x);
        }
    }
    for (int k = 0; k < 3; ++k) {
        if (!equal(x.v[k], pose[4*k]) || !equal(y.v[k], pose[4*k+1]) ||
            !equal(z.v[k], pose[4*k+2]) || !equal(p.v[k], pose[4*k+3]))
            return 4;
    }

    Rat jac[6][7];
    for (unsigned i = 0; i < n; ++i) {
        Vector r = combine(one, p, neg(one), origins[i]);
        for (int k = 0; k < 3; ++k) {
            int a = (k + 1) % 3, b = (k + 2) % 3;
            jac[k][i] = add(mul(axes[i].v[a], r.v[b]), neg(mul(axes[i].v[b], r.v[a])));
            jac[k+3][i] = axes[i].v[k];
        }
        Rat effort = zero;
        for (unsigned k = 0; k < 6; ++k) {
            if (!equal(jac[k][i], expected_j[k*n + i]))
                return 5;
            effort = add(effort, mul(wrench[k], jac[k][i]));
        }
        if (!equal(effort, tau[i]))
            return 6;
    }
    Rat normal[7], w2 = manipulability(n, jac, normal);
    if (w2.num <= 0 || !equal(w2, tau[n]))
        return 7;
    Rat task_power = zero, joint_power = zero;
    for (int k = 0; k < 6; ++k) {
        Rat velocity = zero;
        for (unsigned i = 0; i < n; ++i)
            velocity = add(velocity, mul(jac[k][i], rates[i]));
        if (!equal(velocity, twist[k]))
            return 8;
        task_power = add(task_power, mul(velocity, wrench[k]));
    }
    for (unsigned i = 0; i < n; ++i)
        joint_power = add(joint_power, mul(tau[i], rates[i]));
    if (!equal(task_power, joint_power) || !equal(task_power, twist[6]))
        return 8;
    if (n == 7)
        return projection(jac, normal, w2, rates, tail) ? 0 : 9;
    for (unsigned i = 0; i < extra; ++i)
        if (!equal(tail[i], n == 6 ? pose[i] : p.v[i]))
            return 9;
    return 0;
}

#ifdef VERIFY_MAIN
/* Exercise the same checker in a standalone sanitizer executable. Each test
 * line starts with one digit for n, followed by tab-separated fields. */
#include <stdio.h>
#include <string.h>

int main(void)
{
    char line[16384];
    while (fgets(line, sizeof line, stdin)) {
        size_t length = strlen(line);
        if (length < 3 || line[length-1] != '\n' ||
            line[0] < '0' || line[0] > '9' || line[1] != '\t')
            return 1;
        line[length-1] = '\0';
        const char *fields[MAX_FIELDS];
        size_t count = 0;
        char *next = line + 2;
        while (next) {
            if (count >= sizeof fields / sizeof *fields)
                return 1;
            fields[count++] = next;
            next = strchr(next, '\t');
            if (next)
                *next++ = '\0';
        }
        printf("%d\n", verify_chain((unsigned)(line[0] - '0'), count, fields));
    }
    return ferror(stdin) || ferror(stdout);
}
#endif
