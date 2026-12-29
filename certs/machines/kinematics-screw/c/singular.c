#include "exact.h"

/* One Plücker column. For an arm, a = omega and b = p x omega.
   For the platform, a = moment and b = force. */
static void line(Mat *m, int j, Vec a, Vec b) {
    check(zero(dot(a, b)), "line moment");
    for (int i = 0; i < 3; ++i) {
        m->a[i][j] = a.x[i];
        m->a[i + 3][j] = b.x[i];
    }
}

static Vec mix(Q a, Vec u, Q b, Vec v) {
    return vadd(scale(a, u), scale(b, v));
}

/* Build the radial, elbow and wrist bases explicitly in space coordinates. */
static Mat arm(const Q *x, int *kind, Q *expected) {
    Q c[7], s[7];
    for (int i = 1; i <= 6; ++i)
        cs(x[i], &c[i], &s[i]);
    Q c23 = sub(mul(c[2], c[3]), mul(s[2], s[3]));
    Q s23 = add(mul(s[2], c[3]), mul(c[2], s[3]));
    Vec up = vec(z(0), z(0), z(1));
    Vec radial = vec(c[1], s[1], z(0)), y = cross(up, radial);
    Vec shoulder = scale(z(2), up);
    Vec elbow = vadd(shoulder, scale(z(3), mix(c[2], radial, neg(s[2]), up)));
    Vec x3 = mix(c23, radial, neg(s23), up);
    Vec wrist = vadd(elbow, scale(z(4), x3));
    Vec z4 = cross(x3, y);
    Vec x4 = mix(c[4], x3, s[4], y), y5 = cross(z4, x4);
    Vec z6 = mix(s[5], x4, c[5], z4), x5 = cross(y5, z6);
    Vec x6 = mix(c[6], x5, s[6], y5), y6 = cross(z6, x6);
    Vec tool[] = {x6, y6, z6, wrist};
    for (int j = 0; j < 4; ++j)
        for (int i = 0; i < 3; ++i)
            check(eq(tool[j].x[i], x[7 + 4*i + j]), "tool pose");

    Mat jac = mat(6, 6);
    line(&jac, 0, up, vec(z(0), z(0), z(0)));
    line(&jac, 1, y, cross(shoulder, y));
    line(&jac, 2, y, cross(elbow, y));
    line(&jac, 3, z4, cross(wrist, z4));
    line(&jac, 4, y5, cross(wrist, y5));
    line(&jac, 5, z6, cross(wrist, z6));

    Q radius = dot(wrist, radial);
    int overhead = zero(radius), extended = zero(s[3]), aligned = zero(s[5]);
    check(overhead + extended + aligned <= 1, "combined arm singularity");
    *kind = 3*overhead + 2*extended + aligned;
    *expected = mul(mul(z(12), radius), mul(s[3], s[5]));
    return jac;
}

/* The local platform coordinates below have a common denominator 5.
   Each moment uses the moving endpoint instead of the base endpoint. */
static Mat platform(const Q *x, int *kind, Q *expected) {
    static const int base[6][2] = {{5,0}, {3,4}, {-3,4}, {-5,0}, {-3,-4}, {3,-4}};
    static const int top[6][2] = {{60,25}, {56,33}, {-56,33},
                                  {-60,25}, {-16,-63}, {16,-63}};
    Mat g = mat(6, 6);
    Q c, s;
    cs(x[1], &c, &s);
    for (int i = 0; i < 6; ++i) {
        Vec b = vec(z(base[i][0]), z(base[i][1]), z(0));
        Q u = q(top[i][0], 5), v = q(top[i][1], 5);
        Vec p = vec(sub(mul(c, u), mul(s, v)), add(mul(s, u), mul(c, v)), z(6));
        Vec force = vsub(p, b);
        line(&g, i, cross(p, force), force);
    }
    *kind = zero(c);
    *expected = mul(z(-176947200), c);
    if (*kind) {
        Vec omega = vec(x[45], x[46], x[47]), v = vec(x[48], x[49], x[50]);
        check(veq(omega, vec(z(0), z(0), z(1))) && veq(v, scale(mul(z(-10), s), omega)),
              "platform free twist");
    }
    return g;
}

void singular(const char *tag, const Q *x, int n) {
    Q expected;
    int kind;
    Mat jac;
    if (strcmp(tag, "arm") == 0) {
        check(n == 68, "arm arity");
        jac = arm(x, &kind, &expected);
    } else {
        check(strcmp(tag, "platform") == 0 && n == 51, "platform arity");
        jac = platform(x, &kind, &expected);
    }
    check(eq(x[0], z(kind)), "singularity classification");
    check(meq(jac, readmat(x + n - 49, 6, 6)), "geometric Jacobian");
    Q determinant = det(jac);
    check(eq(determinant, x[n - 13]) && eq(determinant, expected), "determinant witness");
    check(zero(determinant) == (kind != 0), "singular determinant");
    check(rank(jac) == (kind ? 5 : 6), "Jacobian rank");
    Mat right = readmat(x + n - 12, 6, 1), left = readmat(x + n - 6, 6, 1);
    if (kind) {
        Mat zero_column = mat(6, 1);
        check(!meq(right, zero_column) && meq(mm(jac, right), zero_column),
              "right null vector");
        check(!meq(left, zero_column) && meq(mm(transpose(jac), left), zero_column),
              "left null vector");
    } else {
        const int target[] = {1, 2, -1, -2, 3, 4};
        for (int i = 0; i < 6; ++i)
            check(eq(left.a[i][0], z(target[i])), "regular target");
        Mat inverse = inv(jac);
        check(meq(mm(jac, inverse), eye(6)) && meq(mm(inverse, jac), eye(6)),
              "Jacobian inverse");
        check(meq(mm(jac, right), left) && meq(mm(inverse, left), right), "regular solve");
    }
}
