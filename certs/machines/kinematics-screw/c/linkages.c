#include "exact.h"

static void planar(const Q *x)
{
    const Q *length = x + 2, *p = x + 6;
    check(zero(p[0]) && zero(p[1]) && eq(p[6], length[3]) && zero(p[7]),
          "fixed bar");

    int shortest = 0, longest = 0, straight = 1;
    Q perimeter = z(0);
    Mat jac = mat(2, 3);
    for (int i = 0; i < 4; ++i) {
        int j = (i + 1) % 4;
        Q dx = sub(p[2*j], p[2*i]), dy = sub(p[2*j+1], p[2*i+1]);
        check(cmp(length[i], z(0)) > 0 &&
              eq(add(mul(dx, dx), mul(dy, dy)), mul(length[i], length[i])),
              "planar length");
        if (i < 3) {
            jac.a[0][i] = neg(dy);
            jac.a[1][i] = dx;
        }
        if (!zero(dy)) straight = 0;
        if (cmp(length[i], length[shortest]) < 0) shortest = i;
        if (cmp(length[i], length[longest]) > 0) longest = i;
        perimeter = add(perimeter, length[i]);
    }
    check(cmp(perimeter, mul(z(2), length[longest])) > 0, "nondegenerate four-bar");
    int sign = cmp(mul(z(2), add(length[shortest], length[longest])), perimeter);
    int kind = sign > 0 ? 5 : sign == 0 ? 4 :
               shortest == 3 ? 2 : shortest == 1 ? 3 : 1;
    check(eq(x[0], z(kind)), "Grashof class");
    int r = rank(jac);
    check(eq(x[1], z(r)) && r == (straight ? 1 : 2), "planar rank");
}

/* Factor the DH update into Rz and the common-normal translation and twist. */
static Mat append_link(Mat frame, Q joint, Q length, Q skew, int reverse)
{
    Mat spin = eye(4), link = eye(4);
    Q c, s;
    cs(joint, &c, &s);
    spin.a[0][0] = spin.a[1][1] = c;
    spin.a[1][0] = s;
    spin.a[0][1] = neg(s);
    cs(skew, &c, &s);
    if (reverse) {
        c = neg(c);
        s = neg(s);
    }
    link.a[0][3] = length;
    link.a[1][1] = link.a[2][2] = c;
    link.a[2][1] = s;
    link.a[1][2] = neg(s);
    return mm(mm(frame, spin), link);
}

static void bennett(const Q *x, int broken)
{
    Q u = x[0], v = x[1], t1 = x[2], t2 = x[3], a = x[4], b = x[5];
    check(eq(t1, q(1, 3)) && eq(t2, q(1, 2)) && eq(a, z(3)), "Bennett geometry");
    check(eq(sub(b, z(4)), q(broken, 1000)), "Bennett opposite links");
    check(eq(x[6], z(6 * (4 - 1) - 5 * 4)) && eq(x[6], z(-2)), "Gruebler count");
    check(eq(mul(mul(u, v), sub(t1, t2)), add(t1, t2)), "Bennett half-angle relation");

    Q s1, s2, sv, c;
    cs(t1, &c, &s1);
    cs(t2, &c, &s2);
    cs(v, &c, &sv);
    check(eq(divide(s1, a), divide(s2, b)) == !broken, "Bennett skew ratio");

    Mat frame = eye(4), jac = mat(6, 4), minor = mat(3, 3);
    for (int i = 0; i < 4; ++i) {
        Vec w = vec(frame.a[0][2], frame.a[1][2], frame.a[2][2]);
        Vec p = vec(frame.a[0][3], frame.a[1][3], frame.a[2][3]);
        Vec moment = cross(p, w);
        for (int j = 0; j < 3; ++j) {
            jac.a[j][i] = w.x[j];
            jac.a[j+3][i] = moment.x[j];
            if (i < 3) minor.a[j][i] = w.x[j];
        }
        int k = i % 2;
        frame = append_link(frame, x[k], x[k+4], x[k+2], k == 0);
    }
    check(meq(frame, eye(4)) == !broken, "Bennett closure");
    for (int j = 0; j < 3; ++j) {
        check(eq(frame.a[j][3], x[j+11]), "Bennett residual");
        for (int i = 0; i < 3; ++i)
            check(eq(frame.a[j][i], z(i == j)), "Bennett rotation");
    }
    check(!zero(x[8]) && eq(det(minor), x[8]) && eq(x[8], neg(mul(s1, mul(s2, sv)))),
          "Bennett angular minor");
    int r = rank(jac);
    check(r == (broken ? 4 : 3) && eq(x[7], z(r)), "Bennett rank");

    /* u v = constant implies dv/du = -v/u. Convert both rates to angles. */
    check(eq(mul(x[9], add(z(1), mul(u, u))), z(2)) &&
          eq(mul(mul(x[10], u), add(z(1), mul(v, v))), mul(z(-2), v)),
          "Bennett rates");
    int moving = 0;
    for (int i = 0; i < 6; ++i) {
        Q rate = z(0);
        for (int j = 0; j < 4; ++j)
            rate = add(rate, mul(jac.a[i][j], x[9 + j % 2]));
        if (!zero(rate)) moving = 1;
    }
    check(moving == broken, "Bennett tangent");
}

void linkages(const char *tag, const Q *x, int n)
{
    check(n == 14, "linkage fields");
    if (strcmp(tag, "planar") == 0) {
        planar(x);
    } else {
        int broken = strcmp(tag, "broken") == 0;
        check(broken || strcmp(tag, "bennett") == 0, "linkage tag");
        bennett(x, broken);
    }
}
