#include "exact.h"

/* Use the symmetric range so that absolute value is always representable. */
static I minus(I a) {
    I r;
    check(!__builtin_sub_overflow((I)0, a, &r), "negation overflow");
    return r;
}
static I product(I a, I b) {
    I r;
    check(!__builtin_mul_overflow(a, b, &r), "multiplication overflow");
    return r;
}
static I sum(I a, I b) {
    I r;
    check(!__builtin_add_overflow(a, b, &r), "addition overflow");
    return r;
}
static I gcd(I a, I b) {
    if (a < 0) a = minus(a);
    if (b < 0) b = minus(b);
    while (b) {
        I t = a % b;
        a = b;
        b = t;
    }
    return a;
}
Q q(I n, I d) {
    check(d != 0, "zero denominator");
    if (d < 0) { n = minus(n); d = minus(d); }
    I g = gcd(n, d);
    return (Q){n/g, d/g};
}
Q z(I n) { return q(n, 1); }
Q neg(Q a) { return (Q){minus(a.n), a.d}; }
int eq(Q a, Q b) { return a.n == b.n && a.d == b.d; }
int zero(Q a) { return a.n == 0; }
Q add(Q a, Q b) {
    I g = gcd(a.d, b.d);
    return q(sum(product(a.n, b.d/g), product(b.n, a.d/g)), product(a.d/g, b.d));
}
Q sub(Q a, Q b) { return add(a, neg(b)); }
Q mul(Q a, Q b) {
    I g = gcd(a.n, b.d), h = gcd(b.n, a.d);
    return q(product(a.n/g, b.n/h), product(a.d/h, b.d/g));
}
Q divide(Q a, Q b) { return mul(a, q(b.d, b.n)); }
int cmp(Q a, Q b) {
    I n = sub(a,b).n;
    return (n > 0) - (n < 0);
}
void cs(Q t, Q *cosine, Q *sine) {
    Q u = mul(t,t), d = add(z(1),u);
    *cosine = divide(sub(z(1),u),d);
    *sine = divide(add(t,t),d);
}
Vec vec(Q a, Q b, Q c) { return (Vec){{a,b,c}}; }
Vec vadd(Vec a, Vec b) {
    for (int i=0; i<3; ++i) a.x[i] = add(a.x[i],b.x[i]);
    return a;
}
Vec vsub(Vec a, Vec b) { return vadd(a,scale(z(-1),b)); }
Vec scale(Q s, Vec a) {
    for (int i=0; i<3; ++i) a.x[i] = mul(s,a.x[i]);
    return a;
}
Vec cross(Vec a, Vec b) {
    Vec r;
    for (int i=0; i<3; ++i) {
        int j = (i+1)%3, k = (i+2)%3;
        r.x[i] = sub(mul(a.x[j],b.x[k]),mul(a.x[k],b.x[j]));
    }
    return r;
}
Q dot(Vec a, Vec b) {
    Q s = z(0);
    for (int i=0; i<3; ++i) s = add(s,mul(a.x[i],b.x[i]));
    return s;
}
int veq(Vec a, Vec b) {
    for (int i=0; i<3; ++i) if (!eq(a.x[i],b.x[i])) return 0;
    return 1;
}

Mat mat(int r, int c) {
    check(r >= 0 && r <= 6 && c >= 0 && c <= 6, "matrix size");
    Mat m = {.r=r, .c=c};
    for (int i=0; i<r; ++i)
        for (int j=0; j<c; ++j) m.a[i][j] = z(0);
    return m;
}
Mat eye(int n) {
    Mat a = mat(n,n);
    for (int i=0; i<n; ++i) a.a[i][i] = z(1);
    return a;
}
Mat readmat(const Q *x, int r, int c) {
    Mat a = mat(r,c);
    for (int i=0; i<r; ++i)
        for (int j=0; j<c; ++j) a.a[i][j] = *x++;
    return a;
}
Mat transpose(Mat a) {
    Mat b = mat(a.c,a.r);
    for (int i=0; i<a.r; ++i)
        for (int j=0; j<a.c; ++j) b.a[j][i] = a.a[i][j];
    return b;
}
int meq(Mat a, Mat b) {
    if (a.r != b.r || a.c != b.c) return 0;
    for (int i=0; i<a.r; ++i)
        for (int j=0; j<a.c; ++j)
            if (!eq(a.a[i][j], b.a[i][j])) return 0;
    return 1;
}
Mat mm(Mat a, Mat b) {
    check(a.c == b.r, "matrix product shape");
    Mat r = mat(a.r,b.c);
    for (int i=0; i<a.r; ++i)
        for (int k=0; k<a.c; ++k) if (!zero(a.a[i][k]))
            for (int j=0; j<b.c; ++j)
                r.a[i][j] = add(r.a[i][j],mul(a.a[i][k],b.a[k][j]));
    return r;
}
static void swap(Mat *a, int i, int j) {
    for (int k=0; k<a->c; ++k) {
        Q t = a->a[i][k];
        a->a[i][k] = a->a[j][k];
        a->a[j][k] = t;
    }
}
Q det(Mat m) {
    check(m.r == m.c && m.r > 0, "determinant shape");
    int n = m.r, sign = 1;
    Q last = z(1);
    for (int k=0; k<n-1; ++k) {
        int i = k;
        while (i<n && zero(m.a[i][k])) ++i;
        if (i == n) return z(0);
        if (i != k) { swap(&m,i,k); sign = -sign; }
        Q p = m.a[k][k];
        for (i=k+1; i<n; ++i)
            for (int j=k+1; j<n; ++j)
                m.a[i][j] = divide(sub(mul(p,m.a[i][j]),mul(m.a[i][k],m.a[k][j])),last);
        last = p;
    }
    return mul(z(sign),m.a[n-1][n-1]);
}

/* Track row operations on an optional identity block for inversion. */
static int reduce(Mat *a, int pivots[6], Mat *ops) {
    int k = 0;
    Mat *blocks[] = {a, ops};
    for (int j=0; j<a->c && k<a->r; ++j) {
        int p = k;
        while (p<a->r && zero(a->a[p][j])) ++p;
        if (p == a->r) continue;
        Q d = a->a[p][j];
        for (int b=0; b<=!!ops; ++b) {
            Mat *m = blocks[b];
            swap(m,k,p);
            for (int t=0; t<m->c; ++t) m->a[k][t] = divide(m->a[k][t],d);
        }
        for (int i=0; i<a->r; ++i) if (i != k && !zero(a->a[i][j])) {
            Q h = a->a[i][j];
            for (int b=0; b<=!!ops; ++b) {
                Mat *m = blocks[b];
                for (int t=0; t<m->c; ++t)
                    m->a[i][t] = sub(m->a[i][t],mul(h,m->a[k][t]));
            }
        }
        pivots[k++] = j;
    }
    return k;
}
int rank(Mat a) {
    int pivots[6];
    return reduce(&a,pivots,NULL);
}
Mat inv(Mat a) {
    int pivots[6];
    Mat r = eye(a.r);
    check(a.r == a.c && reduce(&a,pivots,&r) == a.r, "singular inverse");
    return r;
}
Mat nullspace(Mat a) {
    int pivots[6];
    int k = reduce(&a,pivots,NULL);
    Mat b = mat(a.c,a.c-k);
    for (int j=0, p=0; j<a.c; ++j) {
        if (p<k && j == pivots[p]) { ++p; continue; }
        b.a[j][j-p] = z(1);
        for (int i=0; i<k; ++i) b.a[pivots[i]][j-p] = neg(a.a[i][j]);
    }
    return b;
}
