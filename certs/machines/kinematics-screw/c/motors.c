#include "exact.h"

typedef struct { Q e[4]; } H;
typedef struct { H r, d; } Motor;
typedef struct { Vec a, b; } Screw;

static Vec triple(const Q *x) { return vec(x[0], x[1], x[2]); }
static Vec imag(H h) { return triple(h.e + 1); }
static H pure(Vec v) { return (H){{z(0),v.x[0],v.x[1],v.x[2]}}; }
static Motor load(const Q *x) {
    Motor m;
    memcpy(m.r.e,x,4*sizeof(Q));
    memcpy(m.d.e,x+4,4*sizeof(Q));
    return m;
}
static Motor basis(int i) {
    Q a[8];
    for (int j=0; j<8; ++j) a[j] = z(j==i);
    return load(a);
}
static int same(Motor a, Motor b) {
    for (int i=0; i<4; ++i)
        if (!eq(a.r.e[i],b.r.e[i]) || !eq(a.d.e[i],b.d.e[i])) return 0;
    return 1;
}
static H star(H a) {
    for (int i=1; i<4; ++i) a.e[i] = neg(a.e[i]);
    return a;
}
static Motor conjugate(Motor a) { return (Motor){star(a.r),star(a.d)}; }

/* Hamilton basis units multiply to +/- e[i XOR j]. */
static H ham(H a, H b) {
    static const int sign[4][4] = {
        {1,1,1,1}, {1,-1,1,-1}, {1,-1,-1,1}, {1,1,-1,-1}
    };
    H out = {{z(0),z(0),z(0),z(0)}};
    for (int i=0; i<4; ++i) if (!zero(a.e[i]))
        for (int j=0; j<4; ++j) if (!zero(b.e[j])) {
            Q v = mul(a.e[i],b.e[j]);
            out.e[i^j] = add(out.e[i^j],sign[i][j]<0 ? neg(v) : v);
        }
    return out;
}
static Motor compose(Motor a, Motor b) {
    H d = ham(a.r,b.d), e = ham(a.d,b.r);
    for (int i=0; i<4; ++i) d.e[i] = add(d.e[i],e.e[i]);
    return (Motor){ham(a.r,b.r),d};
}
static Vec apply(Mat a, Vec v) {
    Mat p = mm(a,readmat(v.x,3,1));
    return vec(p.a[0][0],p.a[1][0],p.a[2][0]);
}
static Vec axis(int j) { return vec(z(j==0),z(j==1),z(j==2)); }

/* Construct columns by conjugation and verify the Cayley equation.
   At scalar part zero the half turn lies outside the finite chart. */
static Mat image(Motor a) {
    H r = a.r, t = ham(a.d,star(r));
    check(eq(ham(r,star(r)).e[0],z(1)), "unit norm");
    check(zero(t.e[0]), "Study orthogonality");
    Mat rot = mat(3,3), plus = eye(3), minus = eye(3), pose = eye(4);
    for (int j=0; j<3; ++j) {
        Vec v = imag(ham(ham(r,pure(axis(j))),star(r)));
        Vec k = zero(r.e[0]) ? v : scale(divide(z(1),r.e[0]),cross(imag(r),axis(j)));
        for (int i=0; i<3; ++i) {
            pose.a[i][j] = rot.a[i][j] = v.x[i];
            plus.a[i][j] = add(plus.a[i][j],k.x[i]);
            minus.a[i][j] = sub(minus.a[i][j],k.x[i]);
        }
        pose.a[j][3] = mul(z(2),t.e[j+1]);
    }
    check(meq(mm(rot,transpose(rot)),eye(3)) && eq(det(rot),z(1)), "proper displacement");
    if (zero(r.e[0])) check(zero(det(plus)), "half turn");
    else check(!zero(det(minus)) && meq(mm(rot,minus),plus), "Cayley map");
    return pose;
}
static void group(const Q *x) {
    Motor a = load(x), b = load(x+8), c = load(x+16);
    Motor ab = compose(a,b), abc = compose(ab,c);
    check(same(ab,load(x+24)), "dual product");
    check(same(abc,compose(a,compose(b,c))), "associativity");
    Motor elements[] = {a,b,c,ab,abc};
    Mat poses[5];
    for (int i=0; i<5; ++i) {
        Motor m = elements[i], opposite = m;
        poses[i] = image(m);
        for (int j=0; j<4; ++j) {
            opposite.r.e[j] = neg(m.r.e[j]);
            opposite.d.e[j] = neg(m.d.e[j]);
        }
        check(meq(poses[i],image(opposite)), "double cover");
        check(same(compose(conjugate(m),m),basis(0)) &&
              same(compose(m,conjugate(m)),basis(0)), "inverse");
    }
    check(meq(mm(poses[0],poses[1]),poses[3]) &&
          meq(mm(poses[3],poses[2]),poses[4]), "SE(3) homomorphism");
    check(meq(poses[4],readmat(x+32,4,4)), "homogeneous witness");
}

static void extract(Motor m, Vec u, Vec foot, Q slide) {
    Mat pose = image(m), diff = eye(3);
    Vec t = vec(pose.a[0][3],pose.a[1][3],pose.a[2][3]);
    for (int i=0; i<3; ++i)
        for (int j=0; j<3; ++j) diff.a[i][j] = sub(diff.a[i][j],pose.a[i][j]);
    Vec zero_vec = axis(-1);
    check(veq(apply(diff,u),zero_vec) && eq(dot(u,t),slide), "screw advance");
    check(rank(diff) == 2, "unique axis direction");
    Vec transverse = vsub(t,scale(slide,u));
    /* On u-perp, (I-R)^(-1) = (I + cot(angle/2) [u]_x)/2. */
    Q cot = divide(m.r.e[0],dot(imag(m.r),u));
    Vec recovered = scale(q(1,2),vadd(transverse,scale(cot,cross(u,transverse))));
    check(veq(foot,recovered), "Chasles foot");
    check(veq(apply(diff,foot),transverse), "axis image");
}
static void screw(const Q *x) {
    Vec u = triple(x), foot = triple(x+3);
    Q s = x[6], slide = x[7], k = x[8], c, sn;
    check(eq(dot(u,u),z(1)) && zero(dot(u,foot)), "screw frame");
    check(s.n>0 && cmp(s,q(1,5))<=0 && k.d==1 && k.n>=-2 && k.n<=4, "screw parameter");
    Motor base = load(x+9), sample = load(x+17), end = load(x+25);
    cs(s,&c,&sn);
    check(eq(base.r.e[0],c) && veq(imag(base.r),scale(sn,u)), "screw rotor");
    extract(base,u,foot,slide);
    Motor value = basis(0);
    for (int i=0; i<k.n || i < -k.n; ++i)
        value = compose(k.n < 0 ? conjugate(base) : base,value);
    check(same(value,sample), "screw power");
    check(same(end,compose(compose(base,base),base)) && end.r.e[0].n>0, "ScLERP endpoint");
    extract(end,u,foot,mul(z(3),slide));
    if (k.n) extract(sample,u,foot,mul(k,slide));
    else check(same(sample,basis(0)), "zero power");
}

static Screw pair(const Q *x) { return (Screw){triple(x),triple(x+3)}; }
static int equal_pair(Screw a, Screw b) { return veq(a.a,b.a) && veq(a.b,b.b); }
static Q power(Screw t, Screw w) { return add(dot(t.a,w.b),dot(t.b,w.a)); }
static void line(const Q *x) {
    Screw t = pair(x);
    Q a = dot(t.a,t.a), b = dot(t.a,t.b);
    check(!zero(a) && eq(mul(x[12],a),b), "screw pitch");
    check(eq(x[13],z(zero(b))), "Klein quadric");
    check(eq(x[14],power(t,pair(x+6))), "virtual power");
}
static Screw joint(int id, int j) {
    Vec origin = vec(z(1),z(-2),z(3)), zero_vec = axis(-1), up = axis(2);
    if (id == 2 || (id == 4 && j == 1)) return (Screw){zero_vec,up};
    if (j>=3) return (Screw){zero_vec,axis(j-3)};
    Vec w = id<=4 ? up : axis(j);
    return (Screw){w,vadd(cross(origin,w),scale(q(id==3 ? 2 : 0,3),w))};
}
static void ball(const Q *x) {
    const int sizes[] = {0,1,1,1,2,3,4,5};
    check(x[0].d==1 && x[0].n>=1 && x[0].n<=7, "joint type");
    int id = (int)x[0].n, r = sizes[id];
    check(eq(x[1],z(r)), "joint basis");
    Mat a = mat(r,6), w = transpose(readmat(x+2+6*r,6-r,6));
    for (int i=0; i<r; ++i) {
        Screw t = pair(x+2+6*i);
        check(equal_pair(t,joint(id,i)), "joint basis");
        for (int j=0; j<3; ++j) {
            a.a[i][j] = t.b.x[j];
            a.a[i][j+3] = t.a.x[j];
        }
    }
    check(rank(a) == r && rank(w) == 6-r, "reciprocal dimension");
    check(meq(nullspace(a),w), "reciprocal RREF");
    check(meq(mm(a,w),mat(r,6-r)), "constraint work");
}
static Screw bracket(Screw a, Screw b) {
    return (Screw){cross(a.a,b.a),vsub(cross(a.a,b.b),cross(b.a,a.b))};
}
static Screw plus(Screw a, Screw b) { return (Screw){vadd(a.a,b.a),vadd(a.b,b.b)}; }
static Screw jacobi(Screw a, Screw b, Screw c) {
    Screw ab = bracket(a,b), nil = {axis(-1),axis(-1)};
    check(equal_pair(plus(ab,bracket(b,a)),nil), "antisymmetry");
    Screw sum = plus(bracket(a,bracket(b,c)),bracket(b,bracket(c,a)));
    check(equal_pair(plus(sum,bracket(c,ab)),nil), "Jacobi");
    return ab;
}
void identities(void) {
    Screw e[6];
    for (int i=0; i<6; ++i) e[i] = (Screw){axis(i),axis(i-3)};
    for (int i=0; i<8; ++i)
        for (int j=0; j<8; ++j)
            for (int k=0; k<8; ++k) {
                Motor a = basis(i), b = basis(j), c = basis(k);
                check(same(compose(compose(a,b),c),compose(a,compose(b,c))),
                      "algebra associativity");
                if (i<6 && j<6 && k<6) jacobi(e[i],e[j],e[k]);
            }
}
void motors(const char *tag, const Q *x, int n) {
    if (!strcmp(tag,"group")) {
        check(n==48, "group fields");
        group(x);
    } else if (!strcmp(tag,"screw")) {
        check(n==33, "screw fields");
        screw(x);
    } else if (!strcmp(tag,"line")) {
        check(n==15, "line fields");
        line(x);
    } else if (!strcmp(tag,"ball")) {
        check(n==38, "Ball fields");
        ball(x);
    } else {
        check(!strcmp(tag,"lie") && n==30, "Lie fields");
        check(equal_pair(jacobi(pair(x),pair(x+6),pair(x+12)),pair(x+18)), "motor bracket");
        check(equal_pair(bracket(pair(x+12),pair(x+18)),pair(x+24)), "nested bracket");
    }
}
