/* Ensemble spin propagation with exact discrete adjoints.  C99, no dependencies beyond libm.
 *
 * Arrays are laid out [slice][component][member] so the innermost loops run over ensemble members
 * and vectorise.  All schemes share one propagate/adjoint loop and differ only in the per-slice
 * coefficients, which keeps timing comparisons between them like for like.
 *
 * Quaternion convention: U = q0 I - i (q1 X + q2 Y + q3 Z), and a slice with angular-velocity
 * vector H (rad/s) and duration dt is U = exp(-i dt/2 H.sigma), i.e. ds/dt = H x s.
 */
#include <math.h>
#include <stddef.h>

#define EXACT 0        /* closed-form exponential                                   */
#define RK4_SPINOR 1   /* one RK4 step of the Schroedinger equation per slice       */
#define CAYLEY_SPINOR 2/* one Crank-Nicolson step of the Schroedinger equation      */
#define CAYLEY_BLOCH 3 /* one Cayley (implicit midpoint) step of the Bloch equation */

/* sin and cos without branches or table lookups, so that loops calling it vectorise.
 * Three-part pi/2 reduction and the fdlibm minimax polynomials; valid for |x| < 1e5. */
static inline void sincos_nb(double x, double *sn, double *cs)
{
    const double k = rint(x * 6.36619772367581382433e-01);
    const double y = ((x - k * 1.57079632673412561417e+00) - k * 6.07710050630396597660e-11)
                     - k * 2.02226624879595063154e-21;
    const double z = y * y;
    const double s = y + y * z * (-1.66666666666666324348e-01 + z * (8.33333333332248946124e-03
                   + z * (-1.98412698298579493134e-04 + z * (2.75573137070700676789e-06
                   + z * (-2.50507602534068634195e-08 + z * 1.58969099521155010221e-10)))));
    const double c = 1.0 - 0.5 * z + z * z * (4.16666666666666019037e-02
                   + z * (-1.38888888888741095749e-03 + z * (2.48015872894767294178e-05
                   + z * (-2.75573143513906633035e-07 + z * (2.08757232129817482790e-09
                   + z * -1.13596475577881948265e-11)))));
    const double q = k - 4.0 * floor(0.25 * k);
    const int odd = (q == 1.0) | (q == 3.0);
    const double a = odd ? c : s, b = odd ? s : c;
    *sn = (q >= 2.0) ? -a : a;
    *cs = ((q == 1.0) | (q == 2.0)) ? -b : b;
}

/* Slice quaternion (e0, s H) and derivative coefficients:
 * d e0 / d H_j = g H_j,   d s / d H_j = d H_j. */
static inline void coeffs(int scheme, int large_angle, double h2, double hd, double *e0,
                          double *s, double *g, double *d)
{
    const double hd2 = hd * hd, z = hd2 * h2;
    if (scheme == EXACT) {
        const int small = z < 1.0;
        const double x = small ? 1.0 : sqrt(z);
        double sn, cs;
        const double angle = small ? sqrt(z) : x;
        if (large_angle) {
            sn = sin(angle);
            cs = cos(angle);
        } else {
            sincos_nb(angle, &sn, &cs);
        }
        /* sin(x)/x and (x cos x - sin x)/x^3 as Taylor series, used below x = 1. */
        const double ss = 1.0 + z * (-1.0 / 6.0 + z * (1.0 / 120.0 + z * (-1.0 / 5040.0
                        + z * (1.0 / 362880.0 + z * (-1.0 / 39916800.0
                        + z * (1.0 / 6227020800.0 + z * (-1.0 / 1307674368000.0
                        + z * (1.0 / 355687428096000.0))))))));
        const double ds = -1.0 / 3.0 + z * (1.0 / 30.0 + z * (-1.0 / 840.0 + z * (1.0 / 45360.0
                        + z * (-1.0 / 3991680.0 + z * (1.0 / 518918400.0
                        + z * (-1.0 / 93405312000.0 + z * (1.0 / 22230464256000.0)))))));
        const double zs = small ? 1.0 : z;
        *e0 = cs;
        *s = hd * (small ? ss : sn / x);
        *d = hd * hd2 * (small ? ds : (cs - sn / x) / zs);
        *g = -hd * *s;
    } else if (scheme == RK4_SPINOR) {
        *e0 = 1.0 - z * (0.5 - z / 24.0);
        *s = hd * (1.0 - z / 6.0);
        *g = hd2 * (z / 6.0 - 1.0);
        *d = -hd * hd2 / 3.0;
    } else if (scheme == CAYLEY_SPINOR) {
        const double w = 1.0 / (1.0 + 0.25 * z);
        *e0 = (1.0 - 0.25 * z) * w;
        *s = hd * w;
        *g = -hd2 * w * w;
        *d = -0.5 * hd * hd2 * w * w;
    } else {
        const double w = 1.0 / sqrt(1.0 + z);
        *e0 = w;
        *s = hd * w;
        *g = -hd2 * w * w * w;
        *d = -hd * hd2 * w * w * w;
    }
}

/* One slice for all members: b = e a, and w[4][m] = (e0, s, g, d). */
static inline __attribute__((always_inline)) void
slice_forward(const int scheme, const int large_angle, ptrdiff_t m, double ux, double uy,
              double uz, double hd, const double *restrict b1, const double *restrict off,
              const double *restrict a, double *restrict b, double *restrict w)
{
    for (ptrdiff_t i = 0; i < m; i++) {
        const double hx = b1[i] * ux, hy = b1[i] * uy, hz = uz + off[i];
        double e0, s, g, d;
        coeffs(scheme, large_angle, hx * hx + hy * hy + hz * hz, hd, &e0, &s, &g, &d);
        const double e1 = s * hx, e2 = s * hy, e3 = s * hz;
        const double a0 = a[i], a1 = a[m + i], a2 = a[2 * m + i], a3 = a[3 * m + i];
        b[i] = e0 * a0 - e1 * a1 - e2 * a2 - e3 * a3;
        b[m + i] = e0 * a1 + e1 * a0 + e2 * a3 - e3 * a2;
        b[2 * m + i] = e0 * a2 + e2 * a0 + e3 * a1 - e1 * a3;
        b[3 * m + i] = e0 * a3 + e3 * a0 + e1 * a2 - e2 * a1;
        w[i] = e0;
        w[m + i] = s;
        w[2 * m + i] = g;
        w[3 * m + i] = d;
    }
}

/* Forward pass.  u[n][3] is the common control and H = (b1 u_x, b1 u_y, u_z + off) the field of a
 * member.  q[n+1][4][m] holds the initial quaternions in q[0]; work is [n][4][m]. */
void scwy_forward(int scheme, ptrdiff_t n, ptrdiff_t m, const double *restrict u,
                  const double *restrict dt, const double *restrict b1, const double *restrict off,
                  double *restrict q, double *restrict work)
{
#define RUN(S)                                                                                  \
    for (ptrdiff_t k = 0; k < n; k++)                                                           \
        slice_forward(S, 0, m, u[3 * k], u[3 * k + 1], u[3 * k + 2], 0.5 * dt[k], b1, off,      \
                      q + 4 * m * k, q + 4 * m * (k + 1), work + 4 * m * k)
    switch (scheme) {
    case EXACT: {
        double max_b1 = 0.0, max_off = 0.0;
        for (ptrdiff_t i = 0; i < m; i++) {
            max_b1 = fmax(max_b1, fabs(b1[i]));
            max_off = fmax(max_off, fabs(off[i]));
        }
        for (ptrdiff_t k = 0; k < n; k++) {
            const double ux = u[3 * k], uy = u[3 * k + 1], uz = u[3 * k + 2], hd = 0.5 * dt[k];
            /* Bound the angle before the member loop so ordinary slices still vectorise. */
            const double bound = fabs(hd) * (max_b1 * (fabs(ux) + fabs(uy)) + fabs(uz) + max_off);
            double *b = q + 4 * m * (k + 1), *w = work + 4 * m * k;
            const double *a = q + 4 * m * k;
            if (bound < 1e5)
                slice_forward(EXACT, 0, m, ux, uy, uz, hd, b1, off, a, b, w);
            else
                slice_forward(EXACT, 1, m, ux, uy, uz, hd, b1, off, a, b, w);
        }
        break;
    }
    case RK4_SPINOR: RUN(RK4_SPINOR); break;
    case CAYLEY_SPINOR: RUN(CAYLEY_SPINOR); break;
    default: RUN(CAYLEY_BLOCH); break;
    }
#undef RUN
}

static inline void sum_members(ptrdiff_t m, const double *restrict b1, const double *restrict t,
                               double *restrict grad)
{
    double gx = 0.0, gy = 0.0, gz = 0.0;
    for (ptrdiff_t i = 0; i < m; i++) {
        gx += b1[i] * t[i];
        gy += b1[i] * t[m + i];
        gz += t[2 * m + i];
    }
    grad[0] = gx;
    grad[1] = gy;
    grad[2] = gz;
}

/* Reverse pass.  p[4][m] holds dL/dq_n on entry and is overwritten.  If per_member is nonzero,
 * grad is [n][3][m] = dL/dH of each member; otherwise [n][3] = dL/du summed over members. */
void scwy_backward(ptrdiff_t n, ptrdiff_t m, const double *restrict u, const double *restrict b1,
                   const double *restrict off, const double *restrict q,
                   const double *restrict work, double *restrict p, int per_member,
                   double *restrict grad, double *restrict tmp)
{
    for (ptrdiff_t k = n - 1; k >= 0; k--) {
        const double ux = u[3 * k], uy = u[3 * k + 1], uz = u[3 * k + 2];
        const double *restrict a = q + 4 * m * k;
        const double *restrict w = work + 4 * m * k;
        double *restrict o = per_member ? grad + 3 * m * k : tmp;
        for (ptrdiff_t i = 0; i < m; i++) {
            const double hx = b1[i] * ux, hy = b1[i] * uy, hz = uz + off[i];
            const double e0 = w[i], s = w[m + i], g = w[2 * m + i], d = w[3 * m + i];
            const double e1 = s * hx, e2 = s * hy, e3 = s * hz;
            const double a0 = a[i], a1 = a[m + i], a2 = a[2 * m + i], a3 = a[3 * m + i];
            const double p0 = p[i], p1 = p[m + i], p2 = p[2 * m + i], p3 = p[3 * m + i];
            /* dL/de = p conj(a) */
            const double v0 = p0 * a0 + p1 * a1 + p2 * a2 + p3 * a3;
            const double v1 = -p0 * a1 + p1 * a0 - p2 * a3 + p3 * a2;
            const double v2 = -p0 * a2 + p2 * a0 - p3 * a1 + p1 * a3;
            const double v3 = -p0 * a3 + p3 * a0 - p1 * a2 + p2 * a1;
            const double c = v0 * g + d * (v1 * hx + v2 * hy + v3 * hz);
            o[i] = c * hx + s * v1;
            o[m + i] = c * hy + s * v2;
            o[2 * m + i] = c * hz + s * v3;
            /* p <- conj(e) p */
            p[i] = e0 * p0 + e1 * p1 + e2 * p2 + e3 * p3;
            p[m + i] = e0 * p1 - e1 * p0 - e2 * p3 + e3 * p2;
            p[2 * m + i] = e0 * p2 - e2 * p0 - e3 * p1 + e1 * p3;
            p[3 * m + i] = e0 * p3 - e3 * p0 - e1 * p2 + e2 * p1;
        }
        if (!per_member)
            sum_members(m, b1, tmp, grad + 3 * k);
    }
}

/* Classical RK4 on the Bloch vector, one step per slice, x[n+1][3][m].  For a field that is
 * constant over the step the four stages reduce to the degree-4 Taylor polynomial of exp(K). */
#define CROSS(o, f, v)                                                                          \
    const double o##x = (f) * (hy * v##z - hz * v##y), o##y = (f) * (hz * v##x - hx * v##z),    \
                 o##z = (f) * (hx * v##y - hy * v##x)

static inline void rk4_forward_slice(ptrdiff_t m, double ux, double uy, double uz, double h,
                                     const double *restrict b1, const double *restrict off,
                                     const double *restrict a, double *restrict b)
{
    for (ptrdiff_t i = 0; i < m; i++) {
        const double hx = b1[i] * ux * h, hy = b1[i] * uy * h, hz = (uz + off[i]) * h;
        const double ax = a[i], ay = a[m + i], az = a[2 * m + i];
        CROSS(r, 1.0, a);
        CROSS(s, 0.5, r);
        CROSS(t, 1.0 / 3.0, s);
        CROSS(w, 0.25, t);
        b[i] = ax + rx + sx + tx + wx;
        b[m + i] = ay + ry + sy + ty + wy;
        b[2 * m + i] = az + rz + sz + tz + wz;
    }
}

void scwy_rk4_bloch_forward(ptrdiff_t n, ptrdiff_t m, const double *restrict u,
                            const double *restrict dt, const double *restrict b1,
                            const double *restrict off, double *restrict x)
{
    for (ptrdiff_t k = 0; k < n; k++)
        rk4_forward_slice(m, u[3 * k], u[3 * k + 1], u[3 * k + 2], dt[k], b1, off, x + 3 * m * k,
                          x + 3 * m * (k + 1));
}

/* lam^T d(P4) a = dH . sum_{p+j<=3} (K^j a) x (K^T^p lam) / (p+j+1)!, grouped by p. */
static inline void rk4_backward_slice(ptrdiff_t m, double ux, double uy, double uz, double h,
                                      const double *restrict b1, const double *restrict off,
                                      const double *restrict a, double *restrict lam,
                                      double *restrict o)
{
    for (ptrdiff_t i = 0; i < m; i++) {
        const double hx = b1[i] * ux * h, hy = b1[i] * uy * h, hz = (uz + off[i]) * h;
        const double ax = a[i], ay = a[m + i], az = a[2 * m + i];
        const double lx = lam[i], ly = lam[m + i], lz = lam[2 * m + i];
        CROSS(r, 1.0, a);
        CROSS(s, 1.0, r);
        CROSS(t, 1.0, s);
        CROSS(e, -1.0, l);
        CROSS(f, -1.0, e);
        CROSS(g, -1.0, f);
        CROSS(k, -1.0, g);
        const double c2 = 0.5, c3 = 1.0 / 6.0, c4 = 1.0 / 24.0;
#define COMBINE(q) const double                                                                 \
        A##q = a##q + c2 * r##q + c3 * s##q + c4 * t##q, B##q = c2 * a##q + c3 * r##q + c4 * s##q, \
        C##q = c3 * a##q + c4 * r##q, D##q = c4 * a##q
        COMBINE(x); COMBINE(y); COMBINE(z);
        o[i] = h * (Ay * lz - Az * ly + By * ez - Bz * ey + Cy * fz - Cz * fy + Dy * gz - Dz * gy);
        o[m + i] = h * (Az * lx - Ax * lz + Bz * ex - Bx * ez + Cz * fx - Cx * fz + Dz * gx - Dx * gz);
        o[2 * m + i] = h * (Ax * ly - Ay * lx + Bx * ey - By * ex + Cx * fy - Cy * fx + Dx * gy - Dy * gx);
        lam[i] = lx + ex + c2 * fx + c3 * gx + c4 * kx;
        lam[m + i] = ly + ey + c2 * fy + c3 * gy + c4 * ky;
        lam[2 * m + i] = lz + ez + c2 * fz + c3 * gz + c4 * kz;
    }
}

void scwy_rk4_bloch_backward(ptrdiff_t n, ptrdiff_t m, const double *restrict u,
                             const double *restrict dt, const double *restrict b1,
                             const double *restrict off, const double *restrict x,
                             double *restrict lam, double *restrict grad, double *restrict tmp)
{
    for (ptrdiff_t k = n - 1; k >= 0; k--) {
        rk4_backward_slice(m, u[3 * k], u[3 * k + 1], u[3 * k + 2], dt[k], b1, off, x + 3 * m * k,
                           lam, tmp);
        sum_members(m, b1, tmp, grad + 3 * k);
    }
}
