#include "engine.h"
#include <float.h>

_Static_assert(FLT_RADIX == 2 && FLT_MANT_DIG == 24 && FLT_EVAL_METHOD == 0,
               "binary32 operations required");

/* Preconditions are checked by valid_row. Only the three flags describing
   round-off use floating point. Compile without contraction or reassociation. */
void scalar(const uint32_t *const in[COLS], uint32_t *out, size_t count)
{
    for (size_t i = 0; i < count; ++i) {
        uint32_t r = in[0][i], h = in[1][i], n = in[2][i], t = in[3][i];
        uint32_t m = in[4][i], k = in[5][i], l = in[6][i], b = in[7][i];
        uint32_t w = in[8][i], y = in[9][i], v = in[10][i];
        uint32_t v0 = in[11][i], vn = in[12][i], v1 = in[13][i], vd = in[14][i];
        uint32_t p = in[15][i], s = in[16][i], c = in[17][i];
        uint32_t F = in[18][i], f = in[19][i], Z = in[20][i], z = in[21][i];
        uint32_t U = in[22][i], u = in[23][i];
        uint32_t d = h-t, a = h-n, e = n-t, left = l-b;
        uint32_t drive = m*(2*r-d), resist = k*k*d*(4*r-d);
        uint32_t pull = drive*drive;
        float mu = (float)m/(float)k, cosine = 1.0f-(float)d/(float)(2*r);
        float square = cosine*cosine;
        float traction = (mu*mu)*square, slope = 1.0f-square;

        uint32_t bits = 0;
#define FLAG(j, condition) bits |= (uint32_t)(condition) << (j)
        FLAG(0, pull >= resist);
        FLAG(1, d*k*k > m*m*r);
        FLAG(2, pull == resist);
        FLAG(3, traction >= slope);
        FLAG(4, pull < resist && traction >= slope);
        FLAG(5, 4*l*l == d*(4*r-d));
        FLAG(6, 4*b*b == e*(4*r-e));

        uint32_t roll = v*vd;
        FLAG(7, h*v0 == n*vn);
        FLAG(8, n*vn == t*v1);
        FLAG(9, vn == roll);
        FLAG(10, v0 < roll && roll < v1);
        FLAG(11, v1*t == roll*n);
        FLAG(12, v0*h == roll*n);

        uint32_t drag = m*(p+s), ks = k*s;
        FLAG(13, p > s);
        FLAG(14, k*p*(h+n) + 2*ks*a == ks*(h+n) + 2*drag*left);
        FLAG(15, k*p*(n+t) == ks*(n+t) + 2*ks*e + 2*drag*b);
        uint32_t base = f*w*y*l, gap = k*(h+t);
        FLAG(16, F > base);
        FLAG(17, F*gap == base*(gap+m*l));
        FLAG(18, 2*s*F == base*(p+s));
        FLAG(19, Z*c*w*d*f == z*F);
        FLAG(20, gap*c <= r*y*m);
        FLAG(21, z*(4*l*l+d*d) < 4*r*(z+Z)*d);

        FLAG(22, 2*ks*U + u*drag*b == u*drag*left);
        /* Cancel 2 hn after multiplying the power balance by both gaps. */
        FLAG(23, 2*ks*n*d + drag*b*(h+n) == drag*left*(n+t));
        FLAG(24, k*U*f*w*y < m*F*u);
        FLAG(25, traction == slope);
        FLAG(26, gap*c == r*y*m);
#undef FLAG
        out[i] = bits;
    }
}
