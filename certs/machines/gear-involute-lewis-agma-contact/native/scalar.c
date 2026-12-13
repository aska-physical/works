#include "gear.h"

static int square(int x) { return x * x; }

/* Length unit m/(26*64). Check a supplied floor, with no square root. */
static int tangent(int z, int t)
{
    const int rad = (25*z*z + 676*(z+1))*4096;
    return square(t) <= rad && rad < square(t+1);
}

#define GET(col) input[(col)*stride + i]
#define FLAG(bit, test) (word |= (uint32_t)(test) << (bit))

void scalar(const int32_t *input, size_t stride, uint32_t *out, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        uint32_t word = 0;
        const int p = GET(P), q = GET(Q), m = GET(M);
        const int s = GET(OS), c = GET(OC), d = GET(OD);
        const int t = GET(T1), u = GET(T2);
        FLAG(0, GET(C2) == m*(p+q));
        FLAG(1, GET(B1) == 12*m*p && GET(B2) == 12*m*q);
        FLAG(2, s*s + c*c == d*d);
        FLAG(3, GET(A) >= GET(B) && 13*GET(A)*c == 12*GET(B)*d);
        FLAG(4, GET(V1)*p + GET(V2)*q == 0);
        FLAG(5, GET(V1)*GET(B1) + GET(V2)*GET(B2) == 0);
        FLAG(6, tangent(p,t));
        FLAG(7, tangent(q,u));

        const int span = 768*(p+q)*s;
        const int path = (t+u)*c - span;
        const int usable = (word & 0xcfu) == 0xcfu && 25*p > 338 && 25*q > 338
            && t*c > 768*p*s && u*c > 768*q*s
            && 5*span > (5*(u+1) + 64*(25*p-338))*c
            && 5*span > (5*(t+1) + 64*(25*q-338))*c;
        FLAG(8, usable);
        FLAG(9, usable && path >= 4826*c);
        FLAG(10, usable && path + 2*c <= 4825*c);
        FLAG(11, p*116977 >= 2000000);
        FLAG(12, p*62690 >= 2000000);
        FLAG(13, 25*p >= 338);
        FLAG(14, 25*p + 2*GET(X) >= 338);
        FLAG(15, 25*p + 2*GET(X) == 338);

        const int bm = GET(WIDTH)*m, w = GET(W);
        const int bending = bm*GET(Y)*GET(ALLOW);
        const int demand = GET(E)*w*(p+q);
        const int capacity = GET(H)*bm*p*q;
        FLAG(16, 32*w <= bending);
        FLAG(17, 2*w*GET(K) <= bm*GET(J)*GET(ALLOW));
        FLAG(18, demand <= capacity);
        FLAG(19, 128*w <= bending);
        FLAG(20, 4*demand <= capacity);

        /* Round the section to a multiple of 32, ties to even. The
           stress midpoint immediately below 200 is 200 - 2^-17. */
        const int raw = 87*GET(FORM);
        const int section = (raw + 15 + ((raw >> 5) & 1)) & ~31;
        const int exact = (raw - 277327377)*200 > 696;
        const int rounded = (section - 277327377)*200 - 696 > (section >> 17);
        FLAG(21, exact);
        FLAG(22, rounded);
        FLAG(23, rounded && !exact);

        const int sun = GET(SUN), ring = GET(RING), carrier = GET(WC);
        FLAG(24, ring == sun + 2*GET(PLANET));
        FLAG(25, (sun + ring) % GET(NP) == 0);
        FLAG(26, GET(WR) != carrier &&
             sun*(GET(WS)-carrier) + ring*(GET(WR)-carrier) == 0);
        FLAG(27, GET(TS) + GET(TR) + GET(TC) == 0);
        FLAG(28, GET(TS)*GET(WS) + GET(TR)*GET(WR) + GET(TC)*carrier == 0);
        static const int sine_squared[] = {0,0,220,165,110,76,55};
        const int chord = sine_squared[GET(NP)]*square(sun + GET(PLANET));
        FLAG(29, (word >> 24) == 31 && GET(TS) != 0 && chord > 220*square(GET(PLANET)+2));
        FLAG(30, 32*w == bending);
        FLAG(31, demand == capacity);
        out[i] = word;
    }
}
