#include "engine.h"

#include <limits.h>

/* The kernels compare non-negative signed 32-bit quantities. Check the
   few products that do not fit by the column bounds alone, in 64 bits. */
int valid_row(const uint32_t *const in[COLS], size_t i)
{
    static const uint32_t upper[COLS] = {
        4096, 400, 400, 400, 32, 32, 128, 128, 8, 32, 64,
        1000000, 1000000, 1000000, 1000000,
        64, 64, 1024, 80000, 128, 65536, 65536, 65536, 65536
    };
    for (size_t j = 0; j < COLS; ++j) {
        if (in[j][i] > upper[j] ||
            (!in[j][i] && j != 4 && j != 20 && j != 22))
            return 0;
    }
    uint64_t r = in[0][i], h = in[1][i], n = in[2][i], t = in[3][i];
    uint64_t m = in[4][i], k = in[5][i], l = in[6][i], b = in[7][i];
    uint64_t w = in[8][i], y = in[9][i], p = in[15][i], s = in[16][i];
    uint64_t c = in[17][i], F = in[18][i], f = in[19][i];
    uint64_t Z = in[20][i], z = in[21][i], U = in[22][i], u = in[23][i];
    if (h <= n || n <= t || h - t >= 2*r || b >= l)
        return 0;
    uint64_t d = h - t, drive = m*(2*r-d);
    return n*in[10][i]*in[14][i] <= INT32_MAX &&
           drive*drive <= INT32_MAX && k*k*d*(4*r-d) <= INT32_MAX &&
           f*w*y*l*(k*(h+t)+m*l) <= INT32_MAX &&
           Z*c*w*d*f <= INT32_MAX && z*F <= INT32_MAX &&
           4*r*(z+Z)*d <= INT32_MAX && z*(4*l*l+d*d) <= INT32_MAX &&
           k*U*f*w*y <= INT32_MAX && m*F*u <= INT32_MAX &&
           u*m*(p+s)*l <= INT32_MAX && 2*k*s*U + u*m*(p+s)*b <= INT32_MAX;
}
