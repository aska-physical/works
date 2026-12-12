#include "kernel.h"

/* All positive roots are below 256. Try one binary digit at a time. */
static uint32_t floor_root(uint32_t x)
{
    uint32_t r = 0;
    for (uint32_t bit = 128; bit != 0; bit >>= 1) {
        uint32_t next = r | bit;
        r = next * next <= x ? next : r;
    }
    return r;
}

/* Halve the exponent by doubling its denominator until it is at most one. */
static uint32_t reduce_exponent(uint32_t base, uint32_t rise)
{
    for (unsigned step = 16; step; step >>= 1)
        if (base <= (rise >> step))
            base <<= step;
    return base < rise ? base * 2 : base;
}

void scalar(const uint32_t *input, uint32_t *out, size_t n, size_t stride)
{
    for (size_t i = 0; i < n; ++i) {
        const uint32_t d = input[i], f = input[stride + i];
        const uint32_t e = input[2 * stride + i], m = input[3 * stride + i];
        const uint32_t a = input[4 * stride + i], b = input[5 * stride + i];
        const uint32_t p = input[6 * stride + i], c = input[7 * stride + i];
        const uint32_t l = input[8 * stride + i];
        out[i] = (d <= 32767 && f > 0 && f < d &&
                  e > 0 && e <= 512 && m > 0 && m <= 64 &&
                  a > 0 && a <= 192 && b <= 255 &&
                  p > 0 && p <= 1024 && c <= 128 && l <= 32767);

        const uint32_t friction = e * m, shear = a * a;
        const uint32_t w = e * a + friction + shear;
        const uint32_t root = floor_root(friction);
        const uint32_t free_exit = 768 * (d - f);
        const uint32_t pulled = free_exit + b * f;
        const uint32_t flow = 256 * d;
        const uint32_t indirect = p * d, direct = indirect + 4 * c * l;

        out[stride + i] = d * d;
        out[2 * stride + i] = f * f;
        out[3 * stride + i] = (d - f) * (d + f);
        out[4 * stride + i] = d * f;
        out[5 * stride + i] = friction;
        out[6 * stride + i] = shear;
        out[7 * stride + i] = w;
        out[8 * stride + i] = root;
        out[9 * stride + i] = free_exit;
        out[10 * stride + i] = b * f;
        out[11 * stride + i] = pulled;
        out[12 * stride + i] = flow - pulled;
        out[13 * stride + i] = indirect;
        out[14 * stride + i] = direct;
        out[15 * stride + i] = direct + 4 * c;

        /* Each rational cut is exact for this diameter domain. */
        const uint32_t broken = 10049 * d > 16568 * f;
        const uint32_t rounded_safe = 10792 * d <= 17793 * f;
        const uint32_t rounded_low = 19708 * d > 32493 * f;
        const uint32_t unavoidable = e >= 256 || (256 - e) * (256 - e) <= 4 * friction;
        out[16 * stride + i] =
            broken | (rounded_safe << 1) | (rounded_low << 2) |
            ((broken & rounded_safe) << 3) | ((shear < friction) << 4) |
            ((shear > friction) << 5) | ((w >= 256 * a) << 6) |
            (unavoidable << 7) | ((root * root == friction) << 8) |
            ((free_exit >= flow) << 9) | ((pulled >= flow) << 10) |
            ((pulled > free_exit) << 11) | ((direct > indirect) << 12) |
            ((pulled == flow) << 13) | ((w == 256 * a) << 14);

        const uint32_t mid = (d + f) / 2;
        out[17 * stride + i] = 768 * (d - mid) + b * mid;
        out[18 * stride + i] = (768 - b) * (mid - f);
        const uint32_t rise = direct - indirect;
        const uint32_t scale = reduce_exponent(indirect, rise);
        out[19 * stride + i] = scale;
        out[20 * stride + i] = 2 * scale - rise;
    }
}
