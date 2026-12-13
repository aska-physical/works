/* Reproduce the single-precision error independently of the exact kernels. */
#include <float.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#if FLT_RADIX != 2 || FLT_MANT_DIG != 24 || FLT_MAX_EXP != 128
#error This demonstration requires binary32.
#endif

static uint32_t word(float x)
{
    uint32_t bits;
    _Static_assert(sizeof x == sizeof bits, "binary32");
    memcpy(&bits, &x, sizeof bits);
    return bits;
}

int main(void)
{
    /* Each volatile assignment rounds a separate operation. */
    volatile float vc = 211, ac = 286, vr = 107, ar = 119;
    volatile float a = 0.1f, b = 0.05f, c = 1;
    volatile float mc = vc / ac, mr = vr / ar;
    volatile float x = mr / mc, y = vr / vc;
    volatile float denominator = y - b, increment = a / denominator;
    volatile float limit = increment + c;
    if (word(x) != 0x3f9c0088u || word(limit) != word(x) || !(x >= limit)) {
        fputs("unexpected rounding result\n", stderr);
        return 1;
    }
    puts("binary32 accepted the exact Caine failure, both words 0x3f9c0088");
    return 0;
}
