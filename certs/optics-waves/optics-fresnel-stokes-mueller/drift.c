/* Replay the four rotation trains in the native floating-point formats.
   Each stage stores cos(2 theta) and sin(2 theta) over a common denominator. */
#include <float.h>
#include <math.h>
#include <stddef.h>
#include <stdio.h>

#if FLT_RADIX != 2 || FLT_MANT_DIG != 24 || DBL_MANT_DIG != 53
#error "Drift witnesses require binary32 and binary64"
#endif

typedef struct { int c, s, d; } Rotation;

static int binary32(float q, const volatile Rotation *train, size_t n,
                    float want_q, float want_u)
{
    float u = 0;
    for (size_t i = 0; i < n; ++i) {
        const float c = (float)train[i].c / train[i].d;
        const float s = (float)train[i].s / train[i].d;
        const float next = c * q - s * u;
        u = s * q + c * u;
        q = next;
    }
    const float dop2 = q * q + u * u;
    volatile float margin = 1.0f - dop2;
    return q == want_q && u == want_u && dop2 == 1.0f + FLT_EPSILON &&
           1.0f - q * q - u * u < 0 && margin == -FLT_EPSILON && isnan(sqrtf(margin));
}

static int binary64(double q, const volatile Rotation *train, size_t n,
                    double want_q, double want_u)
{
    double u = 0;
    for (size_t i = 0; i < n; ++i) {
        const double c = (double)train[i].c / train[i].d;
        const double s = (double)train[i].s / train[i].d;
        const double next = c * q - s * u;
        u = s * q + c * u;
        q = next;
    }
    const double dop2 = q * q + u * u;
    volatile double margin = 1.0 - dop2;
    return q == want_q && u == want_u && dop2 == 1.0 + DBL_EPSILON &&
           1.0 - q * q - u * u < 0 && margin == -DBL_EPSILON && isnan(sqrt(margin));
}

int main(void)
{
    const Rotation a = {-7, 24, 25}, b = {-1081, 840, 1369}, c = {-119, 120, 169};
    /* Volatile loads keep the arithmetic in the runtime replay. */
    const volatile Rotation pure32[] = {a, b}, pure64[] = {a, a, c};
    const volatile Rotation near32[] = {{-41, 840, 841}, {-527, 336, 625}, c};
    const volatile Rotation near64[] = {b, b, b, b, b};

    /* Hexadecimal literals pin the final rounded components exactly. */
    if (!binary32(1.0f, pure32, 2, -0x1.78c734p-2f, -0x1.dc14dcp-1f) ||
        !binary32(1.0f - 0x1p-24f, near32, 3, 0x1.ee798cp-1f, 0x1.099f1ap-2f) ||
        !binary64(1.0, pure64, 3, 0x1.f36f8a26cb11ep-1, -0x1.c2eb301df9d66p-3) ||
        !binary64(1.0 - 0x1p-53, near64, 5, 0x1.f958e522f6f34p-1, -0x1.49134885b72bap-3)) {
        fputs("Native drift witness failed\n", stderr);
        return 1;
    }
    puts("Native drift passed for 4 cascades, margins -2^-23 and -2^-52, 4 NaNs");
    return 0;
}
