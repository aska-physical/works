/* Direct native boundary tests for sanitizer builds. */
#include "check.h"
#include "virieux.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(condition) do { \
    if (!(condition)) { \
        fprintf(stderr, "Native check failed at line %d (%s)\n", __LINE__, #condition); \
        exit(EXIT_FAILURE); \
    } \
} while (0)

static void certificates(void)
{
    int64_t c[36] = {0}, n[] = {10, 10, 10}, gamma[9], cm[6], gm[3];
    for (int i = 0; i < 6; ++i)
        c[7 * i] = 100;
    CHECK(ev_minors(c, n, gamma, cm, gm));
    CHECK(cm[5] == INT64_C(1000000000000) && gm[2] == INT64_C(20000000000000));
    CHECK(gamma[0] == 30000 && gamma[5] == 10000);
    CHECK(!ev_minors(NULL, n, gamma, cm, gm));
    c[1] = -100;
    CHECK(!ev_minors(c, n, gamma, cm, gm));
    c[1] = 0;
    c[0] = INT64_MIN;
    CHECK(!ev_minors(c, n, gamma, cm, gm));
    c[0] = -100;
    n[1] = n[2] = 0;
    CHECK(ev_minors(c, n, gamma, cm, gm) && cm[5] < 0 && gm[2] < 0);
    n[0] = 0;
    CHECK(!ev_minors(c, n, gamma, cm, gm));
    n[0] = INT64_MAX;
    CHECK(!ev_minors(c, n, gamma, cm, gm));

    /* The exact root for nu = -15/17 is 1/2. Test both strict endpoints. */
    const int64_t mid = INT64_C(1) << 48;
    CHECK(ev_rayleigh(-15, 17, mid - 1, mid + 1));
    CHECK(!ev_rayleigh(-15, 17, mid, mid + 2));
    CHECK(!ev_rayleigh(-15, 17, mid - 2, mid));
    CHECK(!ev_rayleigh(INT64_MIN, INT64_MIN, INT64_MIN, INT64_MAX));
    CHECK(!ev_rayleigh(1, 4, INT64_MIN, INT64_MAX));
    CHECK(ev_rayleigh(499999999, 1000000000, 513760497968944, 513760497968946));

    int64_t stack[] = {10,0,13,13, 10,0,13,13, 10,0,13,13};
    int64_t amplitudes[] = {0,0,0,-1000000};
    CHECK(ev_scattering(10, 10, stack, 3, amplitudes, 1000000));
    CHECK(!ev_scattering(10, 10, NULL, 3, amplitudes, 1000000));
    CHECK(!ev_scattering(10, 10, stack, 4, amplitudes, 1000000));
    stack[9] = INT64_MIN;
    CHECK(!ev_scattering(10, 10, stack, 3, amplitudes, 1000000));
    amplitudes[0] = INT64_MAX;
    CHECK(!ev_scattering(10, 10, NULL, 0, amplitudes, 1000000));
}

static void boundaries(void)
{
    int32_t f[5 * 18] = {0};
    CHECK(ev_run(NULL, 1, 1, 1, 1, 1, 1, 1) == EV_ARGUMENT);
    CHECK(ev_run(f, SIZE_MAX, SIZE_MAX, 1, 1, 1, 1, 1) == EV_ARGUMENT);
    CHECK(ev_run(f, 1, 1, 1, INT32_MAX, INT32_MAX, INT32_MAX, 1) == EV_CFL);
    CHECK(ev_run(f, 1, 1, 1, 1, INT32_MIN, INT32_MAX, 1) == EV_MATERIAL);
    CHECK(ev_run(f, 1, 1, 1, 1, -2, 3, 1) == EV_MATERIAL);
    CHECK(ev_run(f, 1, 1, 1, 128, 0, 128, 1) == EV_CFL);
    CHECK(ev_run(f, 1, 1, 1, 1, 1, 1, 3) == EV_PATH);
    CHECK(ev_paths() & EV_SCALAR);
    for (int path = EV_SCALAR; path <= EV_AVX512F; path *= 2) {
        if (!(ev_paths() & (unsigned)path)) {
            CHECK(ev_run(f, 1, 1, 1, 1, 1, 1, path) == EV_PATH);
            continue;
        }
        memset(f, 0, sizeof(f));
        f[0] = INT32_MIN;
        CHECK(ev_run(f, 18, 1, 0, 1, 1, 1, path) == EV_RANGE);
        f[0] = 0;
        /* Force a single interior lane over each limit in turn. */
        f[2] = INT32_MAX / 512;
        f[36 + 3] = 4;
        CHECK(ev_run(f, 18, 1, 1, 64, 64, 64, path) == EV_RANGE);
        memset(f, 0, sizeof(f));
        f[2] = 2;
        for (int i = 36; i < 54; ++i)
            f[i] = INT32_MAX / 256;
        CHECK(ev_run(f, 18, 1, 1, 64, 64, 64, path) == EV_RANGE);
    }
}

static uint32_t sample(void)
{
    static uint32_t state = 928374;
    state = state * UINT32_C(1664525) + UINT32_C(1013904223);
    return state;
}

int main(void)
{
    certificates();
    boundaries();
    const int32_t coeff[][3] = {
        {16383,0,1}, {1,32765,1}, {1,-16381,24574}, {1,0,1},
        {40,-25,40}, {127,0,129}, {96,40,75}, {64,-1,2}
    };
    int rejected = 0;
    for (int trial = 0; trial < 4000; ++trial) {
        const int32_t *abc = coeff[trial % 8];
        const int32_t a = abc[0], b = abc[1], c = abc[2];
        const int32_t vl = INT32_MAX / (2 * (b + 2 * c + abs(b)));
        const int32_t sl = INT32_MAX / (4 * a);
        const size_t nx = 1 + (sample() >> 6) % 101, ny = 1 + (sample() >> 6) % 17;
        const size_t count = 5 * nx * ny, bytes = count * sizeof(int32_t);
        const size_t steps = (sample() >> 7) % 20;
        int32_t *base = malloc(bytes), *ref = malloc(bytes), *cmp = malloc(bytes);
        CHECK(base && ref && cmp);
        for (size_t i = 0; i < count; ++i) {
            int32_t lim = i < 2 * nx * ny ? vl : sl;
            switch (trial / 8 % 5) {
            case 0: base[i] = (sample() >> 16 & 1) ? lim : -lim; break;
            case 1: base[i] = (int32_t)(sample() % (uint32_t)(2 * lim + 1)) - lim; break;
            case 2: base[i] = i < 2 * nx * ny ? 0 : lim; break;
            case 3: base[i] = i < 2 * nx * ny ? lim : 0; break;
            default: base[i] = (int32_t)(sample() % 4096) - 2048;
            }
        }
        memcpy(ref, base, bytes);
        int code = ev_run(ref, nx, ny, steps, a, b, c, EV_SCALAR);
        CHECK(code == EV_OK || code == EV_RANGE);
        rejected += code == EV_RANGE;
        for (int path = EV_AVX2; path <= EV_AVX512F; path *= 2) {
            if (!(ev_paths() & (unsigned)path))
                continue;
            memcpy(cmp, base, bytes);
            CHECK(ev_run(cmp, nx, ny, steps, a, b, c, path) == code);
            if (code == EV_OK)
                CHECK(memcmp(cmp, ref, bytes) == 0);
        }
        free(base);
        free(ref);
        free(cmp);
    }
    CHECK(rejected == 1520);
    printf("native paths=%u accepted=%d range_rejected=%d\n", ev_paths(), 4000 - rejected, rejected);
    return 0;
}
