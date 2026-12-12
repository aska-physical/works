#include "dsp.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define CHECK(test) do {                                                     \
    if (!(test)) {                                                           \
        fprintf(stderr, "native test failed at line %d: %s\n", __LINE__, #test); \
        exit(EXIT_FAILURE);                                                  \
    }                                                                        \
} while (0)

static const char *const names[] = {"auto", "scalar", "avx2", "avx512f"};

static void fill(int16_t *v, size_t n, uint32_t seed)
{
    for (size_t i = 0; i < n; ++i) {
        seed = 1664525u * seed + 1013904223u;
        v[i] = (int16_t)((int32_t)(seed >> 16) - 32768);
    }
}

static void invalid_args(void)
{
    int16_t x = 1, y = 91, state[4] = {0}, b[5] = {0};
    CHECK(dsp_available(DSP_AUTO) && dsp_available(DSP_SCALAR));
    CHECK(dsp_best() > DSP_AUTO && dsp_available(dsp_best()));
    CHECK(!dsp_available(-1) && !dsp_available(4));
    CHECK(dsp_fir(4, &x, 1, b, 1, &y) == DSP_INVALID);
    CHECK(dsp_fir(0, &x, SIZE_MAX, b, 1, &y) == DSP_INVALID);
    CHECK(dsp_fir(0, &x, 0, b, 1, &y) == DSP_INVALID);
    CHECK(dsp_fir(0, &x, 1, b, 0, &y) == DSP_INVALID);
    CHECK(dsp_fir(0, &x, 1, b, DSP_MAX_TAPS + 1, &y) == DSP_INVALID);
    CHECK(dsp_fir(0, NULL, 1, b, 1, &y) == DSP_INVALID);
    CHECK(dsp_fir(0, &x, 1, NULL, 1, &y) == DSP_INVALID);
    CHECK(dsp_fir(0, &x, 1, b, 1, NULL) == DSP_INVALID);
    CHECK(dsp_sos(-1, &x, 1, 1, b, 1, state, &y) == DSP_INVALID);
    CHECK(dsp_sos(0, &x, SIZE_MAX, 1, b, 1, state, &y) == DSP_INVALID);
    CHECK(dsp_sos(0, &x, 1, SIZE_MAX, b, 1, state, &y) == DSP_INVALID);
    CHECK(dsp_sos(0, &x, 1, 8, b, SIZE_MAX / 16, state, &y) == DSP_INVALID);
    CHECK(dsp_sos(0, &x, 1, 1, b, SIZE_MAX, state, &y) == DSP_INVALID);
    CHECK(dsp_sos(0, &x, 0, 1, b, 1, state, &y) == DSP_INVALID);
    CHECK(dsp_sos(0, &x, 1, 0, b, 1, state, &y) == DSP_INVALID);
    CHECK(dsp_sos(0, &x, 1, 1, b, 0, state, &y) == DSP_INVALID);
    CHECK(dsp_sos(0, &x, 1, 1, b, 1, NULL, &y) == DSP_INVALID);
    CHECK(y == 91 && state[0] == 0);
}

static void check_fir(int isa)
{
    enum { N = 263, T = 129 };
    int16_t x[N], y[N], ref[N], b[T];
    fill(x, N, 37);
    fill(b, T, 41);
    for (size_t t = 1; t <= T; ++t) {
        CHECK(dsp_fir(DSP_SCALAR, x, N, b, t, ref) == DSP_OK);
        CHECK(dsp_fir(isa, x, N, b, t, y) == DSP_OK);
        CHECK(memcmp(ref, y, sizeof(y)) == 0);
    }
    for (size_t i = 0; i < N; ++i) {
        x[i] = i % 2 ? -1 : 1;
    }
    b[0] = 8192;
    CHECK(dsp_fir(isa, x, N, b, 1, y) == DSP_OK);
    CHECK(memcmp(x, y, sizeof(y)) == 0);
    for (size_t i = 0; i < N; ++i)
        x[i] = INT16_MIN;
    for (size_t i = 0; i < T; ++i)
        b[i] = INT16_MIN;
    CHECK(dsp_fir(isa, x, N, b, T, y) == DSP_OK);
    for (size_t i = 0; i < N; ++i)
        CHECK(y[i] == INT16_MAX);
}

/* Both signs of the rounded steady-state value exceed the signed 32-bit
 * range. Exercise the AVX2 clipping guard in both vector loops. */
static void check_long_fir(void)
{
    enum { T = 32770, N = T - 1 + 20 };
    static int16_t x[N], taps_long[T], y[N];
    if (!dsp_available(DSP_AVX2))
        return;
    for (size_t i = 0; i < N; ++i)
        x[i] = i % 2 ? INT16_MAX : INT16_MIN;
    memcpy(taps_long, x, sizeof(taps_long));
    CHECK(dsp_fir(DSP_AVX2, x, N, taps_long, T, y) == DSP_OK);
    for (size_t i = 0; i < N; ++i)
        CHECK(y[i] == (i % 2 ? INT16_MIN : INT16_MAX));
}

static void check_sos(int isa)
{
    enum { N = 53, C = 23, S = 4 };
    int16_t x[N * C], y[N * C], ref[N * C], b[S * 5];
    int16_t start[S * 4 * C], ref_state[S * 4 * C], state[S * 4 * C];
    fill(x, N * C, 47);
    fill(b, S * 5, 53);
    fill(start, S * 4 * C, 59);
    b[3] = INT16_MIN;
    for (size_t c = 1; c <= C; ++c) {
        size_t start_bytes = sizeof(*start) * S * 4 * c;
        memcpy(ref_state, start, start_bytes);
        memcpy(state, start, start_bytes);
        CHECK(dsp_sos(DSP_SCALAR, x, N, c, b, S, ref_state, ref) == DSP_OK);
        CHECK(dsp_sos(isa, x, 7, c, b, S, state, y) == DSP_OK);
        CHECK(dsp_sos(isa, x + 7 * c, N - 7, c, b, S, state, y + 7 * c) == DSP_OK);
        CHECK(memcmp(ref, y, N * c * sizeof(*y)) == 0);
        CHECK(memcmp(ref_state, state, start_bytes) == 0);
    }
}

/* A(z) = 1 + z^-1 + 3/16 z^-2. Exact poles -3/4 and -1/4, yet
 * rounding the delay state drives a zero-input response to a two-cycle.
 * No half ties occur on this orbit. */
static void check_cycle(int isa)
{
    enum { N = 65, C = 17 };
    const int16_t b[5] = {16384, 0, 0, 16384, 3072};
    const int16_t x[N * C] = {0};
    int16_t y[N * C], state[4 * C] = {0};
    for (size_t c = 0; c < C; ++c) {
        state[2 * C + c] = c % 2 ? -4 : 4;
        state[3 * C + c] = c % 2 ? 4 : -4;
    }
    CHECK(dsp_sos(isa, x, N, C, b, 1, state, y) == DSP_OK);
    for (size_t n = 0; n < N; ++n) {
        int expected = n == 0 ? -3 : n == 1 ? 2 : n % 2 ? 1 : -1;
        for (size_t c = 0; c < C; ++c)
            CHECK(y[n * C + c] == (c % 2 ? -expected : expected));
    }
}

static void smoke(void)
{
    invalid_args();
    check_long_fir();
    for (int isa = DSP_AUTO; isa <= DSP_AVX512F; ++isa) {
        if (!dsp_available(isa)) {
            int16_t x = 1, y = 91, state[4] = {0}, b[5] = {0};
            CHECK(dsp_fir(isa, &x, 1, b, 1, &y) == DSP_UNAVAILABLE);
            CHECK(dsp_sos(isa, &x, 1, 1, b, 1, state, &y) == DSP_UNAVAILABLE);
            CHECK(y == 91 && state[0] == 0);
            continue;
        }
        check_fir(isa);
        check_sos(isa);
        check_cycle(isa);
    }
    printf("Native checks passed (auto = %s)\n", names[dsp_best()]);
}

/* Median CPU time over five batches. Verify the full timed output against
 * a reference before printing any measurement. */
enum { COUNT = 262144, TAPS = 127, CHANNELS = 32, SECTIONS = 4 };
static int16_t signal_in[COUNT], signal_out[COUNT], reference[COUNT];
static int16_t taps[TAPS], coeff[5 * SECTIONS], history[SECTIONS * 4 * CHANNELS];

static void run_batch(int isa, int is_sos, int repeats, int16_t *out)
{
    for (int i = 0; i < repeats; ++i) {
        if (is_sos) {
            memset(history, 0, sizeof(history));
            CHECK(dsp_sos(isa, signal_in, COUNT / CHANNELS, CHANNELS,
                          coeff, SECTIONS, history, out) == DSP_OK);
        } else {
            CHECK(dsp_fir(isa, signal_in, COUNT, taps, TAPS, out) == DSP_OK);
        }
    }
}

static double median_time(int isa, int is_sos, int repeats)
{
    double times[5];
    for (int j = 0; j < 5; ++j) {
        clock_t start = clock();
        run_batch(isa, is_sos, repeats, signal_out);
        clock_t end = clock();
        CHECK(start != (clock_t)-1 && end > start);
        CHECK(memcmp(reference, signal_out, sizeof(reference)) == 0);
        double elapsed = (double)(end - start) / CLOCKS_PER_SEC;
        int k = j;
        while (k && times[k - 1] > elapsed) {
            times[k] = times[k - 1];
            --k;
        }
        times[k] = elapsed;
    }
    return times[2];
}

static void benchmark(void)
{
    fill(signal_in, COUNT, 61);
    fill(taps, TAPS, 67);
    for (size_t i = 0; i < TAPS; ++i)
        taps[i] /= 64;
    const int16_t section[5] = {6144, 2048, -1024, -12288, 4096};
    for (size_t i = 0; i < SECTIONS; ++i)
        memcpy(coeff + i * 5, section, sizeof(section));

    printf("FIR %d taps, SOS %d sections x %d channels, %d output samples per call\n",
           TAPS, SECTIONS, CHANNELS, COUNT);
    for (int is_sos = 0; is_sos <= 1; ++is_sos) {
        int repeats = is_sos ? 8 : 4;
        run_batch(DSP_SCALAR, is_sos, 1, reference);
        double baseline = 0;
        for (int isa = DSP_SCALAR; isa <= DSP_AVX512F; ++isa) {
            if (!dsp_available(isa))
                continue;
            run_batch(isa, is_sos, 1, signal_out);
            double elapsed = median_time(isa, is_sos, repeats);
            if (isa == DSP_SCALAR)
                baseline = elapsed;
            printf("%s %-8s %8.2f Msamples/s %5.2fx\n", is_sos ? "SOS" : "FIR",
                   names[isa], COUNT * repeats / elapsed / 1e6, baseline / elapsed);
        }
    }
}

int main(int argc, char **argv)
{
    if (argc == 1)
        smoke();
    else if (argc == 2 && strcmp(argv[1], "--bench") == 0)
        benchmark();
    else {
        fprintf(stderr, "usage: %s [--bench]\n", argv[0]);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
