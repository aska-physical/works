#include "engine.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static struct engine engines[MAX_ENGINES];
static size_t available, faults;

static void fail(const char *message)
{
    fprintf(stderr, "native failure: %s\n", message);
    exit(EXIT_FAILURE);
}

/* Compare all active bits. Verify the poisoned suffix independently. */
static bool same(const int64_t *got, const int64_t *ref, size_t len)
{
    return memcmp(got, ref, len * sizeof(*got)) == 0;
}

static void check(const char *backend, const char *field, int64_t *got,
                  const int64_t *ref, size_t len)
{
    if (!same(got, ref, len)) {
        for (size_t i = 0; i < len; ++i) {
            if (got[i] != ref[i]) {
                fprintf(stderr, "%s %s[%zu] got %" PRId64 " expected %" PRId64 "\n",
                        backend, field, i, got[i], ref[i]);
                break;
            }
        }
        fail("differing bits");
    }
    for (size_t i = len; i < CAP; ++i)
        if ((uint64_t)got[i] != UINT64_C(0xa5a5a5a5a5a5a5a5))
            fail("write outside active lanes");
    if (len == 15) {
        for (size_t i = 0; i < len; ++i) {
            for (unsigned bit = 0; bit < 64; ++bit) {
                uint64_t changed = (uint64_t)ref[i] ^ (UINT64_C(1) << bit);
                memcpy(got + i, &changed, sizeof changed);
                if (same(got, ref, len))
                    fail("undetected bit flip");
                ++faults;
                got[i] = ref[i];
            }
        }
    }
}

/* In Z[y]/(y^2 + t^2 - x^2), Q is the coefficient of y in (x+y)^n.
 * This also works for x = +/-t, where y^2 = 0. After j steps the real
 * part is bounded by t^j and the y coefficient by j*t^(j-1). */
static int64_t amplitude(int64_t x, int64_t t, int n)
{
    int64_t real = 1, imag = 0;
    for (int j = 0; j < n; ++j) {
        const int64_t r = x*real - (t*t - x*x)*imag;
        imag = x*imag + real;
        real = r;
    }
    return imag;
}

/* Independent pair counting: lag k contributes 2(n-k) cos(2k beta).
 * Use t^(2k) T_k((2x^2-t^2)/t^2), rescaling the partial sum each step.
 * Absolute partial sums are bounded by n^2 t^(2n-2) <= INT32_MAX^2. */
static int64_t intensity(int64_t x, int64_t t, int n)
{
    const int64_t scale = t*t, phase = 2*x*x - scale;
    int64_t prev = 1, curr = phase, sum = n;
    for (int k = 1; k < n; ++k) {
        sum = scale*sum + 2*(n-k)*curr;
        if (k + 1 < n) {
            const int64_t next = 2*phase*curr - scale*scale*prev;
            prev = curr;
            curr = next;
        }
    }
    return sum;
}

static int64_t peak(int64_t t, int n, bool wide)
{
    const int64_t limit = wide ? INT64_MAX / 128 : INT32_MAX;
    int64_t q = n;
    for (int k = 1; k < n; ++k) {
        if (q > limit / t)
            return 0;
        q *= t;
    }
    return q;
}

static size_t peaks, zeros, full_width;

static void wave_batch(struct wave *w, size_t count, int n, bool wide, bool tails)
{
    const size_t padded = (count + 7) & ~(size_t)7;
    struct fringe ref;
    memset(&ref, 0xa5, sizeof ref);
    for (size_t i = 0; i < padded; ++i) {
        if (i >= count) {
            w->x[i] = w->x[0];
            w->t[i] = w->t[0];
        }
        const int64_t x = w->x[i], t = w->t[i];
        const int64_t bound = peak(t, n, wide);
        const int64_t q = amplitude(x, t, n);
        const int64_t aq = q < 0 ? -q : q;
        const bool dark = (x == 0 && n % 2 == 0) ||
                          ((2*x == t || 2*x == -t) && n % 3 == 0);
        if (aq > bound || (aq == bound) != (x == t || x == -t) || (q == 0) != dark)
            fail("principal peak or rational dark fringe");
        ref.q[i] = q;
        if (!wide) {
            ref.square[i] = intensity(x, t, n);
            if (ref.square[i] != q*q)
                fail("autocorrelation identity");
        }
        if (i < count) {
            peaks += aq == bound;
            zeros += dark;
            full_width += aq > UINT32_MAX;
        }
    }
    for (size_t b = 0; b < available; ++b) {
        for (size_t run = 0; run <= (tails ? 16u : 0u); ++run) {
            const size_t len = run == 0 ? padded : run-1;
            struct fringe got;
            memset(&got, 0xa5, sizeof got);
            engines[b].interference(w, &got, len, n, wide);
            check(engines[b].name, "Q", got.q, ref.q, len);
            check(engines[b].name, "intensity", got.square, ref.square, wide ? 0 : len);
        }
    }
}

static size_t verify_waves(bool wide)
{
    struct wave w;
    size_t total = 0;
    for (int n = 2; n <= 24; ++n) {
        size_t count = 0;
        for (int64_t t = 1; t <= 64 && peak(t, n, wide); ++t) {
            for (int64_t x = -t; x <= t; ++x) {
                w.x[count] = x;
                w.t[count++] = t;
                if (count == CAP) {
                    wave_batch(&w, count, n, wide, total == 0);
                    total += count;
                    count = 0;
                }
            }
        }
        if (count) {
            wave_batch(&w, count, n, wide, false);
            total += count;
        }
    }
    return total;
}

static int64_t gcd(int64_t a, int64_t b)
{
    while (b != 0) {
        const int64_t r = a % b;
        a = b;
        b = r;
    }
    return a;
}

static void put(struct grating *g, size_t i, int64_t d, int64_t a, int64_t wavelength,
                int64_t m, int64_t n, int64_t p, int64_t h)
{
    g->d[i] = d;
    g->a[i] = a;
    g->wavelength[i] = wavelength;
    g->m[i] = m;
    g->n[i] = n;
    g->p[i] = p;
    g->h[i] = h;
    g->inv[i] = ((INT64_C(1) << 32) + d - 1) / d;
}

static size_t evanescent, grazing, missing;

static void order_batch(struct grating *g, size_t count, bool tails)
{
    const size_t padded = (count + 7) & ~(size_t)7;
    struct orders ref;
    memset(&ref, 0xa5, sizeof ref);
    for (size_t i = 0; i < padded; ++i) {
        if (i >= count)
            put(g, i, 2, 1, 1, 0, 2, 0, 1);
        const int64_t d = g->d[i], m = g->m[i], h = g->h[i], p = g->p[i];
        const int64_t lo = -(h+p)*d, hi = (h-p)*d;
        const int64_t drift = m*g->wavelength[i]*h;
        ref.cutoff[i] = drift < lo || drift > hi ? -1 : (drift > lo && drift < hi);
        ref.missing[i] = m != 0 && m % (d / gcd(d, g->a[i])) == 0;
        int64_t sum = 0;
        for (int j = 0; j < g->n[i]; ++j)
            sum += m;
        ref.resolution[i] = sum < 0 ? -sum : sum;
        if (i < count) {
            evanescent += ref.cutoff[i] < 0;
            grazing += ref.cutoff[i] == 0;
            missing += ref.missing[i] != 0;
        }
    }
    for (size_t b = 0; b < available; ++b) {
        for (size_t run = 0; run <= (tails ? 16u : 0u); ++run) {
            const size_t len = run == 0 ? padded : run-1;
            struct orders got;
            memset(&got, 0xa5, sizeof got);
            engines[b].classify(g, &got, len);
            check(engines[b].name, "cutoff", got.cutoff, ref.cutoff, len);
            check(engines[b].name, "missing", got.missing, ref.missing, len);
            check(engines[b].name, "resolution", got.resolution, ref.resolution, len);
        }
    }
}

static void append(struct grating *g, size_t *rows, int64_t d, int64_t a,
                   int64_t wavelength, int64_t m, int64_t p, int64_t h)
{
    put(g, *rows % CAP, d, a, wavelength, m, 2 + *rows % 23, p, h);
    ++*rows;
    if (*rows % CAP == 0)
        order_batch(g, CAP, *rows == CAP);
}

static size_t verify_orders(void)
{
    struct grating g;
    size_t rows = 0;
    for (int d = 2; d <= 16; ++d)
        for (int a = 1; a < d; ++a)
            for (int wavelength = 1; wavelength <= 24; ++wavelength)
                for (int p = -4; p <= 4; ++p)
                    for (int m = -33; m <= 33; ++m)
                        append(&g, &rows, d, a, wavelength, m, p, 4);

    /* Force wide signed products, large unsigned dividends, exact divisibility
     * and adjacent nonmultiples for every supported spacing. */
    for (int d = 2; d <= 65535; ++d) {
        append(&g, &rows, d, d-1, 65535, -d, -32767, 32767);
        append(&g, &rows, d, d-1, 65535, d-1, 32767, 32767);
        append(&g, &rows, d, d-1, 65535, 65535, 1, 32767);
        append(&g, &rows, d, d-1, 1, -65535, -1, 32767);
    }
    if (rows % CAP)
        order_batch(&g, rows % CAP, false);
    return rows;
}

enum { TRIALS = 7, REPEATS = 8192 };

static int compare_time(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void benchmark(void)
{
    struct wave w;
    struct grating g;
    const char *tasks[] = {"Q+square", "wide-Q", "orders"};
    printf("bench CPU time, %d trials, %d rows/trial, n=16 for waves\n",
           TRIALS, REPEATS*CAP);
    for (int task = 0; task < 3; ++task) {
        double times[MAX_ENGINES][TRIALS];
        for (int i = 0; i < CAP; ++i) {
            const int t = task == 0 ? 3 : 10;
            w.t[i] = t;
            w.x[i] = i % (2*t+1) - t;
            const int d = 2 + i % 63;
            put(&g, i, d, 1 + i % (d-1), 1 + i % 24, i % 33 - 16, 2 + i % 23,
                i % 9 - 4, 4);
        }
        for (size_t trial = 0; trial < TRIALS; ++trial) {
            for (size_t k = 0; k < available; ++k) {
                const size_t b = (k + trial) % available;
                struct fringe f;
                struct orders o;
                const clock_t start = clock();
                if (task == 2) {
                    for (int r = 0; r < REPEATS; ++r)
                        engines[b].classify(&g, &o, CAP);
                } else {
                    for (int r = 0; r < REPEATS; ++r)
                        engines[b].interference(&w, &f, CAP, 16, task == 1);
                }
                const clock_t end = clock();
                if (start == (clock_t)-1 || end == (clock_t)-1 || end <= start)
                    fail("insufficient timer resolution");
                times[b][trial] = 1e9 * (double)(end-start) / CLOCKS_PER_SEC / (REPEATS*CAP);
                if (task == 2 ? o.resolution[0] != 32 : f.q[0] != -peak(w.t[0], 16, task == 1))
                    fail("benchmark result");
            }
        }
        for (size_t b = 0; b < available; ++b) {
            qsort(times[b], TRIALS, sizeof(double), compare_time);
            const double median = times[b][TRIALS / 2];
            printf("bench %-8s %-7s median=%.3f ns/row speedup=%.2fx\n",
                   tasks[task], engines[b].name, median, times[0][TRIALS / 2]/median);
        }
    }
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench") != 0))
        fail("usage: verifier [--bench]");
    available = detect_engines(engines);
    printf("native engines");
    for (size_t i = 0; i < available; ++i)
        printf(" %s", engines[i].name);
    printf(" (preferred %s)\n", engines[available-1].name);

    const size_t narrow = verify_waves(false);
    const size_t wide = verify_waves(true);
    const size_t orders = verify_orders();
    if (narrow != 20984 || wide != 40943 || orders != 1998776 ||
        !full_width || !peaks || !zeros || !grazing || !evanescent || !missing ||
        faults != 6 * 15 * 64 * available)
        fail("coverage");
    printf("native Q+square=%zu wide-Q=%zu above-uint32=%zu peaks=%zu zeros=%zu\n",
           narrow, wide, full_width, peaks, zeros);
    printf("native orders=%zu grazing=%zu evanescent=%zu missing=%zu\n",
           orders, grazing, evanescent, missing);
    printf("native PASS differing_bits=0 mutations_rejected=%zu\n", faults);
    if (argc == 2)
        benchmark();
    return EXIT_SUCCESS;
}
