#include "optics.h"

#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static _Alignas(64) Input input;
static _Alignas(64) Output expected, actual;
static Engine engines[MAX_ENGINES];
static size_t count;

static void fail(const char *why)
{
    fprintf(stderr, "native verification failed: %s\n", why);
    exit(EXIT_FAILURE);
}

static int matches(void)
{
    return memcmp(actual.v, expected.v, sizeof expected.v) == 0;
}

static void check(const Engine *engine, size_t n, size_t offset)
{
    /* Inactive lanes must retain their original sentinel. */
    memset(&actual, 0xa5, sizeof actual);
    engine->cascade(n, &input, &actual);
    engine->compose(n, &input, &actual);
    if (matches())
        return;
    for (int j = 0; j < OUTPUTS; ++j)
        for (size_t i = 0; i < CAPACITY; ++i)
            if (actual.v[j][i] != expected.v[j][i]) {
                fprintf(stderr, "%s row %zu field %d got %" PRId64
                        ", wanted %" PRId64 "\n", engine->name, offset + i + 1,
                        j, actual.v[j][i], expected.v[j][i]);
                fail("differing bits");
            }
}

/* Read exactly 58 space-separated decimal integers followed by LF.
 * Bound the row before converting. Reject embedded NUL and range errors. */
static int read_row(FILE *f, size_t i)
{
    char line[22 * (INPUTS + OUTPUTS)];
    size_t n = 0;
    int c;
    while ((c = fgetc(f)) != '\n') {
        if (c == EOF && n == 0 && !ferror(f))
            return 0;
        if (c == EOF || c == 0 || n == sizeof line - 1)
            fail("truncated or malformed input");
        line[n++] = (char)c;
    }
    line[n] = '\0';
    char *p = line;
    for (int k = 0; k < INPUTS + OUTPUTS; ++k) {
        if ((*p < '0' || *p > '9') && *p != '-')
            fail("expected a decimal integer");
        errno = 0;
        char *end;
        intmax_t value = strtoimax(p, &end, 10);
        if (errno || end == p || value < INT64_MIN || value > INT64_MAX)
            fail("invalid int64 field");
        if (*end != (k == INPUTS + OUTPUTS - 1 ? '\0' : ' '))
            fail("wrong field count or invalid separator");
        p = end + 1;
        if (k < INPUTS)
            input.v[k][i] = value;
        else
            expected.v[k - INPUTS][i] = value;
    }
    if (!in_range(&input, i))
        fail("input outside the proven multiplication range");
    return 1;
}

static void fixtures(const char *path, const char *rows)
{
    FILE *f = fopen(path, "rb");
    if (!f)
        fail("cannot open test vectors");
    size_t total = 0, outside = 0, impure = 0, negative = 0;
    for (;;) {
        memset(&expected, 0xa5, sizeof expected);
        size_t n = 0;
        while (n < CAPACITY && read_row(f, n))
            ++n;
        if (!n)
            break;
        for (size_t k = 0; k < count; ++k)
            check(&engines[k], n, total);
        for (size_t i = 0; i < n; ++i) {
            outside += actual.v[0][i] < 0 || actual.v[MARGIN][i] < 0;
            impure += actual.v[DEFECT][i] > 0;
            negative += actual.v[DEFECT][i] < 0;
        }
        total += n;
    }
    if (fclose(f) || !total)
        fail("empty or unreadable file");
    if (rows) {
        char text[3 * sizeof(size_t) + 1];
        if (snprintf(text, sizeof text, "%zu", total) <= 0 || strcmp(rows, text))
            fail("unexpected row count");
    }
    printf("native rows=%zu outside_cone=%zu positive_defect=%zu negative_defect=%zu"
           " differing_bits=0\n", total, outside, impure, negative);
}

/* Oracle for internal tests. Form (B A) S, reversing the association used
 * by the cascade kernels. Accumulate each square with its own sign. */
static void reference(size_t n)
{
    memset(&expected, 0xa5, sizeof expected);
    for (size_t i = 0; i < n; ++i) {
        if (!in_range(&input, i))
            fail("invalid internal test");
        int64_t d = 0, margin = 0;
        for (int r = 0; r < 4; ++r) {
            int64_t y = 0;
            for (int c = 0; c < 4; ++c) {
                int64_t x = 0;
                for (int k = 0; k < 4; ++k)
                    x += input.v[B + 4*r + k][i] * input.v[A + 4*k + c][i];
                expected.v[PRODUCT + 4*r + c][i] = x;
                y += input.v[STOKES + c][i] * x;
                d += (r == 0 && c == 0 ? 3 : -1) * x * x;
            }
            expected.v[r][i] = y;
            margin += r == 0 ? y*y : -y*y;
        }
        expected.v[MARGIN][i] = margin;
        expected.v[DEFECT][i] = d;
    }
}

static void stress(void)
{
    /* Include signed extrema, unequal scale factors, cancellations and all
     * vector remainders. The first lanes hit the exact arithmetic bounds. */
    for (size_t i = 0; i < CAPACITY; ++i)
        for (int j = 0; j < INPUTS; ++j) {
            int64_t v = (int)((i*73 + j*41 + i*j*11) % 511) - 255;
            if (i < 6) {
                int g = (j >= B) + (j >= STOKES);
                v = (size_t)g == i % 3 ? INT64_C(1) << 26 : 1;
                if (i >= 3)
                    v = -v;
            }
            input.v[j][i] = v;
        }
    for (size_t n = 0; n <= CAPACITY; ++n) {
        reference(n);
        for (size_t k = 0; k < count; ++k)
            check(&engines[k], n, 0);
    }
    if (actual.v[0][0] != (INT64_C(1) << 30) ||
        actual.v[MARGIN][3] != -(INT64_C(1) << 61) ||
        actual.v[DEFECT][0] != -(INT64_C(12) << 56))
        fail("extreme-value check");
    ++input.v[A][0];
    if (in_range(&input, 0))
        fail("missed one beyond limit");
    input.v[A][0] = INT64_MIN;
    if (in_range(&input, 0))
        fail("missed minimum signed integer");
}

/* Flip every bit of every input and output field once on each path.
 * On an all-ones row every input coordinate affects at least one output.
 * The tested lane rotates through full vectors and a scalar tail. */
static void mutations(void)
{
    enum { LANES = 17 };
    for (int j = 0; j < INPUTS; ++j)
        for (size_t i = 0; i < LANES; ++i)
            input.v[j][i] = 1;
    reference(LANES);
    size_t rejected = 0, by_range = 0;
    for (size_t k = 0; k < count; ++k) {
        const Engine *e = &engines[k];
        check(e, LANES, 0);
        for (int j = 0; j < INPUTS + OUTPUTS; ++j) {
            for (int bit = 0; bit < 64; ++bit) {
                int64_t mask = bit == 63 ? INT64_MIN : INT64_C(1) << bit;
                int lane = (j + bit) % LANES;
                if (j < INPUTS) {
                    input.v[j][lane] ^= mask;
                    int valid = in_range(&input, lane);
                    if (valid != (bit < 26))
                        fail("incorrect fault classification");
                    if (valid) {
                        e->cascade(LANES, &input, &actual);
                        e->compose(LANES, &input, &actual);
                        if (matches())
                            fail("input fault undetected");
                    } else {
                        ++by_range;
                    }
                    input.v[j][lane] ^= mask;
                } else {
                    actual.v[j - INPUTS][lane] ^= mask;
                    if (matches())
                        fail("output fault undetected");
                    actual.v[j - INPUTS][lane] ^= mask;
                }
                ++rejected;
            }
            check(e, LANES, 0);
        }
    }
    printf("native batch_lengths=%d mutations_rejected=%zu range_guard=%zu\n",
           CAPACITY + 1, rejected, by_range);
}

/* Average three Mueller projectors u u^T / 18 with u = (3, ±2, ±2, ±1).
 * Common denominator 54 per matrix, initial Stokes intensity 7. */
static void optical_batch(void)
{
    for (size_t i = 0; i < CAPACITY; ++i) {
        for (int stage = A; stage <= B; stage += 16) {
            for (int j = 0; j < 16; ++j)
                input.v[stage + j][i] = 0;
            for (int q = 0; q < 3; ++q) {
                unsigned bits = (unsigned)((i + stage) * 137 + q * 49);
                bits >>= 2*q;
                int u[4] = {3, bits & 1 ? -2 : 2, bits & 2 ? -2 : 2, bits & 4 ? -1 : 1};
                for (int j = 0; j < 16; ++j)
                    input.v[stage + j][i] += u[j / 4] * u[j % 4];
            }
        }
        input.v[STOKES][i] = 7;
        for (int j = 1; j < 4; ++j)
            input.v[STOKES + j][i] = (int)((i*j) % 7) - 3;
    }
    reference(CAPACITY);
}

static int ascending(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void benchmark(int composition)
{
    enum { TRIALS = 9, REPEATS = 16384 };
    double times[MAX_ENGINES][TRIALS];
    optical_batch();
    for (int trial = 0; trial < TRIALS; ++trial)
        for (size_t j = 0; j < count; ++j) {
            size_t k = (j + trial) % count;
            const Engine *e = &engines[k];
            Kernel kernel = composition ? e->compose : e->cascade;
            check(e, CAPACITY, 0);
            clock_t start = clock();
            for (int r = 0; r < REPEATS; ++r)
                kernel(CAPACITY, &input, &actual);
            clock_t stop = clock();
            if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start)
                fail("timer unavailable");
            if (!matches())
                fail("benchmark mismatch");
            times[k][trial] = 1e9 * (stop - start) / CLOCKS_PER_SEC / REPEATS / CAPACITY;
        }
    printf("%s median_cpu_ns/row trials=%d rows/trial=%d",
           composition ? "compose+defect" : "cascade+margin", TRIALS, REPEATS * CAPACITY);
    for (size_t k = 0; k < count; ++k) {
        qsort(times[k], TRIALS, sizeof(double), ascending);
        double ns = times[k][TRIALS / 2];
        printf(" %s=%.3f (%.2fx)", engines[k].name, ns, times[0][TRIALS / 2] / ns);
    }
    putchar('\n');
}

int main(int argc, char **argv)
{
    if ((argc != 2 && argc != 3) || (argc == 3 && strcmp(argv[1], "--bench") == 0))
        fail("usage: optics FILE [ROWS] | --bench");
    count = dispatch(engines);
    if (strcmp(argv[1], "--bench") == 0) {
        benchmark(0);
        benchmark(1);
    } else {
        printf("dispatch=%s testing", engines[count - 1].name);
        for (size_t k = 0; k < count; ++k)
            printf(" %s", engines[k].name);
        putchar('\n');
        fixtures(argv[1], argv[2]);
        stress();
        mutations();
    }
    return EXIT_SUCCESS;
}
