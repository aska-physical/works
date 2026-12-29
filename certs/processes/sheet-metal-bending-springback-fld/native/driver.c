#include "kernels.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { GUARD = 16, TRIALS = 7, MAX_ROWS = 1048576 };
enum { MISMATCH = 1, INVALID = 2, FAILURE = 3 };

struct table {
    size_t rows;
    int32_t *storage[INPUTS + 2 * OUTPUTS];
    int32_t *columns[INPUTS + OUTPUTS];
    int32_t *scratch[OUTPUTS];
};

struct kernel {
    const char *name;
    void (*apply)(const int32_t *const [], int32_t *const [], size_t);
};

static uint32_t little32(const unsigned char *p)
{
    return p[0] | (uint32_t)p[1] << 8 | (uint32_t)p[2] << 16 | (uint32_t)p[3] << 24;
}

/* Spread simultaneous streams across cache sets. Leading padding keeps
   the last input element at the allocation boundary for tail checks. */
static int32_t *allocate(struct table *t, size_t index, size_t length)
{
    size_t pad = 16 * index;
    int32_t *base = malloc((length + pad) * sizeof *base);
    t->storage[index] = base;
    return base ? base + pad : NULL;
}

static int read_table(FILE *file, struct table *t)
{
    static const int32_t lo[INPUTS] = {1, 1, 1, 1, 1, 1, 1, -15,
                                      1550000000, -550000000, 1050000000};
    static const int32_t hi[INPUTS] = {64, 16, 16, 63, 16, 255, 512, 16,
                                      1650000000, -530000000, 1100000000};
    unsigned char header[12];
    if (fread(header, 1, sizeof header, file) != sizeof header ||
        memcmp(header, "BENDTAB1", 8) != 0)
        return INVALID;
    t->rows = little32(header + 8);
    if (t->rows == 0 || t->rows > MAX_ROWS)
        return INVALID;

    for (size_t col = 0; col < INPUTS + OUTPUTS; ++col) {
        int32_t *v = t->columns[col] = allocate(t, col, t->rows);
        if (!v)
            return FAILURE;
        if (fread(v, sizeof *v, t->rows, file) != t->rows)
            return INVALID;
        for (size_t i = 0; i < t->rows; ++i) {
            uint32_t word = little32((const unsigned char *)&v[i]);
            memcpy(&v[i], &word, sizeof word);
            if (col < INPUTS && (v[i] < lo[col] || v[i] > hi[col]))
                return INVALID;
        }
    }
    if (fgetc(file) != EOF || ferror(file))
        return INVALID;
    for (size_t col = 0; col < OUTPUTS; ++col) {
        t->scratch[col] = allocate(t, INPUTS + OUTPUTS + col, t->rows + 2 * GUARD);
        if (!t->scratch[col])
            return FAILURE;
    }
    return 0;
}

/* Keep setup and comparison out of the timed interval. Poison every result
   with its bitwise complement so skipping a write cannot pass by chance. */
static int run(const struct kernel *k, const struct table *t, size_t first,
               size_t rows, size_t repeats, double *seconds)
{
    const int32_t *x[INPUTS];
    int32_t *y[OUTPUTS];
    for (size_t c = 0; c < INPUTS; ++c)
        x[c] = t->columns[c] + first;
    for (size_t c = 0; c < OUTPUTS; ++c) {
        y[c] = t->scratch[c] + GUARD + first;
        for (size_t i = 0; i < GUARD; ++i) {
            (y[c] - GUARD)[i] = INT32_MIN;
            y[c][rows + i] = INT32_MIN;
        }
        for (size_t i = 0; i < rows; ++i)
            y[c][i] = ~t->columns[INPUTS + c][first + i];
    }

    clock_t start = seconds ? clock() : 0;
    for (size_t rep = 0; rep < repeats; ++rep)
        k->apply(x, y, rows);
    if (seconds) {
        clock_t stop = clock();
        if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start)
            return FAILURE;
        *seconds = ((double)stop - (double)start) / CLOCKS_PER_SEC;
    }

    for (size_t c = 0; c < OUTPUTS; ++c) {
        for (size_t i = 0; i < GUARD; ++i) {
            if ((y[c] - GUARD)[i] != INT32_MIN || y[c][rows + i] != INT32_MIN) {
                fprintf(stderr, "mismatch: %s guard column=%zu first=%zu rows=%zu\n",
                        k->name, c, first, rows);
                return MISMATCH;
            }
        }
        const int32_t *expected = t->columns[INPUTS + c] + first;
        for (size_t i = 0; i < rows; ++i) {
            if (y[c][i] != expected[i]) {
                fprintf(stderr, "mismatch: %s column=%zu row=%zu got=%" PRId32
                        " expected=%" PRId32 "\n", k->name, c, first + i,
                        y[c][i], expected[i]);
                return MISMATCH;
            }
        }
    }
    return 0;
}

static int verify(const struct kernel *k, const struct table *t)
{
    int code = run(k, t, 0, t->rows, 1, NULL);
    if (code)
        return code;
    /* Suffixes end at the allocation boundary, including the empty span. */
    for (size_t n = 0; n <= 33 && n <= t->rows; ++n) {
        code = run(k, t, 0, n, 1, NULL);
        if (code)
            return code;
        code = run(k, t, t->rows - n, n, 1, NULL);
        if (code)
            return code;
    }
    for (size_t n = 1024; n < 1040 && n <= t->rows; ++n) {
        code = run(k, t, t->rows - n, n, 1, NULL);
        if (code)
            return code;
    }
    printf("%s rows=%zu bits=%zu differing_bits=0\n", k->name, t->rows,
           t->rows * OUTPUTS * 32);
    return 0;
}

static int order(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static int benchmark(const struct kernel *kernels, size_t count, const struct table *t)
{
    size_t repeats = (1u << 23) / t->rows;
    double times[3][TRIALS];
    printf("CPU seconds per trial, %zu passes of %zu rows\n", repeats, t->rows);
    for (size_t trial = 0; trial < TRIALS; ++trial) {
        for (size_t j = 0; j < count; ++j) {
            size_t i = (j + trial) % count;
            int code = run(kernels + i, t, 0, t->rows, repeats, &times[i][trial]);
            if (code)
                return code;
        }
    }
    for (size_t i = 0; i < count; ++i) {
        printf("%s", kernels[i].name);
        for (size_t j = 0; j < TRIALS; ++j)
            printf(" %.6f", times[i][j]);
        qsort(times[i], TRIALS, sizeof(double), order);
        double median = times[i][TRIALS / 2];
        printf(" median=%.6f Mrows/s=%.2f speedup=%.2fx\n",
               median, repeats * t->rows / (median * 1e6), times[0][TRIALS / 2] / median);
    }
    return 0;
}

int main(int argc, char **argv)
{
    if (argc < 2 || argc > 3 || (argc == 3 && strcmp(argv[2], "--bench"))) {
        fputs("usage: verify TABLE [--bench]\n", stderr);
        return FAILURE;
    }
    FILE *file = fopen(argv[1], "rb");
    if (!file) {
        perror("table");
        return FAILURE;
    }
    struct table t = {0};
    int code = read_table(file, &t);
    if (fclose(file) != 0)
        code = FAILURE;
    struct kernel kernels[3] = {{"scalar", scalar}};
    size_t count = 1;
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__))
    if (__builtin_cpu_supports("avx2"))
        kernels[count++] = (struct kernel){"AVX2", avx2};
    if (__builtin_cpu_supports("avx512f"))
        kernels[count++] = (struct kernel){"AVX-512F", avx512};
#endif
    for (size_t i = 0; !code && i < count; ++i)
        code = verify(kernels + i, &t);
    if (!code) {
        size_t false_safe = 0, false_split = 0;
        for (size_t i = 0; i < t.rows; ++i) {
            int exact = t.columns[INPUTS + EXACT_SPLIT][i];
            int rounded = t.columns[INPUTS + ROUNDED_SPLIT][i];
            false_safe += exact && !rounded;
            false_split += !exact && rounded;
        }
        printf("binary32 false_safe=%zu false_split=%zu\n", false_safe, false_split);
        if (argc == 3)
            code = benchmark(kernels, count, &t);
    }
    for (size_t c = 0; c < INPUTS + 2 * OUTPUTS; ++c)
        free(t.storage[c]);
    if (code == INVALID)
        fputs("invalid: table framing, length or input range\n", stderr);
    if (code == FAILURE)
        fputs("table I/O, allocation or CPU timer failure\n", stderr);
    return code;
}
