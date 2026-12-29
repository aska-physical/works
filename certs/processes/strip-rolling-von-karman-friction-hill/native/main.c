#include "engine.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { MAX_ROWS = 1 << 20, TAIL_TEST = 64, TRIALS = 7 };

static const struct {
    const char *name;
    void (*run)(const uint32_t *const [], uint32_t *, size_t);
} engines[] = {
    {"scalar", scalar}, {"AVX2", avx2}, {"AVX-512F", avx512}
};

enum { COUNT = sizeof engines / sizeof engines[0] };

/* The x86 target reads little-endian words directly. Separate allocations
   put the end of every column against its own sanitiser red zone. */
static size_t read_table(FILE *file, uint32_t *columns[COLS + 1])
{
    uint32_t header[3];
    if (fread(header, sizeof header, 1, file) != 1 ||
        memcmp(header, "ROLL", 4) != 0 || header[2] != COLS ||
        header[1] == 0 || header[1] > MAX_ROWS)
        return 0;

    size_t n = header[1];
    for (size_t j = 0; j <= COLS; ++j) {
        columns[j] = malloc(n * sizeof(uint32_t));
        if (!columns[j] || fread(columns[j], sizeof(uint32_t), n, file) != n)
            return 0;
    }
    return fgetc(file) == EOF && !ferror(file) ? n : 0;
}

static int compare(size_t k, const uint32_t *out, const uint32_t *expected,
                   size_t offset, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        if (out[i] != expected[i]) {
            fprintf(stderr, "%s mismatch at row %zu (offset %zu, length %zu): "
                    "got %08" PRIx32 ", expected %08" PRIx32 "\n",
                    engines[k].name, offset + i, offset, n, out[i], expected[i]);
            return 0;
        }
    }
    return 1;
}

static int check_span(const uint32_t *const in[COLS], const uint32_t *expected,
                      uint32_t *buffer, size_t offset, size_t n, int right_guard)
{
    const uint32_t *start[COLS];
    for (size_t j = 0; j < COLS; ++j)
        start[j] = in[j] + offset;

    uint32_t *out = buffer + offset + 1;
    const uint32_t guard = UINT32_C(0xd46af319);
    for (size_t k = 0; k < COUNT; ++k) {
        out[-1] = guard;
        if (right_guard)
            out[n] = guard;
        for (size_t i = 0; i < n; ++i)
            out[i] = ~expected[offset + i];
        engines[k].run(start, out, n);
        if (out[-1] != guard || (right_guard && out[n] != guard)) {
            fprintf(stderr, "%s guard mismatch at offset %zu, length %zu\n",
                    engines[k].name, offset, n);
            return 0;
        }
        if (!compare(k, out, expected + offset, offset, n))
            return 0;
    }
    return 1;
}

static int by_time(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static int benchmark(const uint32_t *const in[COLS], const uint32_t *expected,
                     uint32_t *out, size_t n)
{
    const size_t passes = ((1u << 22) + n - 1) / n;
    double times[COUNT][TRIALS];

    /* Rotate the starting engine. Warm up immediately before each trial.
       Only repeated whole-table calls are inside the CPU time interval. */
    for (size_t t = 0; t < TRIALS; ++t) {
        for (size_t j = 0; j < COUNT; ++j) {
            size_t k = (j + t) % COUNT;
            engines[k].run(in, out, n);
            clock_t begin = clock();
            for (size_t pass = 0; pass < passes; ++pass)
                engines[k].run(in, out, n);
            clock_t end = clock();
            if (begin == (clock_t)-1 || end == (clock_t)-1 || end <= begin) {
                fputs("CPU timer unavailable or interval too short\n", stderr);
                return 0;
            }
            times[k][t] = ((double)end - (double)begin) * 1e9 /
                          (CLOCKS_PER_SEC * (double)passes * n);
            if (!compare(k, out, expected, 0, n))
                return 0;
        }
    }

    printf("CPU ns/row, %d trials of %zu passes over %zu rows\n", TRIALS, passes, n);
    for (size_t k = 0; k < COUNT; ++k) {
        printf("%-9s", engines[k].name);
        for (size_t t = 0; t < TRIALS; ++t)
            printf(" %8.3f", times[k][t]);
        qsort(times[k], TRIALS, sizeof(double), by_time);
        double median = times[k][TRIALS / 2];
        printf("   median %.3f   %.2fx\n", median, times[0][TRIALS / 2] / median);
    }
    return 1;
}

int main(int argc, char **argv)
{
    if (argc != 2 && !(argc == 3 && strcmp(argv[2], "--bench") == 0)) {
        fputs("invalid arguments, expected TABLE [--bench]\n", stderr);
        return 2;
    }
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fputs("AVX2 and AVX-512F are both required\n", stderr);
        return 3;
    }

    uint32_t *columns[COLS + 1] = {0};
    const uint32_t *in[COLS];
    uint32_t *buffer = NULL;
    int status = 2;
    FILE *file = fopen(argv[1], "rb");
    size_t n = file ? read_table(file, columns) : 0;
    if (file && fclose(file) != 0)
        n = 0;
    if (!n) {
        fputs("invalid table header, size or read\n", stderr);
        goto done;
    }
    for (size_t j = 0; j < COLS; ++j)
        in[j] = columns[j];
    const uint32_t *expected = columns[COLS];
    for (size_t i = 0; i < n; ++i) {
        if (!valid_row(in, i)) {
            fprintf(stderr, "invalid fields at row %zu\n", i);
            goto done;
        }
    }

    status = 1;
    buffer = malloc((n + 1) * sizeof *buffer);
    if (!buffer) {
        fputs("cannot allocate output\n", stderr);
        goto done;
    }
    if (!check_span(in, expected, buffer, 0, n, 0))
        goto done;
    size_t limit = n < TAIL_TEST ? n : TAIL_TEST;
    for (size_t len = 0; len <= limit; ++len) {
        if (!check_span(in, expected, buffer, 0, len, len < n) ||
            !check_span(in, expected, buffer, n - len, len, 0))
            goto done;
    }
    printf("%zu rows, prefix and suffix lengths 0..%zu, "
           "scalar/AVX2/AVX-512F: 0 differing bits\n", n, limit);
    if (argc == 3 && !benchmark(in, expected, buffer, n))
        goto done;
    status = 0;

done:
    free(buffer);
    for (size_t j = 0; j <= COLS; ++j)
        free(columns[j]);
    return status;
}
