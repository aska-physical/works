#include "kernels.h"
#include <errno.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { DESIGNS = 8195, PATHS = 3, TRIALS = 7, REPEATS = 1024 };
static const char *const paths[PATHS] = {"scalar", "AVX2", "AVX-512F"};

static int32_t vessels[V_INPUTS * DESIGNS], columns[C_INPUTS * DESIGNS];
static int32_t expected_v[V_OUTPUTS * DESIGNS], expected_c[C_OUTPUTS * DESIGNS];
static int32_t results_v[V_OUTPUTS * DESIGNS], results_c[C_OUTPUTS * DESIGNS];

struct model {
    const char *name;
    const int32_t *input, *expected;
    int32_t *results;
    size_t fields;
    kernel *run[PATHS];
};

static const struct model vessel = {
    "vessel", vessels, expected_v, results_v, V_OUTPUTS,
    {vessels_scalar, vessels_avx2, vessels_avx512f}
};
static const struct model column = {
    "column", columns, expected_c, results_c, C_OUTPUTS,
    {columns_scalar, columns_avx2, columns_avx512f}
};

/* Reject an out-of-range input before any squaring or SIMD arithmetic. */
static bool valid(const int32_t *v, const int32_t *c)
{
    const int32_t q = c[TEN_K];
    return 1 <= v[A] && v[A] < v[B] && v[B] <= 16
        && 1 <= v[P_IN] && v[P_IN] <= 32 && 0 <= v[P_OUT] && v[P_OUT] <= 32
        && 1 <= v[V_YIELD] && v[V_YIELD] <= 128
        && 1 <= c[E_DIV_10] && c[E_DIV_10] <= 20000
        && 1 <= c[LENGTH_RATIO] && c[LENGTH_RATIO] <= 160
        && (q == 5 || q == 7 || q == 10 || q == 20)
        && 1 <= c[C_YIELD] && c[C_YIELD] <= 20;
}

static bool read_line(FILE *stream, int32_t *row, size_t fields)
{
    char buffer[512], *p = buffer;
    if (!fgets(buffer, sizeof buffer, stream) || !strchr(buffer, '\n')) {
        return false;
    }
    for (size_t i = 0; i < fields; ++i) {
        char *end;
        errno = 0;
        const long value = strtol(p, &end, 10);
        if (errno || end == p || value < INT32_MIN || value > INT32_MAX
                || *end != (i + 1 == fields ? '\n' : ' ')) {
            return false;
        }
        row[i] = (int32_t)value;
        p = end + 1;
    }
    return true;
}

static void scatter(int32_t *array, size_t i, const int32_t *row, size_t fields)
{
    for (size_t j = 0; j < fields; ++j) {
        array[j * DESIGNS + i] = row[j];
    }
}

static bool read_cases(FILE *stream)
{
    int32_t row[V_INPUTS + V_OUTPUTS + C_INPUTS + C_OUTPUTS];
    const int32_t *c = row + V_INPUTS + V_OUTPUTS;
    if (!read_line(stream, row, 1) || row[0] != DESIGNS) {
        return false;
    }
    for (size_t i = 0; i < DESIGNS; ++i) {
        if (!read_line(stream, row, sizeof row / sizeof *row) || !valid(row, c)) {
            fprintf(stderr, "Bad design %zu\n", i);
            return false;
        }
        scatter(vessels, i, row, V_INPUTS);
        scatter(expected_v, i, row + V_INPUTS, V_OUTPUTS);
        scatter(columns, i, c, C_INPUTS);
        scatter(expected_c, i, c + C_INPUTS, C_OUTPUTS);
    }
    return fgetc(stream) == EOF && !ferror(stream);
}

/* The reference includes every bit of every numerator, margin and class.
   An exact match against the same reference implies pairwise equality. */
static void compare(const struct model *m, size_t path, size_t count)
{
    for (size_t j = 0; j < m->fields; ++j) {
        for (size_t i = 0; i < DESIGNS; ++i) {
            const size_t pos = j * DESIGNS + i;
            const int32_t want = i < count ? m->expected[pos] : INT32_MIN;
            const int32_t got = m->results[pos];
            if (got != want) {
                fprintf(stderr, "%s %s mismatch at design %zu field %zu (count %zu)"
                        " got %" PRId32 " expected %" PRId32 "\n",
                        paths[path], m->name, i, j, count, got, want);
                exit(2);
            }
        }
    }
}

static void check(const struct model *m)
{
    for (size_t path = 0; path < PATHS; ++path) {
        /* Lengths through two full 16-lane blocks plus one exercise every
           residue. Check even the unused suffix of each output row. */
        for (size_t n = 0; n <= 34; ++n) {
            const size_t count = n == 34 ? DESIGNS : n;
            for (size_t j = 0; j < m->fields * DESIGNS; ++j) {
                m->results[j] = INT32_MIN;
            }
            m->run[path](count, DESIGNS, m->input, m->results);
            compare(m, path, count);
        }
    }
    printf("%s scalar/AVX2/AVX-512F vs oracle: %d designs, %zu bits/path, "
           "0 differing bits, lengths 0..33 passed\n",
           m->name, DESIGNS, m->fields * DESIGNS * 32);
}

static uint64_t median(clock_t samples[TRIALS])
{
    for (size_t i = 1; i < TRIALS; ++i) {
        const clock_t value = samples[i];
        size_t j = i;
        while (j > 0 && samples[j - 1] > value) {
            samples[j] = samples[j - 1];
            --j;
        }
        samples[j] = value;
    }
    return (uint64_t)samples[TRIALS / 2];
}

static void benchmark(const struct model *m)
{
    clock_t samples[PATHS][TRIALS];
    for (size_t trial = 0; trial < TRIALS; ++trial) {
        for (size_t j = 0; j < PATHS; ++j) {
            const size_t path = (j + trial) % PATHS;
            const clock_t start = clock();
            for (size_t r = 0; r < REPEATS; ++r) {
                m->run[path](DESIGNS, DESIGNS, m->input, m->results);
            }
            const clock_t stop = clock();
            if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start) {
                fputs("Cannot measure CPU time\n", stderr);
                exit(1);
            }
            samples[path][trial] = stop - start;
            compare(m, path, DESIGNS);
        }
    }
    printf("%s CPU medians (%d trials, %d designs/trial)", m->name, TRIALS, DESIGNS * REPEATS);
    uint64_t baseline = 0;
    for (size_t path = 0; path < PATHS; ++path) {
        const uint64_t ticks = median(samples[path]);
        if (path == 0) {
            baseline = ticks;
        }
        const uint64_t us = UINT64_C(1000000) * ticks / (uint64_t)CLOCKS_PER_SEC;
        const uint64_t ratio = (100 * baseline + ticks / 2) / ticks;
        printf("  %s %" PRIu64 " us (%" PRIu64 ".%02" PRIu64 "x)",
               paths[path], us, ratio / 100, ratio % 100);
    }
    putchar('\n');
}

int main(int argc, char **argv)
{
    if (argc != 2 || (strcmp(argv[1], "check") && strcmp(argv[1], "benchmark"))) {
        fputs("Expected check or benchmark with cases on standard input\n", stderr);
        return 1;
    }
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fputs("Full verification requires AVX2 and AVX-512F\n", stderr);
        return 1;
    }
    if (!read_cases(stdin)) {
        fputs("Invalid design table\n", stderr);
        return 1;
    }
    check(&vessel);
    check(&column);
    if (!strcmp(argv[1], "benchmark")) {
        benchmark(&vessel);
        benchmark(&column);
    }
    return 0;
}
