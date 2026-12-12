#include "cell.h"
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static _Alignas(64) Inputs in;
static _Alignas(64) Outputs expected, actual;
static const struct { const char *name; Kernel *run; } engines[] = {
    {"scalar", scalar}, {"AVX2", avx2}, {"AVX-512F", avx512}
};
enum { ENGINES = sizeof engines / sizeof engines[0], TRIALS = 7 };

static const struct { int32_t min, max; } bounds[INPUTS] = {
    [P_NUM] = {1, 1000},      [Q_DEN] = {1, 1000},        [J0] = {0, 2000},
    [NEG_CAP] = {1, 1000000}, [POS_CAP] = {1, 1000000},   [U_EQ] = {0, 1000000},
    [AMPS] = {0, 1000},       [ANODE_R] = {1, 2000},      [ETA] = {0, 1000000},
    [LENGTH] = {0, 30000},    [INITIAL] = {0, 30000},     [RATE] = {0, 1000},
    [TIME] = {0, 500000},     [CELL_R] = {1, 2000},       [COOLING] = {0, 2000000000}
};

static int parse_row(char *line, size_t row)
{
    for (size_t col = 0; col < INPUTS + OUTPUTS; ++col) {
        char *next;
        errno = 0;
        const long v = strtol(line, &next, 10);
        if (next == line || errno || v < INT32_MIN || v > INT32_MAX)
            return 0;
        if (col < INPUTS) {
            if (v < bounds[col].min || v > bounds[col].max)
                return 0;
            in.x[col][row] = (int32_t)v;
        } else {
            expected.y[col - INPUTS][row] = (int32_t)v;
        }
        line = next;
        if (col + 1 < INPUTS + OUTPUTS && *line != '\t' && *line != ' ')
            return 0;
    }
    return strcmp(line, "\n") == 0;
}

static size_t read_points(const char *path)
{
    FILE *file = fopen(path, "r");
    if (!file) {
        perror(path);
        exit(EXIT_FAILURE);
    }
    char line[512];
    size_t n = 0;
    while (fgets(line, sizeof line, file)) {
        if (n >= MAX_ROWS || !parse_row(line, n)) {
            fprintf(stderr, "Invalid or out-of-range row %zu\n", n + 1);
            fclose(file);
            exit(EXIT_FAILURE);
        }
        ++n;
    }
    const int read_error = ferror(file);
    if (fclose(file) || read_error || n < 32) {
        fputs("Cannot read a complete corpus of at least 32 rows\n", stderr);
        exit(EXIT_FAILURE);
    }
    return n;
}

/* Unwritten rows keep the complement of the correct answer. Also test the
   prefix and a full vector beyond the requested interval for stray stores. */
static void verify(size_t engine, size_t first, size_t end)
{
    for (size_t col = 0; col < OUTPUTS; ++col)
        for (size_t i = 0; i < end + 16; ++i)
            actual.y[col][i] = ~expected.y[col][i];

    engines[engine].run(&in, &actual, first, end);
    for (size_t col = 0; col < OUTPUTS; ++col) {
        for (size_t i = 0; i < end + 16; ++i) {
            int32_t target = expected.y[col][i];
            if (i < first || i >= end)
                target = ~target;
            const uint32_t diff = (uint32_t)actual.y[col][i] ^ (uint32_t)target;
            if (diff != 0) {
                fprintf(stderr, "Mismatch %s row %zu output %zu xor %08" PRIx32 "\n",
                        engines[engine].name, i + 1, col + 1, diff);
                exit(2);
            }
        }
    }
}

static int by_time(const void *left, const void *right)
{
    const clock_t a = *(const clock_t *)left, b = *(const clock_t *)right;
    return (a > b) - (a < b);
}

static void benchmark(size_t n)
{
    const size_t passes = 8388608 / n;
    clock_t samples[ENGINES][TRIALS];
    for (size_t trial = 0; trial < TRIALS; ++trial) {
        for (size_t step = 0; step < ENGINES; ++step) {
            const size_t e = (step + trial) % ENGINES;
            Kernel *const run = engines[e].run;
            run(&in, &actual, 0, n);
            const clock_t begin = clock();
            for (size_t pass = 0; pass < passes; ++pass)
                run(&in, &actual, 0, n);
            const clock_t finish = clock();
            if (begin == (clock_t)-1 || finish == (clock_t)-1 || finish <= begin) {
                fputs("Invalid CPU time measurement\n", stderr);
                exit(EXIT_FAILURE);
            }
            samples[e][trial] = finish - begin;
            for (size_t col = 0; col < OUTPUTS; ++col) {
                if (memcmp(actual.y[col], expected.y[col], n * sizeof(int32_t))) {
                    fputs("Timed result changed\n", stderr);
                    exit(EXIT_FAILURE);
                }
            }
        }
    }
    /* Floating point is confined to formatting timings. */
    printf("CPU-time medians over %d trials, %zu passes of %zu rows per trial\n",
           TRIALS, passes, n);
    for (size_t e = 0; e < ENGINES; ++e) {
        qsort(samples[e], TRIALS, sizeof(clock_t), by_time);
        const double median = (double)samples[e][TRIALS / 2];
        printf("%-8s %7.3f ns/point  %5.2fx scalar\n", engines[e].name,
               median * 1e9 / ((double)CLOCKS_PER_SEC * (double)(passes * n)),
               (double)samples[0][TRIALS / 2] / median);
    }
}

int main(int argc, char **argv)
{
    if ((argc != 2 && argc != 3) || (argc == 3 && strcmp(argv[2], "--bench"))) {
        fputs("Expected points file and optional --bench\n", stderr);
        return EXIT_FAILURE;
    }
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fputs("All checks require both AVX2 and AVX-512F\n", stderr);
        return EXIT_FAILURE;
    }
    const size_t n = read_points(argv[1]);
    for (size_t e = 0; e < ENGINES; ++e) {
        verify(e, 0, n);
        for (size_t length = 0; length < 32; ++length)
            verify(e, 1, 1 + length);
    }
    printf("Scalar, AVX2 and AVX-512F vs oracle: %zu rows, %d outputs, "
           "0 differing bits, all tail lengths checked\n", n, OUTPUTS);
    if (argc == 3)
        benchmark(n);
    return EXIT_SUCCESS;
}
