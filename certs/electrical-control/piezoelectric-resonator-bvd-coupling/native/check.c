#include "bvd.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { ROWS = 26931, RECORD = BVD_INPUTS + BVD_OUTPUTS, PATHS = 3, MISMATCH = 3 };
static bvd_kernel *const kernels[PATHS] = {bvd_scalar, bvd_avx2, bvd_avx512f};
static const char *const names[PATHS] = {"scalar", "AVX2", "AVX-512F"};
static int32_t records[ROWS][RECORD];

static int read_records(const char *path)
{
    FILE *stream = fopen(path, "rb");
    if (!stream) {
        perror(path);
        return 0;
    }
    uint32_t count = 0;
    int ok = fread(&count, sizeof count, 1, stream) == 1 && count == ROWS &&
             fread(records, sizeof records[0], count, stream) == count &&
             fgetc(stream) == EOF && !ferror(stream);
    if (fclose(stream) || !ok) {
        fputs("Invalid oracle data\n", stderr);
        return 0;
    }
    return 1;
}

static int check_bounds(void)
{
    static const int32_t invalid[][BVD_INPUTS] = {
        {0, 0, 0, 1, 1}, {20001, 0, 1, 1, 1},
        {10, -10, 0, 1, 1}, {10, 11, 0, 1, 1}, {10, 0, -1, 1, 1},
        {10, 0, 0, 0, 1}, {10, 0, 0, 10001, 1},
        {10, 0, 0, 1, 0}, {10, 0, 0, 1, 10001},
        {10, -6, 1, 2, 1}, {10, 7, 1, 3, 1}, {10, 0, 4, 3, 1},
        {1, INT32_MIN, 1, 2, 1}, {1, 0, INT32_MAX, INT32_MAX, 1}
    };
    if (bvd_valid(1, NULL) || bvd_valid(0, invalid[0]) || bvd_valid(SIZE_MAX, invalid[0]))
        return 0;
    for (size_t i = 0; i < sizeof invalid / sizeof invalid[0]; ++i)
        if (bvd_valid(1, invalid[i]))
            return 0;
    return 1;
}

static int32_t *allocate(size_t words)
{
    int32_t *p = malloc(words * sizeof *p);
    if (!p) {
        fputs("Allocation failed\n", stderr);
        exit(EXIT_FAILURE);
    }
    return p;
}

static int32_t *inputs(size_t n)
{
    int32_t *x = allocate(n * BVD_INPUTS);
    for (size_t i = 0; i < n; ++i)
        for (size_t f = 0; f < BVD_INPUTS; ++f)
            x[f * n + i] = records[i][f];
    if (!bvd_valid(n, x)) {
        fputs("Out-of-domain test input\n", stderr);
        exit(EXIT_FAILURE);
    }
    return x;
}

static uint64_t bit_distance(int32_t a, int32_t b)
{
    uint32_t delta = (uint32_t)a ^ (uint32_t)b;
    uint64_t bits = 0;
    while (delta) {
        delta &= delta - 1;
        ++bits;
    }
    return bits;
}

static int check(size_t n)
{
    int32_t *x = inputs(n);
    int32_t *y[PATHS];
    uint64_t oracle = 0, pairwise = 0;
    for (size_t p = 0; p < PATHS; ++p) {
        y[p] = allocate(n * BVD_OUTPUTS);
        memset(y[p], 0xa5, n * BVD_OUTPUTS * sizeof *y[p]);
        kernels[p](n, x, y[p]);
        for (size_t i = 0; i < n; ++i) {
            for (size_t f = 0; f < BVD_OUTPUTS; ++f) {
                const size_t at = f * n + i;
                int32_t expected = records[i][BVD_INPUTS + f];
                if (!oracle && y[p][at] != expected)
                    fprintf(stderr, "%s mismatch at row %zu field %zu, got %" PRId32
                            " expected %" PRId32 "\n", names[p], i, f, y[p][at], expected);
                oracle += bit_distance(y[p][at], expected);
                for (size_t q = 0; q < p; ++q)
                    pairwise += bit_distance(y[p][at], y[q][at]);
            }
        }
    }
    for (size_t p = 0; p < PATHS; ++p)
        free(y[p]);
    free(x);
    if (n == ROWS)
        printf("%zu rows, %d fields, scalar / AVX2 / AVX-512F, differing bits "
               "pairwise=%" PRIu64 " oracle=%" PRIu64 "\n", n, BVD_OUTPUTS, pairwise, oracle);
    return !oracle && !pairwise;
}

static int by_time(const void *a, const void *b)
{
    const clock_t x = *(const clock_t *)a;
    const clock_t y = *(const clock_t *)b;
    return (x > y) - (x < y);
}

static int benchmark(void)
{
    enum { N = ROWS, REPEAT = 1024, TRIALS = 7 };
    int32_t *x = inputs(N);
    int32_t *y = allocate(N * BVD_OUTPUTS);
    clock_t elapsed[PATHS][TRIALS];
    for (size_t p = 0; p < PATHS; ++p)
        kernels[p](N, x, y);

    for (size_t t = 0; t < TRIALS; ++t) {
        for (size_t step = 0; step < PATHS; ++step) {
            size_t p = (step + t) % PATHS;
            bvd_kernel *run = kernels[p];
            clock_t before = clock();
            for (size_t i = 0; i < REPEAT; ++i)
                run(N, x, y);
            clock_t after = clock();
            if (before == (clock_t)-1 || after <= before) {
                fputs("Process clock unavailable or too coarse\n", stderr);
                free(y);
                free(x);
                return EXIT_FAILURE;
            }
            elapsed[p][t] = after - before;
            for (size_t f = 0; f < BVD_OUTPUTS; ++f)
                for (size_t i = 0; i < N; ++i)
                    if (y[f * N + i] != records[i][BVD_INPUTS + f]) {
                        fputs("Benchmark result mismatch\n", stderr);
                        free(y);
                        free(x);
                        return MISMATCH;
                    }
        }
    }
    free(y);
    free(x);
    /* Floating point is confined to presentation of CPU timings. */
    printf("Median process CPU time, %d trials of %d x %d points\n", TRIALS, REPEAT, N);
    for (size_t p = 0; p < PATHS; ++p) {
        qsort(elapsed[p], TRIALS, sizeof(clock_t), by_time);
        double ticks = (double)elapsed[p][TRIALS / 2];
        double seconds = ticks / (double)CLOCKS_PER_SEC;
        printf("%-8s %.3f ms, %.3f ns/point, %.3fx scalar\n", names[p],
               seconds * 1e3, seconds * 1e9 / (N * REPEAT),
               (double)elapsed[0][TRIALS / 2] / ticks);
    }
    return EXIT_SUCCESS;
}

int main(int argc, char **argv)
{
    if (argc < 2 || argc > 3 || (argc == 3 && strcmp(argv[2], "--bench") != 0)) {
        fputs("Usage: check VECTORS [--bench]\n", stderr);
        return EXIT_FAILURE;
    }
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fputs("Full verification requires AVX2 and AVX-512F\n", stderr);
        return EXIT_FAILURE;
    }
    if (!read_records(argv[1]))
        return EXIT_FAILURE;
    if (!check_bounds()) {
        fputs("Domain rejection failed\n", stderr);
        return EXIT_FAILURE;
    }
    if (argc == 3)
        return benchmark();
    if (!check(ROWS))
        return MISMATCH;
    for (size_t n = 1; n <= 31; ++n)
        if (!check(n))
            return MISMATCH;
    puts("All 31 short lengths and input bounds passed");
    return EXIT_SUCCESS;
}
