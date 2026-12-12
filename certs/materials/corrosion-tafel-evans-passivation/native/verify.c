#include "kernel.h"

#include <ctype.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { ROWS = 16399, PATHS = 3, TRIALS = 7, TILE = 1024, REPEATS = 512 };
static kernel *const run[PATHS] = {scalar, avx2, avx512f};
static const char *const name[PATHS] = {"scalar", "AVX2", "AVX-512F"};
static const int32_t limits[INPUT_COUNT][2] = {
    {1, 1000}, {1, 1000}, {1, 1000}, {1, 2000}, {1, 8}, {1, 20000},
    {-5000, 5000}, {-5000, 5000}, {-5000, 5000},
    {1, 500}, {1, 4000}, {1, 1000}, {1, 20000}
};

static void fail(const char *message)
{
    fprintf(stderr, "%s\n", message);
    exit(EXIT_FAILURE);
}

static int next_token(void)
{
    int c;
    do {
        c = getchar();
    } while (isspace(c));
    return c;
}

static int32_t read_word(int32_t lo, int32_t hi)
{
    int c = next_token();
    const int negative = c == '-';
    if (negative)
        c = getchar();
    if (!isdigit(c))
        fail("Missing or invalid integer");
    int64_t value = 0;
    do {
        value = value * 10 + (c - '0');
        if (value > INT32_MAX)
            fail("Integer outside the fixture format");
        c = getchar();
    } while (isdigit(c));
    if (!isspace(c) && c != EOF)
        fail("Unexpected character after integer");
    if (negative)
        value = -value;
    if (value < lo || value > hi)
        fail("Integer outside the kernel domain");
    return (int32_t)value;
}

static void allocate(int32_t **col, size_t fields)
{
    for (size_t j = 0; j < fields; ++j) {
        col[j] = malloc(ROWS * sizeof(int32_t));
        if (!col[j])
            fail("Unable to allocate test column");
    }
}

static void release(int32_t **col, size_t fields)
{
    for (size_t j = 0; j < fields; ++j)
        free(col[j]);
}

static void fixture(inputs *x, outputs *reference)
{
    (void)read_word(ROWS, ROWS);
    for (size_t i = 0; i < ROWS; ++i) {
        for (size_t j = 0; j < INPUT_COUNT; ++j)
            x->col[j][i] = read_word(limits[j][0], limits[j][1]);
        for (size_t j = 0; j < OUTPUT_COUNT; ++j)
            reference->col[j][i] = read_word(0, INT32_MAX);
    }
    if (next_token() != EOF || ferror(stdin))
        fail("Invalid end of fixture");
}

static void compare(const char *path, const outputs *actual,
                    const char *source, const outputs *expected, size_t count)
{
    size_t different = 0;
    for (size_t j = 0; j < OUTPUT_COUNT; ++j) {
        for (size_t i = 0; i < count; ++i) {
            const int32_t a = actual->col[j][i];
            const int32_t b = expected->col[j][i];
            uint32_t bits = (uint32_t)a ^ (uint32_t)b;
            if (bits && !different)
                fprintf(stderr, "Mismatch %s vs %s at row %zu field %zu"
                        " (%" PRId32 " vs %" PRId32 ")\n", path, source, i, j, a, b);
            while (bits) {
                bits &= bits - 1U;
                ++different;
            }
        }
    }
    if (different) {
        fprintf(stderr, "%zu differing bits\n", different);
        exit(3);
    }
}

/* The final word of every non-empty slice ends at the allocation boundary.
   A store just before its first word would also damage a checked sentinel. */
static void check_suffix(const inputs *x, const outputs *expected,
                         outputs storage[PATHS], size_t count)
{
    const size_t offset = ROWS - count;
    inputs src;
    outputs ref, y[PATHS];
    for (size_t j = 0; j < INPUT_COUNT; ++j)
        src.col[j] = x->col[j] + offset;
    for (size_t j = 0; j < OUTPUT_COUNT; ++j)
        ref.col[j] = expected->col[j] + offset;
    for (size_t k = 0; k < PATHS; ++k) {
        for (size_t j = 0; j < OUTPUT_COUNT; ++j) {
            y[k].col[j] = storage[k].col[j] + offset;
            if (offset)
                storage[k].col[j][offset - 1] = -1;
            for (size_t i = 0; i < count; ++i)
                y[k].col[j][i] = -1;
        }
        run[k](&src, &y[k], count);
        for (size_t j = 0; j < OUTPUT_COUNT; ++j)
            if (offset && storage[k].col[j][offset - 1] != -1)
                fail("Write before test slice");
        compare(name[k], &y[k], "oracle", &ref, count);
        for (size_t other = 0; other < k; ++other)
            compare(name[k], &y[k], name[other], &y[other], count);
    }
}

static uint64_t trial(kernel *fn, const inputs *x, outputs *y)
{
    const clock_t start = clock();
    for (size_t first = 0; first < ROWS; first += TILE) {
        const size_t n = ROWS - first < TILE ? ROWS - first : TILE;
        inputs src;
        outputs dst;
        for (size_t j = 0; j < INPUT_COUNT; ++j)
            src.col[j] = x->col[j] + first;
        for (size_t j = 0; j < OUTPUT_COUNT; ++j)
            dst.col[j] = y->col[j] + first;
        for (size_t repeat = 0; repeat < REPEATS; ++repeat)
            fn(&src, &dst, n);
    }
    const clock_t end = clock();
    if (start == (clock_t)-1 || end == (clock_t)-1 || end <= start)
        fail("No usable CPU timing");
    return (uint64_t)(end - start);
}

static void benchmark(const inputs *x, const outputs *expected, outputs *y)
{
    uint64_t sorted[PATHS][TRIALS];
    for (size_t round = 0; round < TRIALS; ++round) {
        for (size_t step = 0; step < PATHS; ++step) {
            const size_t k = (round + step) % PATHS;
            for (size_t j = 0; j < OUTPUT_COUNT; ++j)
                memset(y->col[j], 0xff, ROWS * sizeof(int32_t));
            const uint64_t elapsed = trial(run[k], x, y);
            compare(name[k], y, "oracle", expected, ROWS);
            size_t pos = round;
            while (pos && sorted[k][pos - 1] > elapsed) {
                sorted[k][pos] = sorted[k][pos - 1];
                --pos;
            }
            sorted[k][pos] = elapsed;
        }
    }
    printf("CPU medians over %d trials, %d designs x %d repetitions, one thread\n",
           TRIALS, ROWS, REPEATS);
    for (size_t k = 0; k < PATHS; ++k) {
        const uint64_t ticks = sorted[k][TRIALS / 2];
        const uint64_t micros = ticks * 1000000U / (uint64_t)CLOCKS_PER_SEC;
        const uint64_t factor = (sorted[0][TRIALS / 2] * 1000U + ticks / 2U) / ticks;
        printf("%s  %" PRIu64 " us  %" PRIu64 ".%03" PRIu64 "x\n", name[k],
               micros, factor / 1000U, factor % 1000U);
    }
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--benchmark")))
        fail("Expected optional --benchmark");
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f"))
        fail("The full audit requires AVX2 and AVX-512F");
    inputs x;
    outputs reference, storage[PATHS];
    allocate(x.col, INPUT_COUNT);
    allocate(reference.col, OUTPUT_COUNT);
    fixture(&x, &reference);
    for (size_t k = 0; k < PATHS; ++k)
        allocate(storage[k].col, OUTPUT_COUNT);
    check_suffix(&x, &reference, storage, ROWS);
    for (size_t count = 0; count <= 33; ++count)
        check_suffix(&x, &reference, storage, count);
    printf("Oracle, scalar, AVX2, AVX-512F agree pairwise on %d designs x "
           "%d words and suffix lengths 0..33, 0 differing bits\n", ROWS, OUTPUT_COUNT);
    if (argc == 2)
        benchmark(&x, &reference, &storage[0]);
    for (size_t k = 0; k < PATHS; ++k)
        release(storage[k].col, OUTPUT_COUNT);
    release(reference.col, OUTPUT_COUNT);
    release(x.col, INPUT_COUNT);
    return EXIT_SUCCESS;
}
