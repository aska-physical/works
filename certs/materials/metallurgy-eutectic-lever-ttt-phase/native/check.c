#include "engine.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { PATHS = 3, TRIALS = 7, REPEATS = 1024 };
static const char *const labels[PATHS] = {"scalar", "AVX2", "AVX-512F"};
static kernel *const kernels[PATHS] = {scalar_run, avx2_run, avx512_run};
static struct inputs inputs;
static struct outputs expected, results[PATHS];

static int in_domain(const int32_t *v)
{
    return 0 <= v[LOW] && v[LOW] < v[EUT] && v[EUT] < v[HIGH] && v[HIGH] <= 10000
        && 0 <= v[BULK] && v[BULK] <= 10000
        && 1 <= v[LIQUID] && v[LIQUID] <= 5000
        && 1 <= v[K] && v[K] <= 99 && 1 <= v[R] && v[R] <= 50
        && 1 <= v[ROOT_P] && v[ROOT_P] <= 1000
        && 1 <= v[ROOT_Q] && v[ROOT_Q] <= 1000;
}

static int read_data(FILE *stream)
{
    /* The target is little-endian x86. The rows have no padding. */
    int32_t row[INPUTS + OUTPUTS];
    for (size_t i = 0; i < STATES; ++i) {
        if (fread(row, sizeof row, 1, stream) != 1 || !in_domain(row))
            return 0;
        for (size_t j = 0; j < INPUTS; ++j)
            inputs.field[j][i] = row[j];
        for (size_t j = 0; j < OUTPUTS; ++j)
            expected.field[j][i] = row[INPUTS + j];
    }
    return fgetc(stream) == EOF && !ferror(stream);
}

static int matches(int path, size_t begin, size_t end)
{
    for (size_t j = 0; j < OUTPUTS; ++j) {
        for (size_t i = 0; i < STRIDE; ++i) {
            const int32_t ref = i >= begin && i < end
                ? expected.field[j][i] : INT32_C(0x55555555);
            const int32_t got = results[path].field[j][i];
            if (got != ref) {
                fprintf(stderr, "%s row %zu, output %zu, got %" PRId32
                        ", expected %" PRId32 "\n", labels[path], i, j, got, ref);
                return 0;
            }
        }
    }
    return 1;
}

static int check_range(size_t begin, size_t end)
{
    for (int path = 0; path < PATHS; ++path) {
        memset(&results[path], 0x55, sizeof results[path]);
        kernels[path](&inputs, &results[path], begin, end);
        if (!matches(path, begin, end))
            return 0;
    }
    return 1;
}

static size_t differing_bits(const struct outputs *a, const struct outputs *b)
{
    size_t bits = 0;
    for (size_t j = 0; j < OUTPUTS; ++j) {
        for (size_t i = 0; i < STATES; ++i) {
            uint32_t diff = (uint32_t)a->field[j][i] ^ (uint32_t)b->field[j][i];
            while (diff != 0) {
                diff &= diff - 1u;
                ++bits;
            }
        }
    }
    return bits;
}

static int verify(void)
{
    /* Non-aligned starts, empty ranges, partial vectors and whole vectors. */
    for (size_t length = 0; length < 32; ++length)
        if (!check_range(3, 3 + length))
            return 0;
    if (!check_range(0, STATES))
        return 0;
    const size_t avx2 = differing_bits(&results[0], &results[1]);
    const size_t avx512 = differing_bits(&results[0], &results[2]);
    printf("Fraction oracle matched %d states x %d outputs and 32 short ranges. "
           "Differing bits vs scalar, AVX2 %zu, AVX-512F %zu\n",
           STATES, OUTPUTS, avx2, avx512);
    return avx2 == 0 && avx512 == 0;
}

#ifdef TEST_MUTATIONS
static int mutation_suite(void)
{
    const struct mutation *const suites[PATHS] = {
        scalar_mutations, avx2_mutations, avx512_mutations
    };
    size_t killed = 0, total = 0;
    for (int path = 0; path < PATHS; ++path) {
        for (const struct mutation *m = suites[path]; m->run != NULL; ++m) {
            /* Start at the exact answer. A missing store cannot count as
               rejection of a bad calculation. */
            results[path] = expected;
            m->run(&inputs, &results[path], 0, STATES);
            ++total;
            if (differing_bits(&expected, &results[path]) != 0)
                ++killed;
            else
                fprintf(stderr, "surviving mutation %s/%s\n", labels[path], m->defect);
        }
    }
    printf("Native mutations killed %zu/%zu\n", killed, total);
    return total == 8 * PATHS && killed == total;
}
#endif

static int by_time(const void *left, const void *right)
{
    const clock_t a = *(const clock_t *)left, b = *(const clock_t *)right;
    return (a > b) - (a < b);
}

static int benchmark(void)
{
    clock_t elapsed[PATHS][TRIALS];
    for (int trial = 0; trial < TRIALS; ++trial) {
        for (int pos = 0; pos < PATHS; ++pos) {
            const int path = (trial + pos) % PATHS;
            const clock_t start = clock();
            for (int repeat = 0; repeat < REPEATS; ++repeat)
                kernels[path](&inputs, &results[path], 0, STATES);
            const clock_t stop = clock();
            if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start) {
                fputs("invalid process CPU time\n", stderr);
                return 0;
            }
            elapsed[path][trial] = stop - start;
            if (!matches(path, 0, STATES))
                return 0;
        }
    }
    printf("Median process CPU time, %d trials of %d batches of %d states\n",
           TRIALS, REPEATS, STATES);
    for (int path = 0; path < PATHS; ++path) {
        qsort(elapsed[path], TRIALS, sizeof(clock_t), by_time);
        const uint64_t ticks = (uint64_t)elapsed[path][TRIALS / 2];
        const uint64_t base = (uint64_t)elapsed[0][TRIALS / 2];
        const uint64_t us = ticks * 1000000u / (uint64_t)CLOCKS_PER_SEC;
        const uint64_t ratio = (base * 1000u + ticks / 2u) / ticks;
        printf("%-8s %8" PRIu64 " us   %" PRIu64 ".%03" PRIu64 "x\n",
               labels[path], us, ratio / 1000u, ratio % 1000u);
    }
    return 1;
}

int main(int argc, char **argv)
{
    if (argc < 2 || argc > 3 || (argc == 3 && strcmp(argv[2], "--benchmark") != 0)) {
        fputs("expected a fixture path and optional --benchmark\n", stderr);
        return EXIT_FAILURE;
    }
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fputs("the full check requires AVX2 and AVX-512F\n", stderr);
        return EXIT_FAILURE;
    }
    FILE *stream = fopen(argv[1], "rb");
    if (stream == NULL) {
        perror("cannot read fixtures");
        return EXIT_FAILURE;
    }
    const int loaded = read_data(stream);
    if (fclose(stream) != 0 || !loaded) {
        fputs("invalid fixtures\n", stderr);
        return EXIT_FAILURE;
    }
    if (!verify())
        return EXIT_FAILURE;
    if (argc == 3)
        return benchmark() ? EXIT_SUCCESS : EXIT_FAILURE;
#ifdef TEST_MUTATIONS
    if (!mutation_suite())
        return EXIT_FAILURE;
#endif
    return EXIT_SUCCESS;
}
