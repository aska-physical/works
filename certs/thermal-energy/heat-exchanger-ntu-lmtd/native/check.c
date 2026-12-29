#include "exchanger.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { STATES = 8199, PATHS = 3 };
static inputs data;
static outputs reference, result;
static evaluator *const paths[PATHS] = {scalar, avx2, avx512f};
static const char *const names[PATHS] = {"scalar", "AVX2", "AVX-512F"};

static void fail(const char *message)
{
    fprintf(stderr, "%s\n", message);
    exit(EXIT_FAILURE);
}

static void read_columns(int32_t (*columns)[CAPACITY], int count)
{
    for (int f = 0; f < count; ++f)
        if (fread(columns[f], sizeof(int32_t), STATES, stdin) != STATES)
            fail("Incomplete column");
}

static void verify(size_t path, size_t n)
{
    /* A non-zero sentinel also catches writes beyond a short final vector. */
    memset(&result, 0xa5, sizeof result);
    paths[path](&data, &result, n);
    for (int f = 0; f < OUTPUT_FIELDS; ++f) {
        if (memcmp(result.value[f], reference.value[f], n * sizeof(int32_t)) != 0) {
            for (size_t i = 0; i < n; ++i)
                if (result.value[f][i] != reference.value[f][i]) {
                    fprintf(stderr, "%s state %zu output %d: %" PRId32 " expected %" PRId32 "\n",
                            names[path], i, f, result.value[f][i], reference.value[f][i]);
                    exit(EXIT_FAILURE);
                }
        }
        for (size_t i = n; i < CAPACITY; ++i)
            if ((uint32_t)result.value[f][i] != UINT32_C(0xa5a5a5a5))
                fail("Write beyond requested output");
    }
}

#ifdef MUTATION_TEST
static void mutations(void)
{
    const struct mutation *const variants[PATHS] = {
        scalar_mutants, avx2_mutants, avx512f_mutants
    };
    unsigned killed = 0, total = 0;
    for (size_t p = 0; p < PATHS; ++p) {
        for (const struct mutation *m = variants[p]; m->evaluate != NULL; ++m) {
            ++total;
            /* Begin with correct outputs. Only a changed value kills a mutant. */
            result = reference;
            m->evaluate(&data, &result, STATES);
            if (memcmp(result.value, reference.value, sizeof result.value) != 0)
                ++killed;
            else
                fprintf(stderr, "Survived: %s %s\n", names[p], m->name);
        }
    }
    if (!total || killed != total)
        fail("Native mutation test failed");
    printf("Native mutations killed: %u/%u (100%%)\n", killed, total);
}

enum { TRIALS = 7, REPEATS = 512 };

static uintmax_t measure(evaluator *evaluate)
{
    clock_t start = clock();
    for (int run = 0; run < REPEATS; ++run)
        evaluate(&data, &result, STATES);
    clock_t stop = clock();
    if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start)
        fail("Insufficient CPU timer resolution");
    if (memcmp(result.value, reference.value, sizeof result.value) != 0)
        fail("Benchmark result mismatch");
    return (uintmax_t)(stop - start);
}

static int compare_ticks(const void *a, const void *b)
{
    uintmax_t x = *(const uintmax_t *)a, y = *(const uintmax_t *)b;
    return (x > y) - (x < y);
}

static void benchmark(void)
{
    uintmax_t ticks[PATHS][TRIALS];
    for (size_t t = 0; t < TRIALS; ++t)
        for (size_t j = 0; j < PATHS; ++j) {
            size_t path = (j + t) % PATHS;
            ticks[path][t] = measure(paths[path]);
        }
    printf("Process CPU time, %d trials of %d x %d states, %jd ticks/s\n",
           TRIALS, REPEATS, STATES, (intmax_t)CLOCKS_PER_SEC);
    for (size_t p = 0; p < PATHS; ++p) {
        printf("%-9s", names[p]);
        for (size_t t = 0; t < TRIALS; ++t)
            printf(" %ju", ticks[p][t]);
        qsort(ticks[p], TRIALS, sizeof(uintmax_t), compare_ticks);
        uintmax_t median = ticks[p][TRIALS / 2];
        uintmax_t speed = (100 * ticks[0][TRIALS / 2] + median / 2) / median;
        printf("   median %ju ticks   %ju.%02jux\n", median, speed / 100, speed % 100);
    }
}
#endif

int main(void)
{
#if defined(__GNUC__)
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f"))
        fail("The full native check requires AVX2 and AVX-512F");
#endif
    read_columns(data.value, INPUT_FIELDS);
    read_columns(reference.value, OUTPUT_FIELDS);
    if (fgetc(stdin) != EOF || ferror(stdin))
        fail("Invalid input length or read error");
    for (size_t p = 0; p < PATHS; ++p) {
        for (size_t n = 0; n <= 33; ++n)
            verify(p, n);
        verify(p, STATES);
    }
    printf("Exact oracle, scalar, AVX2 and AVX-512F: %d states x %d words, "
           "0 differing bits\n", STATES, OUTPUT_FIELDS);
#ifdef MUTATION_TEST
    mutations();
    benchmark();
#endif
    return EXIT_SUCCESS;
}
