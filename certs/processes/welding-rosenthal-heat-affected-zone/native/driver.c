#include "kernel.h"
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static batch inputs;
enum { SURROGATE, REAL_PI, WORDS };
static uint32_t expected[WORDS][ROWS];
static const coefficient surrogate = {71, 113};
static const coefficient lower = {103993, 165510};
static const coefficient upper = {104348, 166075};
static uint32_t result[ROWS];

static const uint32_t maximum[FIELDS + WORDS] = {
    [POWER] = 10000, [ETA] = 100, [SPEED] = 100, [CONDUCTIVITY] = 100,
    [PREHEAT] = 499, [CRITICAL] = 1200, [RATE_LIMIT] = 20000,
    [TIME_LOW] = 1200, [TIME_HIGH] = 1200, [LASER] = 2000, [SCAN] = 5000,
    [HATCH] = 400, [LAYER] = 400, [WIDTH] = 2000, [DEPTH] = 2000,
    [ENERGY_MIN] = 1000, [ENTHALPY_LIMIT] = 1000, [FIELDS] = 127, [FIELDS + 1] = 127
};

/* Check before conversion can overflow. Require a complete line of fields. */
static int read_row(size_t row)
{
    int ch = getchar();
    for (size_t j = 0; j < FIELDS + WORDS; ++j) {
        while (ch == ' ' || ch == '\t') {
            ch = getchar();
        }
        if (ch < '0' || ch > '9') {
            return 0;
        }
        uint32_t value = 0;
        do {
            value = 10u * value + (uint32_t)(ch - '0');
            if (value > maximum[j]) {
                return 0;
            }
            ch = getchar();
        } while (ch >= '0' && ch <= '9');
        if (j + 1 < FIELDS + WORDS && ch != ' ' && ch != '\t') {
            return 0;
        }
        if (j >= FIELDS) {
            expected[j - FIELDS][row] = value;
        } else {
            if (j != PREHEAT && value == 0) {
                return 0;
            }
            inputs.x[j][row] = value;
        }
    }
    return ch == '\n' && inputs.x[PREHEAT][row] < inputs.x[CRITICAL][row]
        && inputs.x[TIME_LOW][row] <= inputs.x[TIME_HIGH][row];
}

static int read_fixture(void)
{
    unsigned seen[WORDS][128] = {{0}};
    size_t count[WORDS] = {0};
    for (size_t i = 0; i < ROWS; ++i) {
        if (!read_row(i)) {
            return 0;
        }
        for (size_t j = 0; j < WORDS; ++j) {
            if (!seen[j][expected[j][i]]) {
                ++count[j];
                seen[j][expected[j][i]] = 1;
            }
        }
    }
    /* The two time failures are mutually exclusive. */
    return count[SURROGATE] == 96 && count[REAL_PI] == 96
        && getchar() == EOF && !ferror(stdin);
}

enum { PATHS = 3, TRIALS = 7, PASSES = 512 };
static kernel *const paths[PATHS] = {scalar, avx2, avx512f};
static const char *const names[PATHS] = {"scalar", "AVX2", "AVX-512F"};

static void verify(size_t path, coefficient c, const uint32_t *oracle,
                   size_t begin, size_t end)
{
    /* A sentinel also detects skipped lanes and stores that cross the tail. */
    const size_t bound = ROWS - end < 16 ? ROWS : end + 16;
    memset(result, 0xff, bound * sizeof(result[0]));
    paths[path](&inputs, c, begin, end, result);
    for (size_t i = 0; i < bound; ++i) {
        const uint32_t want = (begin <= i && i < end) ? oracle[i] : UINT32_MAX;
        if (result[i] != want) {
            fprintf(stderr, "mismatch %s row %zu, coefficient %" PRIu32 "/%" PRIu32
                    ", got %" PRIu32 ", expected %" PRIu32 "\n",
                    names[path], i, c.n, c.q, result[i], want);
            exit(EXIT_FAILURE);
        }
    }
}

static void verify_all(size_t path, size_t begin, size_t end)
{
    verify(path, surrogate, expected[SURROGATE], begin, end);
    /* Both endpoints must produce the true-pi word. Each comparison is
       monotone in the coefficient, so disagreement fails closed. */
    verify(path, lower, expected[REAL_PI], begin, end);
    verify(path, upper, expected[REAL_PI], begin, end);
}

static uintmax_t median(uintmax_t values[TRIALS])
{
    for (size_t i = 1; i < TRIALS; ++i) {
        uintmax_t v = values[i];
        size_t j = i;
        while (j > 0 && values[j - 1] > v) {
            values[j] = values[j - 1];
            --j;
        }
        values[j] = v;
    }
    return values[TRIALS / 2];
}

static void benchmark(void)
{
    uintmax_t ticks[PATHS][TRIALS];
    for (size_t t = 0; t < TRIALS; ++t) {
        for (size_t j = 0; j < PATHS; ++j) {
            size_t p = (j + t) % PATHS;
            clock_t start = clock();
            for (size_t pass = 0; pass < PASSES; ++pass) {
                paths[p](&inputs, surrogate, 0, ROWS, result);
            }
            clock_t stop = clock();
            if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start) {
                fputs("invalid process clock\n", stderr);
                exit(EXIT_FAILURE);
            }
            ticks[p][t] = (uintmax_t)(stop - start);
            if (memcmp(result, expected[SURROGATE], sizeof(result)) != 0) {
                fputs("benchmark output changed\n", stderr);
                exit(EXIT_FAILURE);
            }
        }
    }
    printf("CPU medians for 355/113, %d trials x %d passes x %d rows\n", TRIALS, PASSES, ROWS);
    uintmax_t baseline = median(ticks[0]);
    for (size_t p = 0; p < PATHS; ++p) {
        uintmax_t elapsed = median(ticks[p]);
        uintmax_t us = elapsed * 1000000u / (uintmax_t)CLOCKS_PER_SEC;
        uintmax_t ratio = (baseline * 1000u + elapsed / 2u) / elapsed;
        printf("  %-8s %6" PRIuMAX " us  %" PRIuMAX ".%03" PRIuMAX "x\n",
               names[p], us, ratio / 1000u, ratio % 1000u);
    }
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--benchmark") != 0)) {
        fputs("expected only optional --benchmark\n", stderr);
        return 2;
    }
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fputs("verification requires AVX2 and AVX-512F\n", stderr);
        return 2;
    }
    if (!read_fixture()) {
        fputs("invalid schedule fixture\n", stderr);
        return 2;
    }
    for (size_t p = 0; p < PATHS; ++p) {
        verify_all(p, 0, ROWS);
        for (size_t n = 0; n <= 33; ++n) {
            verify_all(p, 0, n);
            verify_all(p, 1, n + 1);
            verify_all(p, ROWS - n, ROWS);
        }
    }
    printf("%d schedules, 96 flag combinations, scalar / AVX2 / AVX-512F "
           "at 355/113 and both pi bounds, 0 differing bits\n", ROWS);
    if (argc == 2) {
        benchmark();
    }
    return EXIT_SUCCESS;
}
