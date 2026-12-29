#include "engine.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { ENGINES = 3, TRIALS = 7, FIELDS = INPUTS + OUTPUTS };
static Kernel *const kernels[ENGINES] = {scalar, avx2, avx512f};
static const char *const names[ENGINES] = {"scalar", "AVX2", "AVX-512F"};
static const char *const quantities[OUTPUTS] = {
    "numerator", "denominator", "crossover", "mass", "balance", "pair"
};

_Alignas(64) static Schedules schedules;
_Alignas(64) static Results expected, actual;

/* Decimal fields are checked before each multiply. A row ends with a
 * newline. No truncation, embedded zero bytes or trailing fields allowed. */
static int read_row(FILE *stream, int32_t row[FIELDS])
{
    int c = fgetc(stream);
    if (c == EOF)
        return ferror(stream) ? -1 : 0;
    for (int j = 0; j < FIELDS; ++j) {
        const int negative = (c == '-');
        if (negative)
            c = fgetc(stream);
        int32_t v = 0;
        int digits = 0;
        while (c >= '0' && c <= '9') {
            const int digit = c - '0';
            if (++digits > 10 || v > (INT32_MAX - digit) / 10)
                return -1;
            v = v * 10 + digit;
            c = fgetc(stream);
        }
        if (!digits || c != (j + 1 == FIELDS ? '\n' : ' '))
            return -1;
        row[j] = negative ? -v : v;
        if (j + 1 < FIELDS)
            c = fgetc(stream);
    }
    return 1;
}

static int is_exponent(int32_t n)
{
    return n == 2 || n == 3 || n == 5 || n == 6 || n == 7;
}

/* Largest products: 215^4, 7*10000^2, 1000*128^3, 2*60000*128^2
 * and 8192*12^5 all fit a signed 32-bit lane. All factors are positive. */
static int valid(const int32_t v[FIELDS])
{
    static const int32_t limits[INPUTS] = {
        215, 215, 4, 10000, 10000, 10000, 10000, 1000, 1000,
        128, 128, 128, 128, 1000, 60000, 7, 7, 8192, 8192, 12, 12
    };
    for (int j = 0; j < INPUTS; ++j)
        if (v[j] <= 0 || v[j] > limits[j])
            return 0;
    if (v[A2] >= v[A1] || v[NECK] >= v[RADIUS] || v[GREEN_DENSITY] > v[DENSITY]
        || v[LENGTH] > v[GREEN_LENGTH] || v[PORE] > v[INITIAL_PORE])
        return 0;
    if (!is_exponent(v[N_HIGH]) || !is_exponent(v[N_LOW])
        || v[N_HIGH] <= v[N_LOW] || v[U] >= v[V])
        return 0;
    for (int j = CROSSOVER; j < OUTPUTS; ++j)
        if (v[INPUTS + j] < -1 || v[INPUTS + j] > 1)
            return 0;
    return v[INPUTS + NUMERATOR] > 0 && v[INPUTS + DENOMINATOR] > 0;
}

static size_t read_batch(FILE *stream)
{
    size_t n = 0;
    int32_t row[FIELDS];
    int status;
    while ((status = read_row(stream, row)) != 0) {
        if (status < 0 || n == MAX_ROWS || !valid(row)) {
            fprintf(stderr, "invalid schedule on row %zu\n", n + 1);
            return 0;
        }
        for (int j = 0; j < INPUTS; ++j)
            schedules.col[j][n] = row[j];
        for (int j = 0; j < OUTPUTS; ++j)
            expected.col[j][n] = row[INPUTS + j];
        ++n;
    }

    /* Only count rows that reach complete vectors in both builds. */
    unsigned powers = 0;
    unsigned signs[OUTPUTS] = {0};
    unsigned pairs[8][8] = {{0}};
    for (size_t i = 0; i < n - n % 16; ++i) {
        powers |= 1u << (schedules.col[EXPONENT][i] - 1);
        for (int j = CROSSOVER; j <= BALANCE; ++j)
            signs[j] |= 1u << (expected.col[j][i] + 1);
        const int32_t hi = schedules.col[N_HIGH][i], lo = schedules.col[N_LOW][i];
        pairs[hi][lo] |= 1u << (expected.col[PAIR][i] + 1);
    }
    int complete = 0;
    for (int hi = 3; hi <= 7; ++hi)
        for (int lo = 2; lo < hi; ++lo)
            complete += pairs[hi][lo] == 7;
    if (n < 4096 || powers != 15 || complete != 10 || signs[CROSSOVER] != 7
        || signs[MASS] != 7 || signs[BALANCE] != 7) {
        fputs("insufficient schedule coverage\n", stderr);
        return 0;
    }
    return n;
}

static void compare(int engine, size_t begin, size_t end, size_t n)
{
    for (int j = 0; j < OUTPUTS; ++j) {
        for (size_t i = 0; i < n; ++i) {
            const int32_t want = (i >= begin && i < end) ? expected.col[j][i] : INT32_MIN;
            const int32_t got = actual.col[j][i];
            if (((uint32_t)got ^ (uint32_t)want) != 0) {
                fprintf(stderr, "%s: wrong %s on row %zu, got %" PRId32 ", expected %" PRId32 "\n",
                        names[engine], quantities[j], i + 1, got, want);
                exit(3);
            }
        }
    }
}

static void check_range(int engine, size_t begin, size_t end, size_t n)
{
    for (int j = 0; j < OUTPUTS; ++j)
        for (size_t i = 0; i < n; ++i)
            actual.col[j][i] = INT32_MIN;
    kernels[engine](&schedules, &actual, begin, end);
    compare(engine, begin, end, n);
}

static void verify(size_t n)
{
    for (int engine = 0; engine < ENGINES; ++engine) {
        check_range(engine, 0, n, MAX_ROWS);
        /* Misalign every column by four bytes and guard both ends. */
        for (size_t length = 0; length <= 48; ++length)
            check_range(engine, 1, 1 + length, 64);
        printf("%s vs rational oracle: %zu schedules, %d outputs, 10 pairs, "
               "49 subranges, 0 differing bits\n", names[engine], n, OUTPUTS);
    }
}

static int by_ticks(const void *a, const void *b)
{
    const clock_t x = *(const clock_t *)a;
    const clock_t y = *(const clock_t *)b;
    return (x > y) - (x < y);
}

/* Floating point is confined to reporting elapsed CPU time. */
static void benchmark(size_t n)
{
    const size_t repeats = 16777216 / n;
    clock_t ticks[ENGINES][TRIALS];
    for (int engine = 0; engine < ENGINES; ++engine)
        kernels[engine](&schedules, &actual, 0, n);
    for (int trial = 0; trial < TRIALS; ++trial) {
        for (int order = 0; order < ENGINES; ++order) {
            const int engine = (trial + order) % ENGINES;
            const clock_t start = clock();
            for (size_t i = 0; i < repeats; ++i)
                kernels[engine](&schedules, &actual, 0, n);
            const clock_t stop = clock();
            if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start) {
                fputs("CPU clock unavailable or insufficient resolution\n", stderr);
                exit(EXIT_FAILURE);
            }
            ticks[engine][trial] = stop - start;
            compare(engine, 0, n, n);
        }
    }
    printf("CPU time, %d trials of %zu passes over %zu schedules, %ld ticks/s\n",
           TRIALS, repeats, n, (long)CLOCKS_PER_SEC);
    for (int engine = 0; engine < ENGINES; ++engine) {
        printf("%s ticks", names[engine]);
        for (int trial = 0; trial < TRIALS; ++trial)
            printf(" %ld", (long)ticks[engine][trial]);
        qsort(ticks[engine], TRIALS, sizeof(clock_t), by_ticks);
        const double median = (double)ticks[engine][TRIALS / 2];
        const double seconds = median / (double)CLOCKS_PER_SEC;
        printf(" | median %.6f s, %.3f ns/schedule, %.3fx scalar\n", seconds,
               seconds * 1e9 / (double)(n * repeats), (double)ticks[0][TRIALS / 2] / median);
    }
}

int main(int argc, char **argv)
{
    if (argc != 3 || (strcmp(argv[1], "verify") != 0 && strcmp(argv[1], "bench") != 0)) {
        fputs("usage: check verify|bench schedules.txt\n", stderr);
        return EXIT_FAILURE;
    }
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fputs("verification requires AVX2 and AVX-512F with operating system support\n", stderr);
        return EXIT_FAILURE;
    }
    FILE *stream = fopen(argv[2], "rb");
    if (!stream) {
        perror(argv[2]);
        return EXIT_FAILURE;
    }
    const size_t n = read_batch(stream);
    if (fclose(stream) != 0 || !n)
        return EXIT_FAILURE;
    if (strcmp(argv[1], "bench") == 0)
        benchmark(n);
    else
        verify(n);
    return EXIT_SUCCESS;
}
