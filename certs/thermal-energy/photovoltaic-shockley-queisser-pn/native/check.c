#include "pv.h"

#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

enum { ENGINES = 3, TRIALS = 7, REPEATS = 512, DIFFERENCE = 42 };
static const Engine *const engines[ENGINES] = { &scalar, &avx2, &avx512f };
static Samples data;
static Results expected, actual;

/* Reject overflow before conversion. INT32_MIN is reserved as a guard. */
static bool read_value(FILE *f, int end, int32_t *value)
{
    int c = fgetc(f);
    bool negative = c == '-';
    if (negative) c = fgetc(f);
    if (c < '0' || c > '9') return false;
    int32_t a = 0;
    do {
        int digit = c - '0';
        if (a > (INT32_MAX - digit) / 10) return false;
        a = 10 * a + digit;
        c = fgetc(f);
    } while (c >= '0' && c <= '9');
    if (c != end) return false;
    *value = negative ? -a : a;
    return true;
}

static bool read_table(FILE *f)
{
    static const int32_t lo[INPUTS] = { 0, 0, 1, 1, 0, 0, 1, 1, 1, 0, 0 };
    static const int32_t hi[INPUTS] = {
        5000, 2000, 64, 4, 16, 100, 10000, 2000, 2000, 64, 64
    };
    int32_t previous = 0;
    for (size_t b = 0; b < BINS; ++b) {
        if (!read_value(f, ' ', &data.energy[b]) ||
            !read_value(f, '\n', &data.flux[b]) ||
            data.energy[b] <= previous || data.energy[b] > 4000 ||
            data.flux[b] < 1 || data.flux[b] > 20000) return false;
        previous = data.energy[b];
    }
    for (size_t i = 0; i < ROWS; ++i) {
        for (size_t k = 0; k < INPUTS; ++k) {
            int32_t *x = &data.x[k][i];
            if (!read_value(f, ' ', x) || *x < lo[k] || *x > hi[k]) return false;
        }
        for (size_t k = 0; k < OUTPUTS; ++k) {
            int end = k + 1 == OUTPUTS ? '\n' : ' ';
            if (!read_value(f, end, &expected.y[k][i])) return false;
        }
    }
    return fgetc(f) == EOF && !ferror(f);
}

static void run(const Engine *e, size_t domain, size_t count)
{
    if (domain < DOMAINS) {
        e->domain[domain](&data, &actual, count);
    } else {
        for (size_t d = 0; d < DOMAINS; ++d) e->domain[d](&data, &actual, count);
    }
}

/* Compare the entire output, including the untouched suffix in prefix tests. */
static bool identical(const Engine *e, size_t count)
{
    size_t bits = 0;
    for (size_t k = 0; k < OUTPUTS; ++k) {
        for (size_t i = 0; i < ROWS; ++i) {
            int32_t want = i < count ? expected.y[k][i] : INT32_MIN;
            int32_t got = actual.y[k][i];
            uint32_t diff = (uint32_t)got ^ (uint32_t)want;
            if (diff != 0 && bits == 0)
                fprintf(stderr, "%s row %zu field %zu: got %" PRId32
                        ", expected %" PRId32 "\n", e->name, i, k, got, want);
            while (diff != 0) {
                diff &= diff - 1u;
                ++bits;
            }
        }
    }
    if (bits != 0) fprintf(stderr, "%zu differing bits\n", bits);
    return bits == 0;
}

static bool test_count(const Engine *e, size_t count)
{
    for (size_t k = 0; k < OUTPUTS; ++k)
        for (size_t i = 0; i < ROWS; ++i) actual.y[k][i] = INT32_MIN;
    run(e, DOMAINS, count);
    return identical(e, count);
}

static bool test_engine(const Engine *e)
{
    if (!test_count(e, ROWS)) return false;
    for (size_t n = 0; n <= 33; ++n)
        if (!test_count(e, n)) return false;
    printf("%s: %d rows x %d outputs and prefixes 0..33, 0 differing bits\n",
           e->name, ROWS, OUTPUTS);
    return true;
}

static uintmax_t median(uintmax_t samples[TRIALS])
{
    for (size_t i = 1; i < TRIALS; ++i) {
        uintmax_t value = samples[i];
        size_t j = i;
        while (j > 0 && samples[j - 1] > value) {
            samples[j] = samples[j - 1];
            --j;
        }
        samples[j] = value;
    }
    return samples[TRIALS / 2];
}

static bool benchmark(void)
{
    static const char *const names[DOMAINS + 1] = {
        "spectrum", "point", "tandem", "combined"
    };
    printf("Median of %d trials, %d sweeps per trial, %" PRIuMAX
           " CPU ticks per second\n", TRIALS, REPEATS, (uintmax_t)CLOCKS_PER_SEC);
    for (size_t d = 0; d <= DOMAINS; ++d) {
        uintmax_t samples[ENGINES][TRIALS];
        for (size_t trial = 0; trial < TRIALS; ++trial) {
            for (size_t k = 0; k < ENGINES; ++k) {
                size_t a = (k + trial) % ENGINES;
                const Engine *e = engines[a];
                run(e, DOMAINS, ROWS);
                clock_t start = clock();
                for (size_t i = 0; i < REPEATS; ++i) run(e, d, ROWS);
                clock_t stop = clock();
                if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start) {
                    fputs("invalid processor time\n", stderr);
                    return false;
                }
                samples[a][trial] = (uintmax_t)(stop - start);
                if (!identical(e, ROWS)) return false;
            }
        }
        uintmax_t base = median(samples[0]);
        printf("%-8s scalar=%" PRIuMAX, names[d], base);
        for (size_t k = 1; k < ENGINES; ++k) {
            uintmax_t ticks = median(samples[k]);
            uintmax_t ratio = (100 * base + ticks / 2) / ticks;
            printf("  %s=%" PRIuMAX " (%" PRIuMAX ".%02" PRIuMAX "x)",
                   engines[k]->name, ticks, ratio / 100, ratio % 100);
        }
        putchar('\n');
    }
    return true;
}

int main(int argc, char **argv)
{
    bool timed = argc == 3 && strcmp(argv[2], "--bench") == 0;
    if (argc != 2 && !timed) {
        fputs("expected a table file and optional --bench\n", stderr);
        return 1;
    }
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fputs("AVX2 and AVX-512F are required for three-way verification\n", stderr);
        return 1;
    }
    FILE *f = fopen(argv[1], "rb");
    if (!f) {
        perror("input table");
        return 1;
    }
    bool valid = read_table(f);
    if (fclose(f) != 0 || !valid) {
        fputs("invalid input table\n", stderr);
        return 2;
    }
    for (size_t i = 0; i < ENGINES; ++i)
        if (!test_engine(engines[i])) return DIFFERENCE;
    if (timed && !benchmark()) return 1;
    return 0;
}
