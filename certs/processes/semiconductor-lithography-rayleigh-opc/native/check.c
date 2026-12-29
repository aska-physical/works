#include "reference.h"

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { CASES = 8195, PATHS = 3, TRIALS = 7, ROUNDS = 1024 };
_Static_assert(CASES <= (int)CAPACITY, "batch too large");
static Batch input;
static Results expected, actual;
static Kernel *const run[PATHS] = {scalar, avx2, avx512f};
static const char *const path[PATHS] = {"scalar", "avx2", "avx512f"};
static const char *const field[OUTPUTS] = {
    "image", "print", "overlap", "energy", "window", "legal"
};

/* Compare all 32 bits of every output, including the untouched guards. */
static unsigned int compare(int k, size_t first, size_t end, bool report)
{
    unsigned int bits = 0;
    for (int f = 0; f < OUTPUTS; ++f) {
        for (size_t i = 0; i < CAPACITY; ++i) {
            int32_t value = i >= first && i < end ? expected.field[f][i] : -1;
            uint32_t difference = (uint32_t)value ^ (uint32_t)actual.field[f][i];
            if (report && difference != 0 && bits == 0) {
                fprintf(stderr, "mismatch %s %s column %zu, expected %" PRId32
                        ", received %" PRId32 "\n", path[k], field[f], i,
                        value, actual.field[f][i]);
            }
            while (difference) {
                ++bits;
                difference &= difference - 1;
            }
        }
    }
    if (report && bits != 0) {
        fprintf(stderr, "%u differing bits\n", bits);
    }
    return bits;
}

static bool verify(size_t first, size_t end)
{
    for (int k = 0; k < PATHS; ++k) {
        memset(&actual, 0xff, sizeof actual);
        run[k](&input, &actual, first, end);
        if (compare(k, first, end, true) != 0) {
            return false;
        }
    }
    return true;
}

/* Flip one output bit at a time, varying the column across SIMD lanes.
   Copy its representation to include the sign bit without a signed shift. */
static bool injections(void)
{
    int killed = 0;
    for (int k = 0; k < PATHS; ++k) {
        memset(&actual, 0xff, sizeof actual);
        run[k](&input, &actual, 0, CASES);
        if (compare(k, 0, CASES, true) != 0) {
            return false;
        }
        for (int f = 0; f < OUTPUTS; ++f) {
            for (int bit = 0; bit < 32; ++bit) {
                int32_t *word = &actual.field[f][bit];
                int32_t saved = *word;
                uint32_t broken = (uint32_t)saved ^ (UINT32_C(1) << bit);
                memcpy(word, &broken, sizeof broken);
                if (compare(k, 0, CASES, false) != 1) {
                    fprintf(stderr, "Missed bit %d in %s %s\n", bit, path[k], field[f]);
                    return false;
                }
                *word = saved;
                ++killed;
            }
        }
    }
    printf("Native single-bit mutations killed %d/%d (100%%)\n",
           killed, PATHS * OUTPUTS * 32);
    return killed == PATHS * OUTPUTS * 32;
}

/* Accept plain decimal records. Range checks precede every kernel call. */
static bool parse(char *line, size_t i)
{
    for (int f = 0; f < INPUTS; ++f) {
        char *end;
        errno = 0;
        long x = strtol(line, &end, 10);
        if (errno || end == line || x < 0 || x > INT32_MAX ||
            (*end && !isspace((unsigned char)*end))) {
            return false;
        }
        input.field[f][i] = (int32_t)x;
        line = end;
    }
    while (isspace((unsigned char)*line)) {
        ++line;
    }
    return *line == '\0';
}

static bool emit(size_t n)
{
    if (!reference(&input, &expected, n) || !verify(0, n)) {
        return false;
    }
    for (size_t i = 0; i < n; ++i) {
        for (int f = 0; f < OUTPUTS; ++f) {
            printf("%" PRId32 "%c", actual.field[f][i],
                   f + 1 == OUTPUTS ? '\n' : ' ');
        }
    }
    return !ferror(stdout);
}

static bool stream(void)
{
    char line[512];
    size_t n = 0;
    bool seen = false;
    for (;;) {
        size_t length = 0;
        int c;
        while ((c = getchar()) != EOF && c != '\n') {
            if (c == 0 || c > 127 || length == sizeof line - 1) {
                return false;
            }
            line[length++] = (char)c;
        }
        if (c == EOF && length == 0) {
            break;
        }
        line[length] = '\0';
        if (!parse(line, n)) {
            return false;
        }
        seen = true;
        if (++n == CAPACITY) {
            if (!emit(n)) {
                return false;
            }
            n = 0;
        }
    }
    return seen && !ferror(stdin) && (n == 0 || emit(n)) && fflush(stdout) == 0;
}

static bool benchmark(void)
{
    uint64_t times[PATHS][TRIALS];
    for (int trial = 0; trial < TRIALS; ++trial) {
        for (int step = 0; step < PATHS; ++step) {
            int k = (step + trial) % PATHS;
            memset(&actual, 0xff, sizeof actual);
            clock_t start = clock();
            for (int batch = 0; batch < ROUNDS; ++batch) {
                run[k](&input, &actual, 0, CASES);
            }
            clock_t finish = clock();
            if (start == (clock_t)-1 || finish == (clock_t)-1 || finish <= start ||
                compare(k, 0, CASES, true) != 0) {
                return false;
            }
            uint64_t ticks = (uint64_t)(finish - start);
            int j = trial;
            while (j > 0 && times[k][j-1] > ticks) {
                times[k][j] = times[k][j-1];
                --j;
            }
            times[k][j] = ticks;
        }
    }
    printf("CPU medians over %d trials of %d combined cases (%ld ticks/s)\n",
           TRIALS, CASES * ROUNDS, (long)CLOCKS_PER_SEC);
    for (int k = 0; k < PATHS; ++k) {
        uint64_t t = times[k][TRIALS / 2];
        uint64_t ratio = (100 * times[0][TRIALS / 2] + t / 2) / t;
        printf("%-7s %" PRIu64 " ticks, %" PRIu64 ".%02" PRIu64 "x\n",
               path[k], t, ratio / 100, ratio % 100);
    }
    return true;
}

int main(int argc, char **argv)
{
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fputs("Full verification requires AVX2 and AVX-512F.\n", stderr);
        return EXIT_FAILURE;
    }
    if (argc == 2 && strcmp(argv[1], "--stream") == 0) {
        if (!stream()) {
            fputs("Invalid input or failed stream verification.\n", stderr);
            return EXIT_FAILURE;
        }
        return EXIT_SUCCESS;
    }
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench") != 0)) {
        fputs("Expected no argument, --stream or --bench.\n", stderr);
        return EXIT_FAILURE;
    }
    examples(&input, CASES);
    if (!reference(&input, &expected, CASES) || !verify(0, CASES)) {
        return EXIT_FAILURE;
    }
    if (argc == 2) {
        return benchmark() ? EXIT_SUCCESS : EXIT_FAILURE;
    }
    for (size_t length = 0; length < 32; ++length) {
        if (!verify(3, 3 + length)) {
            return EXIT_FAILURE;
        }
    }
    printf("%d patches, pupils, windows and graphs, 32 unaligned lengths, "
           "scalar/AVX2/AVX-512F vs reference, 0 differing bits\n", CASES);
    return injections() ? EXIT_SUCCESS : EXIT_FAILURE;
}
