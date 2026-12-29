#include "engine.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { PATHS = 3, TRIALS = 7, REPEATS = 256 };
static kernel *const run[PATHS] = { scalar, avx2, avx512f };
static const char *const name[PATHS] = { "scalar", "AVX2", "AVX-512F" };
static inputs data;
static results oracle, actual[PATHS];

static void require(int condition, const char *message)
{
    if (!condition) {
        fprintf(stderr, "%s\n", message);
        exit(EXIT_FAILURE);
    }
}

static void read_fixture(const char *path)
{
    FILE *file = fopen(path, "rb");
    require(file != NULL, "cannot open fixture");
    for (size_t j = 0; j < INPUTS; ++j)
        require(fread(data.column[j], sizeof(uint64_t), ROWS, file) == ROWS, "short input");
    for (size_t j = 0; j < OUTPUTS; ++j)
        require(fread(oracle.column[j], sizeof(uint64_t), ROWS, file) == ROWS, "short oracle");
    require(fgetc(file) == EOF && !ferror(file), "bad fixture length");
    require(fclose(file) == 0, "fixture close failed");

    static const uint64_t min[INPUTS] = {
        1, 50000, 2, 1, 1, 100, 0, 0, 1, 1, 0, 0, 0, 0
    };
    static const uint64_t max[INPUTS] = {
        2500, 250000, 500, 200, 200, 10000, 1000000, 10000,
        80, 80, 49, 150, 2*SCALE, 2*SCALE
    };
    for (size_t j = 0; j < INPUTS; ++j)
        for (size_t i = 0; i < ROWS; ++i)
            require(min[j] <= data.column[j][i] && data.column[j][i] <= max[j],
                    "input outside the supported domain");
    for (size_t i = 0; i < ROWS; ++i) {
        const uint64_t z = data.column[DEPTH][i];
        const uint64_t lo = data.column[ANGLE_LO][i], hi = data.column[ANGLE_HI][i];
        const uint64_t scale = 50 * SCALE;
        const uint64_t factor = 2 * (2500 + z*z) * (100 + data.column[NU][i]);
        require(hi == lo + 1 && z * hi <= scale, "invalid angular interval");
        require(factor * (scale - z * lo) <= 3 * 2500 * 100 * scale, "negative shear");
    }
}

static void compare(const results *a, const results *b, const char *label)
{
    for (size_t j = 0; j < OUTPUTS; ++j) {
        for (size_t i = 0; i < ROWS; ++i) {
            const uint64_t diff = a->column[j][i] ^ b->column[j][i];
            if (diff != 0) {
                fprintf(stderr, "%s row %zu column %zu XOR %#" PRIx64 "\n", label, i, j, diff);
                exit(EXIT_FAILURE);
            }
        }
    }
}

static void check_paths(void)
{
    for (size_t p = 0; p < PATHS; ++p) {
        results *out = &actual[p];
        /* Unaligned starts, short ranges and all possible remainders. */
        for (size_t n = 0; n < 17; ++n) {
            memset(out, 0xff, sizeof *out);
            run[p](&data, out, 1, n + 1, CORRECT);
            for (size_t j = 0; j < OUTPUTS; ++j)
                for (size_t i = 0; i < STRIDE; ++i)
                    require(out->column[j][i] ==
                            ((i > 0 && i <= n) ? oracle.column[j][i] : UINT64_MAX),
                            "short range or guard failure");
        }
        memset(out, 0xff, sizeof *out);
        run[p](&data, out, 0, ROWS, CORRECT);
        compare(out, &oracle, name[p]);
        for (size_t j = 0; j < OUTPUTS; ++j)
            for (size_t i = ROWS; i < STRIDE; ++i)
                require(out->column[j][i] == UINT64_MAX, "overrun into column padding");
        for (size_t q = 0; q < p; ++q)
            compare(out, &actual[q], name[p]);
    }
    printf("Exact comparison: %d rows x %d words, oracle/scalar/AVX2/AVX-512F, 0 differing bits\n",
           ROWS, OUTPUTS);
}

static void check_faults(void)
{
    static const enum result changed[FAULTS] = {
        [SPHERE_RADIUS] = A3_N, [SPHERE_PRESSURE] = P3_N, [LINE_WIDTH] = B2_N,
        [LINE_PRESSURE] = P2_D, [POISSON] = TAU_LO, [ANGLE_SWAP] = TAU_LO,
        [VOLUME] = VOLUME_N, [DEPTH_AREA] = WEAR_D, [BALL_POWER] = BALL_D,
        [ROLLER_POWER] = ROLLER_N
    };
    int killed = 0;
    /* Count only complete vector groups. A fault in the scalar tail cannot
       make the packed implementation pass the mutation test. */
    const size_t n = ROWS - ROWS % 8;
    for (int f = 1; f < FAULTS; ++f) {
        for (size_t p = 0; p < PATHS; ++p) {
            results *out = &actual[p];
            memcpy(out, &oracle, sizeof *out);
            run[p](&data, out, 0, n, (enum fault)f);
            const size_t j = changed[f];
            if (memcmp(out->column[j], oracle.column[j], n * sizeof(uint64_t)) == 0) {
                fprintf(stderr, "%s mutation %d survived\n", name[p], f);
                exit(EXIT_FAILURE);
            }
            if (p != 0)
                compare(out, &actual[0], "inconsistent mutation");
            ++killed;
        }
    }
    printf("Native mutations killed: %d/%d (100%%)\n", killed, PATHS * (FAULTS - 1));
}

static uint64_t median(uint64_t ticks[TRIALS])
{
    for (size_t i = 1; i < TRIALS; ++i) {
        const uint64_t value = ticks[i];
        size_t j = i;
        while (j > 0 && value < ticks[j - 1]) {
            ticks[j] = ticks[j - 1];
            --j;
        }
        ticks[j] = value;
    }
    return ticks[TRIALS / 2];
}

static void benchmark(void)
{
    uint64_t ticks[PATHS][TRIALS];
    for (size_t p = 0; p < PATHS; ++p)
        run[p](&data, &actual[p], 0, ROWS, CORRECT);
    for (size_t t = 0; t < TRIALS; ++t) {
        for (size_t j = 0; j < PATHS; ++j) {
            const size_t p = (t + j) % PATHS;
            const clock_t start = clock();
            for (size_t i = 0; i < REPEATS; ++i)
                run[p](&data, &actual[p], 0, ROWS, CORRECT);
            const clock_t finish = clock();
            require(start != (clock_t)-1 && finish != (clock_t)-1 && finish > start,
                    "process clock unavailable or insufficient resolution");
            ticks[p][t] = (uint64_t)(finish - start);
            compare(&actual[p], &oracle, name[p]);
        }
    }
    const uint64_t baseline = median(ticks[0]);
    printf("Process CPU time, median of %d trials, %d rows per trial\n", TRIALS, ROWS * REPEATS);
    for (size_t p = 0; p < PATHS; ++p) {
        const uint64_t duration = median(ticks[p]);
        const uint64_t us = duration * 1000000 / (uint64_t)CLOCKS_PER_SEC;
        const uint64_t speed = (100 * baseline + duration / 2) / duration;
        printf("%-8s %" PRIu64 " us  %" PRIu64 ".%02" PRIu64 "x\n",
               name[p], us, speed / 100, speed % 100);
    }
}

int main(int argc, char **argv)
{
    require(argc == 2 || (argc == 3 && strcmp(argv[2], "--bench") == 0),
            "expected fixture path and optional --bench");
    require(__builtin_cpu_supports("avx2") && __builtin_cpu_supports("avx512f"),
            "full verification requires AVX2 and AVX-512F");
    read_fixture(argv[1]);
    check_paths();
    check_faults();
    if (argc == 3)
        benchmark();
    return EXIT_SUCCESS;
}
