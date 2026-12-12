/* SPDX-License-Identifier: Apache-2.0 */
#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "chatter.h"

enum { MAX_ROWS = 1 << 20, MAX_BLOCKS = MAX_ROWS / LANES, PATHS = 3, TRIALS = 7 };
static Kernel *const kernels[PATHS] = {scalar, avx2, avx512f};
static const char *const names[PATHS] = {"scalar", "avx2", "avx512f"};

static Samples input[MAX_BLOCKS];
static Results oracle[MAX_BLOCKS], output[PATHS][MAX_BLOCKS];

static int parse_row(const char *s, int32_t fields[3 + FIELDS])
{
    if (strchr(s, '\n') == NULL) return 0;
    for (size_t j = 0; j < 3 + FIELDS; ++j) {
        char *end;
        errno = 0;
        long n = strtol(s, &end, 10);
        if (end == s || !isspace((unsigned char)*end) || errno != 0 ||
            n < INT32_MIN || n > INT32_MAX) return 0;
        fields[j] = (int32_t)n;
        s = end;
    }
    while (isspace((unsigned char)*s)) ++s;
    return *s == '\0' && valid_sample(fields[0], fields[1], fields[2])
        && fields[3 + REAL] >= -33792 && fields[3 + REAL] <= 16383
        && fields[3 + IMAG] >= -14336 && fields[3 + IMAG] <= 0
        && fields[3 + DENOM] >= 1 && fields[3 + DENOM] <= 1347420160
        && fields[3 + FLOOR_SIGN] >= -1 && fields[3 + FLOOR_SIGN] <= 1
        && fields[3 + LOBE_SIGN] >= -1 && fields[3 + LOBE_SIGN] <= 1;
}

static void record(size_t row, const int32_t fields[3 + FIELDS])
{
    const size_t i = row / LANES, j = row % LANES;
    input[i].u[j] = fields[0];
    input[i].v[j] = fields[1];
    input[i].p[j] = fields[2];
    for (size_t f = 0; f < FIELDS; ++f) oracle[i].value[f][j] = fields[3 + f];
}

static size_t read_grid(FILE *file)
{
    char line[256];
    size_t rows = 0;
    unsigned floor_mask = 0, lobe_mask = 0;
    int32_t fields[3 + FIELDS];
    while (fgets(line, sizeof line, file)) {
        if (rows == MAX_ROWS || !parse_row(line, fields)) {
            fprintf(stderr, "invalid grid row %zu\n", rows + 1);
            return 0;
        }
        floor_mask |= 1u << (1 + fields[3 + FLOOR_SIGN]);
        lobe_mask |= 1u << (1 + fields[3 + LOBE_SIGN]);
        record(rows++, fields);
    }
    if (ferror(file) || rows < 1000 || floor_mask != 7 || lobe_mask != 7) {
        fputs("incomplete grid or missing boundary cases\n", stderr);
        return 0;
    }
    /* Replicate the last valid row, including its reference values. */
    for (size_t i = rows; i % LANES != 0; ++i) record(i, fields);
    return rows;
}

static uint64_t differing_bits(const Results *a, const Results *b, size_t blocks)
{
    uint64_t count = 0;
    for (size_t i = 0; i < blocks; ++i) {
        for (size_t f = 0; f < FIELDS; ++f) {
            for (size_t j = 0; j < LANES; ++j) {
                uint32_t x = (uint32_t)a[i].value[f][j] ^ (uint32_t)b[i].value[f][j];
                for (; x != 0; x &= x - 1u) ++count;
            }
        }
    }
    return count;
}

static int check(size_t blocks)
{
    for (size_t i = 0; i < PATHS; ++i) {
        uint64_t bits = differing_bits(oracle, output[i], blocks);
        if (bits != 0) {
            fprintf(stderr, "%s vs oracle: %" PRIu64 " differing bits\n", names[i], bits);
            return 0;
        }
        for (size_t j = 0; j < i; ++j) {
            if (differing_bits(output[i], output[j], blocks) != 0) return 0;
        }
    }
    return 1;
}

static int compare_ticks(const void *a, const void *b)
{
    const uint64_t x = *(const uint64_t *)a, y = *(const uint64_t *)b;
    return (x > y) - (x < y);
}

static int benchmark(size_t blocks)
{
    const size_t repeats = (1u << 24) / (blocks * LANES) + 1;
    uint64_t times[PATHS][TRIALS];
    for (size_t trial = 0; trial < TRIALS; ++trial) {
        for (size_t slot = 0; slot < PATHS; ++slot) {
            const size_t i = (trial + slot) % PATHS;
            const clock_t start = clock();
            for (size_t j = 0; j < repeats; ++j) kernels[i](blocks, input, output[i]);
            const clock_t stop = clock();
            if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start) {
                fputs("no valid CPU interval\n", stderr);
                return 0;
            }
            times[i][trial] = (uint64_t)(stop - start);
        }
    }
    if (!check(blocks)) return 0;
    printf("%d trials, %zu padded evaluations per trial per path, median CPU time\n",
           TRIALS, repeats * blocks * LANES);
    for (size_t i = 0; i < PATHS; ++i) {
        qsort(times[i], TRIALS, sizeof times[i][0], compare_ticks);
        const uint64_t ticks = times[i][TRIALS / 2];
        const uint64_t us = ticks * 1000000u / (uint64_t)CLOCKS_PER_SEC;
        const uint64_t speed = (100u * times[0][TRIALS / 2] + ticks / 2) / ticks;
        printf("%-7s %6" PRIu64 " us   %" PRIu64 ".%02" PRIu64 "x\n",
               names[i], us, speed / 100, speed % 100);
    }
    return 1;
}

int main(int argc, char **argv)
{
    if (argc != 2 && !(argc == 3 && strcmp(argv[2], "--bench") == 0)) {
        fputs("usage: check GRID [--bench]\n", stderr);
        return 2;
    }
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fputs("verification requires AVX2 and AVX-512F\n", stderr);
        return 2;
    }
    FILE *file = fopen(argv[1], "rb");
    if (!file) {
        perror(argv[1]);
        return 2;
    }
    const size_t rows = read_grid(file);
    if (fclose(file) || !rows) return 2;
    const size_t blocks = (rows + LANES - 1) / LANES;
    for (size_t i = 0; i < PATHS; ++i) kernels[i](blocks, input, output[i]);
    if (!check(blocks)) return 1;
    printf("%zu rows + %zu padding, 5 words each, oracle/scalar/AVX2/AVX-512F: "
           "0 differing bits\n", rows, blocks * LANES - rows);
    if (argc == 3 && !benchmark(blocks)) return 2;
    return 0;
}
