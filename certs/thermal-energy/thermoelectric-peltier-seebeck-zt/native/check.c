#include "engine.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { PATHS = 3 };
static kernel *const run[PATHS] = {scalar, avx2, avx512f};
static const char *const path[PATHS] = {"scalar", "AVX2", "AVX-512F"};

static inputs rows;
static outputs oracle, baseline, actual;

static void fail(const char *reason) {
    fprintf(stderr, "%s\n", reason);
    exit(EXIT_FAILURE);
}

static void read_table(void) {
    if (fread(rows.col, sizeof rows.col, 1, stdin) != 1 ||
        fread(oracle.col, sizeof oracle.col, 1, stdin) != 1 ||
        fgetc(stdin) != EOF || ferror(stdin)) {
        fail("Malformed operating point table");
    }

    /* Reject unsafe input before running any signed arithmetic. */
    static const int32_t lo[INPUTS] = {1,20,1,240,1,1,2,1,1,1,1,1,1,1};
    static const int32_t hi[INPUTS] = {8,400,300,320,100,40,32,31,7,7,7,7,64,64};
    for (size_t j = 0; j < CAPACITY; ++j) {
        for (size_t f = 0; f < INPUTS; ++f) {
            if (rows.col[f][j] < lo[f] || rows.col[f][j] > hi[f])
                fail("Operating point outside the scaled integer domain");
        }
        if (rows.col[P][j] <= rows.col[Q][j] || oracle.col[SQUARE_GAP][j] != 0)
            fail("Invalid optimum load witness");
    }
}

static size_t differing_bits(const outputs *other) {
    size_t changed = 0;
    for (size_t f = 0; f < OUTPUTS; ++f) {
        for (size_t j = 0; j < CAPACITY; ++j) {
            uint32_t bits = (uint32_t)actual.col[f][j] ^ (uint32_t)other->col[f][j];
            while (bits) {
                ++changed;
                bits &= bits - 1;
            }
        }
    }
    return changed;
}

static void check_full(void) {
    for (size_t n = 0; n < PATHS; ++n) {
        memset(actual.col, 0xa5, sizeof actual.col);
        run[n](&rows, &actual, 0, CAPACITY);
        if (n == 0) baseline = actual;
        const size_t oracle_bits = differing_bits(&oracle);
        const size_t scalar_bits = differing_bits(&baseline);
        printf("%s: %d points x %d words, differing bits vs oracle=%zu vs scalar=%zu\n",
               path[n], CAPACITY, OUTPUTS, oracle_bits, scalar_bits);
        if (oracle_bits || scalar_bits) {
            for (size_t f = 0; f < OUTPUTS; ++f) {
                for (size_t j = 0; j < CAPACITY; ++j) {
                    if (actual.col[f][j] != oracle.col[f][j]) {
                        fprintf(stderr, "row %zu column %zu got %" PRId32
                                " expected %" PRId32 "\n", j, f,
                                actual.col[f][j], oracle.col[f][j]);
                        exit(EXIT_FAILURE);
                    }
                }
            }
            fail("Scalar mismatch");
        }
    }
}

static void check_tails(void) {
    const size_t first = 3;
    for (size_t count = 0; count <= 33; ++count) {
        memset(baseline.col, 0xa5, sizeof baseline.col);
        for (size_t f = 0; f < OUTPUTS; ++f)
            memcpy(&baseline.col[f][first], &oracle.col[f][first], count * sizeof(int32_t));
        for (size_t n = 0; n < PATHS; ++n) {
            memset(actual.col, 0xa5, sizeof actual.col);
            run[n](&rows, &actual, first, first + count);
            if (memcmp(actual.col, baseline.col, sizeof actual.col) != 0)
                fail("Unaligned interval or guard word mismatch");
        }
    }
    puts("All widths passed guarded intervals of lengths 0 through 33");
}

static void check_false_squares(void) {
    /* Set m to 2 or 3, choosing a ratio distinct from each true p/q.
       With the new denominator 1 the gap is 2*r*k*(m^2 - (p/q)^2).
       The division is exact by the original square identity. */
    int32_t old_p[CAPACITY], old_q[CAPACITY];
    memcpy(old_p, rows.col[P], sizeof old_p);
    memcpy(old_q, rows.col[Q], sizeof old_q);
    for (size_t j = 0; j < CAPACITY; ++j) {
        rows.col[P][j] = old_p[j] == 2 * old_q[j] ? 3 : 2;
        rows.col[Q][j] = 1;
    }
    for (size_t n = 0; n < PATHS; ++n) {
        run[n](&rows, &actual, 0, CAPACITY);
        for (size_t j = 0; j < CAPACITY; ++j) {
            const int32_t p = old_p[j], q = old_q[j], m = rows.col[P][j];
            const int32_t scale = 2 * rows.col[R][j] * rows.col[K][j];
            const int32_t gap = scale * m * m - scale * p * p / (q * q);
            if (!gap || actual.col[SQUARE_GAP][j] != gap)
                fail("Incorrect residual for a false square witness");
        }
    }
    memcpy(rows.col[P], old_p, sizeof old_p);
    memcpy(rows.col[Q], old_q, sizeof old_q);
    puts("All paths rejected every false optimum ratio");
}

#ifdef TEST_MUTATIONS
static void check_mutations(void) {
    const mutation *const suites[] = {scalar_mutants, avx2_mutants, avx512f_mutants};
    size_t killed = 0;
    for (size_t n = 0; n < PATHS; ++n) {
        unsigned char tested[OUTPUTS] = {0};
        for (const mutation *m = suites[n]; m->run != NULL; ++m) {
            actual = oracle;
            m->run(&rows, &actual, 0, CAPACITY);
            const enum output f = m->affected;
            if (tested[f]) fail("Repeated fault site");
            tested[f] = 1;
            if (memcmp(actual.col[f], oracle.col[f], sizeof actual.col[f]) == 0) {
                fprintf(stderr, "Surviving mutation in %s %s\n", path[n], m->fault);
                exit(EXIT_FAILURE);
            }
            ++killed;
        }
    }
    if (killed != PATHS * OUTPUTS) fail("Incomplete mutation suite");
    printf("Native arithmetic mutations killed: %zu/%d (100%%)\n", killed, PATHS * OUTPUTS);
}
#endif

#ifdef BENCHMARK
enum { TRIALS = 7, PASSES = 1024 };

static void benchmark(void) {
    clock_t ticks[PATHS][TRIALS];
    for (size_t n = 0; n < PATHS; ++n) run[n](&rows, &actual, 0, CAPACITY);
    for (size_t t = 0; t < TRIALS; ++t) {
        for (size_t k = 0; k < PATHS; ++k) {
            const size_t n = (k + t) % PATHS;
            const clock_t start = clock();
            for (size_t rep = 0; rep < PASSES; ++rep)
                run[n](&rows, &actual, 0, CAPACITY);
            const clock_t stop = clock();
            if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start)
                fail("Insufficient process clock resolution");
            if (differing_bits(&oracle)) fail("Benchmark result mismatch");
            size_t slot = t;
            while (slot && ticks[n][slot - 1] > stop - start) {
                ticks[n][slot] = ticks[n][slot - 1];
                --slot;
            }
            ticks[n][slot] = stop - start;
        }
    }
    printf("%d process CPU time trials, %d points per trial, one thread\n",
           TRIALS, PASSES * CAPACITY);
    for (size_t n = 0; n < PATHS; ++n) {
        const uintmax_t median = (uintmax_t)ticks[n][TRIALS / 2];
        const uintmax_t us = median * UINTMAX_C(1000000) / (uintmax_t)CLOCKS_PER_SEC;
        const uintmax_t gain = ((uintmax_t)ticks[0][TRIALS / 2] * 100 + median / 2) / median;
        printf("%s median %" PRIuMAX " us, %" PRIuMAX ".%02" PRIuMAX "x speedup\n",
               path[n], us, gain / 100, gain % 100);
    }
}
#endif

int main(void) {
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f"))
        fail("Full verification requires AVX2 and AVX-512F");
    read_table();
    check_full();
    check_tails();
    check_false_squares();
#ifdef TEST_MUTATIONS
    check_mutations();
#endif
#ifdef BENCHMARK
    benchmark();
#endif
    return EXIT_SUCCESS;
}
