#include "kernel.h"

#include <inttypes.h>
#include <stdio.h>
#include <time.h>

enum { TRIALS = 7, REPEATS = 4096, PATHS = 3 };
static inspections in;
static results out, reference;

static uint32_t draw(uint32_t limit)
{
    static uint32_t state = 123456789u;
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return 1u + state % limit;
}

static void prepare(void)
{
    for (size_t i = 0; i < BLOCK; ++i) {
        const uint32_t a = draw(255);
        const uint32_t s = draw(200);
        in.col[A][i] = a;
        in.col[AC][i] = a - 1u + draw(256u - a);
        in.col[T][i] = draw(255);
        in.col[S][i] = s;
        in.col[D][i] = draw(s < 16 ? s : 16);
        in.col[YIELD][i] = draw(255);
        in.col[TOUGHNESS2][i] = draw(38000000);
        in.col[GRIFFITH][i] = draw(38000000);
        in.col[STRAIN][i] = draw(2) - 1u;
    }
    scalar(&in, &reference, BLOCK);
}

static int matches(void)
{
    for (size_t j = 0; j < OUTPUTS; ++j) {
        for (size_t i = 0; i < BLOCK; ++i) {
            if (out.col[j][i] != reference.col[j][i]) {
                return 0;
            }
        }
    }
    return 1;
}

static uint64_t timed(kernel *fn)
{
    fn(&in, &out, BLOCK);
    const clock_t start = clock();
    for (int k = 0; k < REPEATS; ++k) {
        fn(&in, &out, BLOCK);
    }
    const clock_t stop = clock();
    if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start || !matches()) {
        return 0;
    }
    return (uint64_t)(stop - start);
}

static uint64_t median(uint64_t ticks[TRIALS])
{
    for (size_t i = 1; i < TRIALS; ++i) {
        const uint64_t next = ticks[i];
        size_t j = i;
        while (j > 0 && ticks[j - 1] > next) {
            ticks[j] = ticks[j - 1];
            --j;
        }
        ticks[j] = next;
    }
    return ticks[TRIALS / 2];
}

int main(void)
{
    kernel *const paths[PATHS] = {scalar, avx2, avx512};
    const char *const names[PATHS] = {"scalar", "AVX2", "AVX-512F"};
    uint64_t ticks[PATHS][TRIALS];
    uint64_t medians[PATHS];
    if (!available(avx2) || !available(avx512)) {
        fputs("benchmark requires AVX2 and AVX-512F\n", stderr);
        return 1;
    }
    prepare();
    for (size_t trial = 0; trial < TRIALS; ++trial) {
        for (size_t j = 0; j < PATHS; ++j) {
            const size_t p = (trial + j) % PATHS;
            ticks[p][trial] = timed(paths[p]);
            if (ticks[p][trial] == 0) {
                fputs("clock error or benchmark result mismatch\n", stderr);
                return 1;
            }
        }
    }

    printf("%d CPU-time trials, %d records x %d repeats, %" PRIu64 " ticks/s\n",
           TRIALS, BLOCK, REPEATS, (uint64_t)CLOCKS_PER_SEC);
    for (size_t p = 0; p < PATHS; ++p) {
        printf("%-8s ticks", names[p]);
        for (size_t t = 0; t < TRIALS; ++t) {
            printf(" %" PRIu64, ticks[p][t]);
        }
        medians[p] = median(ticks[p]);
        const uint64_t speed = (1000u * medians[0] + medians[p] / 2u) / medians[p];
        printf("  median=%" PRIu64 "  speedup=%" PRIu64 ".%03" PRIu64 "x\n",
               medians[p], speed / 1000u, speed % 1000u);
    }
    return 0;
}
