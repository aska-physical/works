#include "heat.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { CELLS = 16384, STEPS = 1024, TRIALS = 5 };
static int64_t initial[CELLS], grid[CELLS], scratch[CELLS], reference[CELLS];

static void fail(const char *reason)
{
    fprintf(stderr, "benchmark failed: %s\n", reason);
    exit(EXIT_FAILURE);
}

/* Each sample includes validation, dispatch and the entire time loop.
 * Initialization and comparison are outside the timed region. */
static double timing(size_t width, int shift, int bc, int isa)
{
    double samples[TRIALS];
    for (int i = 0; i < TRIALS; ++i) {
        memcpy(grid, initial, sizeof(grid));
        clock_t start = clock();
        int status = heat_run(grid, scratch, width, CELLS / width, STEPS, shift, bc, isa);
        clock_t end = clock();
        if (status != HEAT_OK || memcmp(grid, reference, sizeof(grid)))
            fail("output differs from scalar reference");
        if (start == (clock_t)-1 || end == (clock_t)-1 || end <= start)
            fail("insufficient CPU clock resolution");
        double seconds = (double)(end - start) / CLOCKS_PER_SEC;
        int j = i;
        while (j && seconds < samples[j - 1]) {
            samples[j] = samples[j - 1];
            --j;
        }
        samples[j] = seconds;
    }
    return samples[TRIALS / 2];
}

static void benchmark(size_t width, int shift, int bc)
{
    const char *names[] = {"auto", "scalar", "avx2", "avx512f"};
    const char *boundary = bc == HEAT_NEUMANN ? "neumann" : "periodic";
    memcpy(reference, initial, sizeof(reference));
    if (heat_run(reference, scratch, width, CELLS / width, STEPS, shift, bc, HEAT_SCALAR))
        fail("scalar reference");
    int64_t residual = 0;
    for (size_t i = 0; i < CELLS; ++i)
        residual += reference[i] - initial[i];
    if (residual)
        fail("nonzero mass residual");

    double baseline = 0;
    for (int isa = HEAT_SCALAR; isa <= HEAT_AVX512F; ++isa) {
        if (!heat_supported(isa)) continue;
        double seconds = timing(width, shift, bc, isa);
        if (isa == HEAT_SCALAR) baseline = seconds;
        printf("%zux%zu %s 1/%d %s %.2f %.2f\n",
               width, CELLS / width, boundary, 1 << shift, names[isa],
               (double)CELLS * STEPS / (seconds * 1e6), baseline / seconds);
    }
}

int main(void)
{
    for (int64_t j = 0; j < CELLS; ++j)
        initial[j] = ((j * (j * 2077 + 29)) % 4099 - 2049) * 1073741821 + j;
    printf("steps=%d trials=%d statistic=median clock=process_cpu\n", STEPS, TRIALS);
    puts("grid boundary r path Mcells/s speedup");
    for (int s = 2; s <= 3; ++s) {
        benchmark(CELLS, s, HEAT_PERIODIC);
        benchmark(256, s, HEAT_NEUMANN);
    }
    return EXIT_SUCCESS;
}
