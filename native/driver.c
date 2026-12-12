#include "engine.h"

#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { BLOCKS = 4096 / WIDTH, PATHS = 3, TRIALS = 7, REPEATS = 192 };
static Schedules input[BLOCKS];
static Results expected[BLOCKS];
static Kernel *const kernels[PATHS] = {scalar, avx2, avx512f};
static const char *const paths[PATHS] = {"scalar", "AVX2", "AVX-512F"};

static void stop(const char *message)
{
    fprintf(stderr, "%s\n", message);
    exit(EXIT_FAILURE);
}

static int64_t number(int64_t lo, int64_t hi)
{
    char token[32], *end;
    if (scanf("%31s", token) != 1)
        stop("incomplete reference data");
    errno = 0;
    intmax_t value = strtoimax(token, &end, 10);
    if (errno || *end || value < lo || value > hi)
        stop("invalid integer or input outside the supported grid");
    return (int64_t)value;
}

static void read_column(Schedules *in, Results *out, int j)
{
    for (int i = 0; i < PLIES; ++i) {
        int32_t c = (int32_t)number(0, 50);
        int32_t p = (int32_t)number(-25, 25);
        if (p * p != c * (50 - c))
            stop("invalid angle");
        in->cos2[i][j] = c;
        in->cossin[i][j] = p;
        in->half_ticks[i][j] = (int32_t)number(1, 2);
    }
    for (int i = 0; i < 3; ++i)
        in->strain[i][j] = (int32_t)number(-7, 7);
    for (int i = 0; i < 3; ++i)
        in->curvature[i][j] = (int32_t)number(-1, 1);
    in->thermal[j] = (int32_t)number(-5, 0);

    for (int k = 0; k < 3; ++k)
        for (int m = 0; m < 6; ++m)
            out->abd[k][m][j] = (int32_t)number(INT32_MIN, INT32_MAX);
    for (int f = 0; f < FACES; ++f) {
        for (int k = 0; k < 3; ++k)
            out->stress[f][k][j] = (int32_t)number(INT32_MIN, INT32_MAX);
        out->index[f][j % 2][j / 2] = number(INT64_MIN, INT64_MAX);
        out->exceeds[f][j % 2][j / 2] = number(-1, 0);
    }
}

static size_t differing_bits(const Results *left, const Results *right)
{
    const unsigned char *a = (const unsigned char *)left;
    const unsigned char *b = (const unsigned char *)right;
    size_t count = 0;
    for (size_t i = 0; i < sizeof *left; ++i)
        for (unsigned bits = a[i] ^ b[i]; bits; bits &= bits - 1U)
            ++count;
    return count;
}

static int verify(void)
{
    if (sizeof(Results) != WIDTH * (18 * 4 + FACES * (3 * 4 + 2 * 8)))
        stop("unexpected padding in results");
    size_t reference[PATHS] = {0}, pair[PATHS] = {0};
    Results got[PATHS];
    for (int b = 0; b < BLOCKS; ++b) {
        memset(got, 0xa5, sizeof got);
        for (int p = 0; p < PATHS; ++p) {
            kernels[p](&input[b], &got[p]);
            reference[p] += differing_bits(&got[p], &expected[b]);
        }
        for (int p = 0; p < PATHS; ++p)
            pair[p] += differing_bits(&got[p], &got[(p + 1) % PATHS]);
    }
    int mismatch = 0;
    for (int p = 0; p < PATHS; ++p) {
        printf("%s vs rational oracle %zu, vs %s %zu differing bits\n",
               paths[p], reference[p], paths[(p + 1) % PATHS], pair[p]);
        if (reference[p] || pair[p])
            mismatch = 1;
    }
    if (mismatch) {
        fprintf(stderr, "kernel output mismatch\n");
        return 2;
    }
    printf("%d schedules, %d faces, %zu bits per path\n",
           BLOCKS * WIDTH, BLOCKS * WIDTH * FACES, sizeof(Results) * BLOCKS * 8);
    return 0;
}

static int compare_ticks(const void *a, const void *b)
{
    clock_t x = *(const clock_t *)a, y = *(const clock_t *)b;
    return (x > y) - (x < y);
}

static clock_t measure(Kernel *kernel, uint32_t *checksum)
{
    Results out;
    uint32_t sum = 0;
    clock_t start = clock();
    for (int r = 0; r < REPEATS; ++r)
        for (int b = 0; b < BLOCKS; ++b) {
            kernel(&input[b], &out);
            sum += (uint32_t)out.index[r % FACES][b % 2][b % (WIDTH / 2)];
        }
    clock_t end = clock();
    if (start == (clock_t)-1 || end == (clock_t)-1 || end <= start)
        stop("invalid process clock");
    *checksum = sum;
    return end - start;
}

static void benchmark(void)
{
    clock_t ticks[PATHS][TRIALS];
    uint32_t common = 0;
    for (int t = 0; t < TRIALS; ++t)
        for (int k = 0; k < PATHS; ++k) {
            int p = (k + t) % PATHS;
            uint32_t sum;
            ticks[p][t] = measure(kernels[p], &sum);
            if (!t && !k)
                common = sum;
            if (common != sum)
                stop("benchmark checksum disagreement");
        }
    printf("Process CPU time, %d trials of %d schedules, checksum %08" PRIx32 "\n",
           TRIALS, REPEATS * BLOCKS * WIDTH, common);
    for (int p = 0; p < PATHS; ++p) {
        printf("%s ticks", paths[p]);
        for (int t = 0; t < TRIALS; ++t)
            printf(" %jd", (intmax_t)ticks[p][t]);
        qsort(ticks[p], TRIALS, sizeof(clock_t), compare_ticks);
        double median = (double)ticks[p][TRIALS / 2];
        printf(", median %.3f ms, %.3fx scalar\n", 1000.0 * median / CLOCKS_PER_SEC,
               (double)ticks[0][TRIALS / 2] / median);
    }
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench")))
        stop("expected no argument or --bench");
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f"))
        stop("verification requires AVX2 and AVX-512F");
    for (int b = 0; b < BLOCKS; ++b)
        for (int j = 0; j < WIDTH; ++j)
            read_column(&input[b], &expected[b], j);
    char extra;
    if (scanf(" %c", &extra) != EOF || ferror(stdin))
        stop("trailing reference data or read error");
    int result = verify();
    if (result == 0 && argc == 2)
        benchmark();
    return result;
}
