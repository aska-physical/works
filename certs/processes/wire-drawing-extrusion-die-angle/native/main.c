#include "kernel.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const struct {
    const char *name;
    kernel *run;
} engines[] = {{"scalar", scalar}, {"AVX2", avx2}, {"AVX-512F", avx512}};

enum {
    ENGINES = sizeof engines / sizeof engines[0],
    SHORT_MAX = 65, TRIALS = 7, REPEATS = 32
};

struct batch {
    const uint32_t *expected;
    uint32_t *in, *out;
    size_t n, stride, prefix;
};

/* Leave no correct answers behind for an implementation that misses a store. */
static void poison(const struct batch *b)
{
    for (size_t j = 0; j < OUTPUTS; ++j)
        for (size_t i = 0; i < b->n; ++i)
            b->out[j * b->stride + i] = ~b->expected[j * ROWS + i];
}

static int compare(const struct batch *b, size_t engine)
{
    const char *name = engines[engine].name;
    for (size_t j = 0; j < OUTPUTS; ++j) {
        const uint32_t *out = b->out + j * b->stride;
        for (size_t i = 0; i < b->n; ++i) {
            uint32_t want = b->expected[j * ROWS + i];
            if (out[i] != want) {
                fprintf(stderr, "mismatch %s n=%zu field=%zu row=%zu"
                        " got=%08" PRIx32 " expected=%08" PRIx32 "\n",
                        name, b->n, j, i, out[i], want);
                return 1;
            }
        }
        for (size_t i = b->n; i < b->stride; ++i)
            if (out[i] != UINT32_C(0xa5a5a5a5))
                goto overrun;
    }
    for (size_t i = 0; i < b->prefix; ++i)
        if ((b->out - b->prefix)[i] != UINT32_C(0xa5a5a5a5))
            goto overrun;
    return 0;
overrun:
    fprintf(stderr, "mismatch %s n=%zu output guard\n", name, b->n);
    return 1;
}

static int order(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static int benchmark(const struct batch *b)
{
    double samples[ENGINES][TRIALS];
    for (size_t t = 0; t < TRIALS; ++t) {
        for (size_t k = 0; k < ENGINES; ++k) {
            size_t e = (t + k) % ENGINES;
            engines[e].run(b->in, b->out, b->n, b->stride);
            poison(b);
            clock_t start = clock();
            for (size_t r = 0; r < REPEATS; ++r)
                engines[e].run(b->in, b->out, b->n, b->stride);
            clock_t end = clock();
            if (start == (clock_t)-1 || end == (clock_t)-1 || end <= start) {
                fputs("CPU timer unavailable or too coarse\n", stderr);
                return 2;
            }
            samples[e][t] = 1e9 * (end - start) / CLOCKS_PER_SEC / REPEATS / b->n;
            if (compare(b, e))
                return 1;
        }
    }
    printf("CPU time, %d trials of %d batches of %zu rows\n", TRIALS, REPEATS, b->n);
    for (size_t e = 0; e < ENGINES; ++e) {
        qsort(samples[e], TRIALS, sizeof(double), order);
        double median = samples[e][TRIALS / 2];
        printf("%-8s median %.3f ns/row  %.3fx scalar\n",
               engines[e].name, median, samples[0][TRIALS / 2] / median);
    }
    return 0;
}

static int exercise(const uint32_t *table, size_t n, int bench)
{
    /* Short windows start off alignment and end at the input allocation edge.
       Full fields start on cache lines, with an odd number of lines per field. */
    size_t prefix = n == ROWS ? 16 : 17;
    size_t stride = n == ROWS ? (n / 32 + 2) * 32 + 16 : n + prefix;
    size_t in_bytes = INPUTS * stride * sizeof(uint32_t);
    size_t out_bytes = (OUTPUTS + 1) * stride * sizeof(uint32_t);
    uint32_t *x = n == ROWS ? aligned_alloc(64, in_bytes) : malloc(in_bytes);
    uint32_t *y = n == ROWS ? aligned_alloc(64, out_bytes) : malloc(out_bytes);
    int status = 2;
    if (!x || !y) {
        fputs("allocation failed\n", stderr);
        goto done;
    }
    memset(x, 0, in_bytes);
    memset(y, 0xa5, out_bytes);
    struct batch b = {table + INPUTS * ROWS, x + prefix, y + prefix, n, stride, prefix};
    for (size_t j = 0; j < INPUTS; ++j)
        memcpy(b.in + j * stride, table + j * ROWS, n * sizeof(uint32_t));
    for (size_t e = 0; e < ENGINES; ++e) {
        poison(&b);
        engines[e].run(b.in, b.out, n, stride);
        status = compare(&b, e);
        if (status)
            goto done;
    }
    if (bench)
        status = benchmark(&b);
done:
    free(y);
    free(x);
    return status;
}

/* Evaluate the domain independently of the supplied answers. Even when a row
   is invalid, all three implementations must agree on its validity bit. */
static int check_domain(const uint32_t *table)
{
    size_t bytes = ROWS * sizeof(uint32_t);
    uint32_t *out = malloc((OUTPUTS + 1) * bytes);
    if (!out) {
        fputs("allocation failed\n", stderr);
        return 2;
    }
    uint32_t *valid = out + OUTPUTS * ROWS;
    for (size_t e = 0; e < ENGINES; ++e) {
        memset(out, 0xff, bytes);
        engines[e].run(table, out, ROWS, ROWS);
        for (size_t i = 0; i < ROWS; ++i) {
            if (out[i] > 1 || (e && out[i] != valid[i])) {
                fprintf(stderr, "mismatch %s validity row=%zu\n", engines[e].name, i);
                free(out);
                return 1;
            }
        }
        if (!e)
            memcpy(valid, out, bytes);
    }
    for (size_t i = 0; i < ROWS; ++i) {
        if (!valid[i]) {
            fprintf(stderr, "invalid input row=%zu\n", i);
            free(out);
            return 2;
        }
    }
    free(out);
    return 0;
}

static int verify(const uint32_t *table, int bench)
{
    int status = check_domain(table);
    if (status)
        return status;
    for (size_t n = 0; n <= SHORT_MAX; ++n) {
        status = exercise(table + ROWS - n, n, 0);
        if (status)
            return status;
    }
    status = exercise(table, ROWS, bench);
    if (!status)
        printf("%zu rows, %zu output words per row, tails 0..%d, "
               "scalar / AVX2 / AVX-512F vs oracle, 0 differing bits\n",
               (size_t)ROWS, (size_t)OUTPUTS, SHORT_MAX);
    return status;
}

int main(int argc, char **argv)
{
    if (argc != 2 && !(argc == 3 && strcmp(argv[2], "--bench") == 0)) {
        fputs("expected FILE [--bench]\n", stderr);
        return 2;
    }
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fputs("verification requires AVX2 and AVX-512F\n", stderr);
        return 2;
    }
    FILE *file = fopen(argv[1], "rb");
    if (!file) {
        perror("opening batch");
        return 2;
    }
    /* The target is little-endian x86. Reject a partial or extended table. */
    size_t bytes = (INPUTS + OUTPUTS) * (size_t)ROWS * sizeof(uint32_t);
    uint32_t *table = malloc(bytes);
    int ok = table && fread(table, 1, bytes, file) == bytes &&
             fgetc(file) == EOF && !ferror(file);
    if (fclose(file) != 0 || !ok) {
        fputs("invalid batch size or read failure\n", stderr);
        free(table);
        return 2;
    }
    int status = verify(table, argc == 3);
    free(table);
    return status;
}
