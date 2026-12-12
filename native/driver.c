#include "gear.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { LIMIT = 1048576, GUARD = 16, TRIALS = 7, ENGINES = 3 };
static const uint32_t sentinel = UINT32_C(0x93f6a4ce);

struct table {
    size_t n;
    int32_t *input;
    uint32_t *expected;
    uint32_t *buffer;
};

struct engine {
    const char *name;
    kernel run;
    int available;
    double times[TRIALS];
};

/* The x86 kernels and the table both use little-endian 32-bit words. */
static int read_table(FILE *file, struct table *t)
{
    char magic[8];
    uint32_t header[2];
    if (fread(magic, 1, 8, file) != 8 || memcmp(magic, "GEARv001", 8) ||
        fread(header, sizeof *header, 2, file) != 2 || header[0] != FIELDS ||
        !header[1] || header[1] > LIMIT) {
        fputs("invalid table header\n", stderr);
        return 0;
    }
    t->n = header[1];
    const size_t words = FIELDS * t->n;
    t->input = malloc(words * sizeof *t->input);
    t->expected = malloc(t->n * sizeof *t->expected);
    t->buffer = malloc((t->n + 2 * GUARD) * sizeof *t->buffer);
    if (!t->input || !t->expected || !t->buffer) {
        fputs("table allocation failed\n", stderr);
        return 0;
    }
    if (fread(t->input, sizeof *t->input, words, file) != words ||
        fread(t->expected, sizeof *t->expected, t->n, file) != t->n ||
        fgetc(file) != EOF || ferror(file)) {
        fputs("invalid table length or read error\n", stderr);
        return 0;
    }
    if (!valid_table(t->input, t->n, t->n)) {
        fputs("invalid field value\n", stderr);
        return 0;
    }
    return 1;
}

/* Poison every output bit so even a skipped all-zero row is detected. */
static void prepare(uint32_t *out, const uint32_t *expected, size_t n)
{
    for (size_t i = 0; i < GUARD; ++i) {
        (out - GUARD)[i] = sentinel;
        out[n + i] = sentinel;
    }
    for (size_t i = 0; i < n; ++i)
        out[i] = ~expected[i];
}

static int compare(const char *name, const uint32_t *out,
                   const uint32_t *expected, size_t offset, size_t n)
{
    for (size_t i = 0; i < GUARD; ++i) {
        if ((out - GUARD)[i] != sentinel || out[n + i] != sentinel) {
            fprintf(stderr, "%s guard mismatch at offset %zu, length %zu\n",
                    name, offset, n);
            return 1;
        }
    }
    size_t bits = 0;
    for (size_t i = 0; i < n; ++i) {
        uint32_t diff = out[i] ^ expected[i];
        if (diff && !bits)
            fprintf(stderr, "%s mismatch at row %zu, length %zu, "
                    "expected %08" PRIx32 ", got %08" PRIx32 "\n",
                    name, offset + i, n, expected[i], out[i]);
        while (diff) {
            ++bits;
            diff &= diff - 1;
        }
    }
    if (bits)
        fprintf(stderr, "%zu differing bits\n", bits);
    return bits != 0;
}

static int window(const struct engine *e, const struct table *t,
                  size_t offset, size_t n)
{
    uint32_t *out = t->buffer + GUARD + offset;
    const uint32_t *expected = t->expected + offset;
    prepare(out, expected, n);
    e->run(t->input + offset, t->n, out, n);
    return compare(e->name, out, expected, offset, n);
}

static int verify(const struct engine *e, const struct table *t)
{
    if (window(e, t, 0, t->n))
        return 1;
    /* Cross both vector widths twice. Suffixes end at the allocation
       boundary for the last input column, even for short tables. */
    const size_t limit = t->n < 47 ? t->n : 47;
    for (size_t n = 0; n <= limit; ++n) {
        if (window(e, t, 0, n) || window(e, t, t->n - n, n))
            return 1;
    }
    printf("%s  %zu rows, prefix/suffix lengths 0..%zu, 0 differing bits\n",
           e->name, t->n, limit);
    return 0;
}

static double median(double *times)
{
    for (size_t i = 1; i < TRIALS; ++i) {
        double x = times[i];
        size_t j = i;
        while (j && times[j - 1] > x) {
            times[j] = times[j - 1];
            --j;
        }
        times[j] = x;
    }
    return times[TRIALS / 2];
}

static int benchmark(struct engine engines[], const struct table *t)
{
    const size_t repeats = (4000000 + t->n - 1) / t->n;
    uint32_t *out = t->buffer + GUARD;
    printf("%zu rows x %zu passes per trial, process CPU milliseconds\n",
           t->n, repeats);
    for (int trial = 0; trial < TRIALS; ++trial) {
        for (int j = 0; j < ENGINES; ++j) {
            struct engine *e = &engines[(trial + j) % ENGINES];
            /* Warm this kernel. Only whole-table calls enter the timing. */
            if (window(e, t, 0, t->n))
                return 1;
            prepare(out, t->expected, t->n);
            const clock_t start = clock();
            for (size_t pass = 0; pass < repeats; ++pass)
                e->run(t->input, t->n, out, t->n);
            const clock_t end = clock();
            if (start == (clock_t)-1 || end == (clock_t)-1 || end <= start) {
                fputs("CPU clock failed or resolution too coarse\n", stderr);
                return 2;
            }
            if (compare(e->name, out, t->expected, 0, t->n))
                return 1;
            e->times[trial] = 1000.0 * (double)(end - start) / CLOCKS_PER_SEC;
        }
    }
    double baseline = 0;
    for (int i = 0; i < ENGINES; ++i) {
        struct engine *e = &engines[i];
        printf("%-8s", e->name);
        for (int j = 0; j < TRIALS; ++j)
            printf(" %.3f", e->times[j]);
        const double ms = median(e->times);
        if (i == 0)
            baseline = ms;
        printf("  median %.3f ms  %.2f M rows/s  %.3fx\n",
               ms, t->n * repeats / (1000.0 * ms), baseline / ms);
    }
    return 0;
}

int main(int argc, char **argv)
{
    if (argc != 3 || (strcmp(argv[1], "verify") && strcmp(argv[1], "bench"))) {
        fputs("usage: gear {verify|bench} TABLE\n", stderr);
        return 2;
    }
    const int bench = !strcmp(argv[1], "bench");
    struct engine engines[ENGINES] = {
        {"scalar", scalar, 1, {0}},
        {"AVX2", avx2, __builtin_cpu_supports("avx2"), {0}},
        {"AVX-512F", avx512, __builtin_cpu_supports("avx512f"), {0}}
    };
    FILE *file = fopen(argv[2], "rb");
    if (!file) {
        perror("opening table");
        return 2;
    }
    struct table t = {0};
    int status = read_table(file, &t) ? 0 : 2;
    if (fclose(file))
        status = 2;
    for (int i = 0; status != 2 && i < ENGINES; ++i) {
        if (engines[i].available)
            status |= verify(&engines[i], &t);
        else {
            fprintf(stderr, "%s unavailable\n", engines[i].name);
            if (bench)
                status = 2;
        }
    }
    if (!status && bench)
        status = benchmark(engines, &t);
    free(t.buffer);
    free(t.expected);
    free(t.input);
    return status;
}
