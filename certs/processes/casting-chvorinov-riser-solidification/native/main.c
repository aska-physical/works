#include "casting.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* The wire format is little endian. Both vector targets are x86. */
enum { MAX_ROWS = 1048576, MASK_LIMIT = 2048, TRIALS = 7 };
static const int32_t upper[FIELDS] = {
    450, 450, 450, 450, 10000, 10000, 450, 450, 450, 450,
    100, 100, 4, 2, 10000, 10000, 20, 20, 20
};

struct batch {
    size_t n;
    int32_t *column[FIELDS];
    uint32_t *expected;
    uint32_t *out;
};

static void release(struct batch *b)
{
    for (size_t i = 0; i < FIELDS; ++i)
        free(b->column[i]);
    free(b->expected);
    free(b->out);
}

static const char *read_batch(FILE *f, struct batch *b)
{
    unsigned char magic[8];
    uint32_t count;
    if (fread(magic, 1, 8, f) != 8 || memcmp(magic, "CHVOR001", 8))
        return "signature";
    if (fread(&count, sizeof count, 1, f) != 1 || count < 1 || count > MAX_ROWS)
        return "row count";
    b->n = count;
    for (size_t i = 0; i < FIELDS; ++i) {
        int32_t *col = malloc(count * sizeof *col);
        b->column[i] = col;
        if (!col)
            return "allocation";
        if (fread(col, sizeof *col, count, f) != count)
            return "truncated column";
        for (size_t j = 0; j < count; ++j)
            if (col[j] < 1 || col[j] > upper[i])
                return "input out of range";
    }
    b->expected = malloc(count * sizeof *b->expected);
    b->out = malloc(count * sizeof *b->out);
    if (!b->expected || !b->out)
        return "allocation";
    if (fread(b->expected, sizeof *b->expected, count, f) != count)
        return "truncated answers";
    for (size_t j = 0; j < count; ++j)
        if (b->expected[j] >= MASK_LIMIT)
            return "answer out of range";
    if (fgetc(f) != EOF || ferror(f))
        return "trailing bytes or read error";
    return NULL;
}

enum { METHODS = 3 };
static kernel *const functions[METHODS] = {scalar, avx2, avx512f};
static const char *const names[METHODS] = {"scalar", "AVX2", "AVX-512F"};

static int compare(const struct batch *b, size_t method, size_t start, size_t n)
{
    for (size_t j = start; j < start + n; ++j) {
        if (b->out[j] != b->expected[j]) {
            fprintf(stderr, "mismatch %s row %zu length %zu, expected %u got %u\n",
                    names[method], j, n, b->expected[j], b->out[j]);
            return 1;
        }
    }
    return 0;
}

static int verify(const struct batch *b)
{
    const int32_t *input[FIELDS];
    /* End each suffix at the allocation boundary to expose wide tail loads. */
    size_t last = b->n < 96 ? b->n : 96;
    for (size_t k = 0; k <= last + 1; ++k) {
        size_t n = k == 0 ? b->n : k - 1;
        size_t start = b->n - n;
        for (size_t i = 0; i < FIELDS; ++i)
            input[i] = b->column[i] + start;
        for (size_t m = 0; m < METHODS; ++m) {
            uint32_t *out = b->out + start;
            memset(out, 0xff, n * sizeof *out);
            if (start)
                out[-1] = UINT32_MAX;
            functions[m](input, out, n);
            if (start && out[-1] != UINT32_MAX) {
                fprintf(stderr, "mismatch %s wrote before row %zu\n", names[m], start);
                return 1;
            }
            if (compare(b, m, start, n))
                return 1;
        }
    }
    printf("%zu rows + %zu suffixes, scalar / AVX2 / AVX-512F, 0 differing bits\n",
           b->n, last + 1);
    return 0;
}

static double median(double values[TRIALS])
{
    for (size_t i = 1; i < TRIALS; ++i) {
        double x = values[i];
        size_t j = i;
        while (j && values[j - 1] > x) {
            values[j] = values[j - 1];
            --j;
        }
        values[j] = x;
    }
    return values[TRIALS / 2];
}

static int benchmark(const struct batch *b, size_t n)
{
    double samples[METHODS][TRIALS];
    const int32_t *input[FIELDS];
    /* Kernels live in another translation unit. No LTO or clocked I/O. */
    size_t repetitions = (8388608u + n - 1) / n;
    printf("CPU time, %zu rows x %zu calls, ns/row\n", n, repetitions);
    for (size_t t = 0; t < TRIALS; ++t) {
        size_t start = (b->n - n) * t / (TRIALS - 1);
        for (size_t i = 0; i < FIELDS; ++i)
            input[i] = b->column[i] + start;
        for (size_t j = 0; j < METHODS; ++j) {
            size_t m = (j + t) % METHODS;
            kernel *run = functions[m];
            run(input, b->out + start, n);
            clock_t before = clock();
            for (size_t r = 0; r < repetitions; ++r)
                run(input, b->out + start, n);
            clock_t after = clock();
            if (before == (clock_t)-1 || after == (clock_t)-1 || after <= before) {
                fputs("CPU clock unavailable\n", stderr);
                return 1;
            }
            if (compare(b, m, start, n))
                return 1;
            samples[m][t] = 1e9 * (double)(after - before) /
                             ((double)CLOCKS_PER_SEC * repetitions * n);
        }
        printf("trial %zu   %.4f  %.4f  %.4f\n", t + 1,
               samples[0][t], samples[1][t], samples[2][t]);
    }
    double s = median(samples[0]), a = median(samples[1]), f = median(samples[2]);
    printf("median scalar %.4f  AVX2 %.4f (%.2fx)  AVX-512F %.4f (%.2fx)\n",
           s, a, s / a, f, s / f);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc < 2 || argc > 3 || (argc == 3 && strcmp(argv[2], "--bench"))) {
        fputs("usage: verify batch.bin [--bench]\n", stderr);
        return 2;
    }
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fputs("AVX2 and AVX-512F required\n", stderr);
        return 3;
    }
    FILE *f = fopen(argv[1], "rb");
    if (!f) {
        fputs("invalid: cannot open table\n", stderr);
        return 2;
    }
    struct batch b = {0};
    const char *error = read_batch(f, &b);
    if (fclose(f))
        error = "file close";
    int status = 2;
    if (error) {
        fprintf(stderr, "invalid: %s\n", error);
    } else {
        status = verify(&b);
        if (!status && argc == 3) {
            status = benchmark(&b, b.n);
            if (!status && b.n > 384)
                status = benchmark(&b, 384);
        }
    }
    release(&b);
    return status;
}
