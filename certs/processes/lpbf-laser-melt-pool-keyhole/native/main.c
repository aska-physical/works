/* Batch file reader, differential tests and single-threaded timing. */
#include "kernels.h"

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* The target instruction sets require x86, which is little-endian. */
typedef struct {
    size_t n;
    uint32_t *column[NCOL + 1]; /* the final column holds the expected masks */
} Table;

typedef void (*Kernel)(const Batch *, uint32_t *, size_t);
enum { METHODS = 3, GUARD = 16, TRIALS = 7 };
static const Kernel methods[METHODS] = {scalar, avx2, avx512};
static const char *const names[METHODS] = {"scalar", "AVX2", "AVX-512F"};

static int valid(size_t column, uint32_t value)
{
    static const uint32_t upper[NCOL] = {
        50, 10, 10, 80, 30, 10, 30, 200, 200, 200, 200, 1000, 3000
    };
    if (column == NCOL) {
        uint32_t decision = value & 15u;
        return value < 64 && decision >= 1 && decision <= 8;
    }
    uint32_t lower = column == TM ? 301u : (column == K ? 11u : 1u);
    return value >= lower && value <= upper[column];
}

static int read_table(FILE *file, Table *table)
{
    char magic[8];
    uint32_t n;
    if (fread(magic, 1, sizeof magic, file) != sizeof magic ||
        memcmp(magic, "LPBFv001", sizeof magic) != 0 ||
        fread(&n, sizeof n, 1, file) != 1 || n == 0 || n > 1048576)
        return 0;
    table->n = n;
    for (size_t c = 0; c <= NCOL; ++c) {
        /* Separate allocations put each column's end against a red zone
           under address sanitisation, including every suffix tested below. */
        uint32_t *x = table->column[c] = malloc(n * sizeof *x);
        if (!x || fread(x, sizeof *x, n, file) != n)
            return 0;
        for (size_t i = 0; i < n; ++i)
            if (!valid(c, x[i]))
                return 0;
    }
    return fgetc(file) == EOF && !ferror(file);
}

static Batch slice(const Table *table, size_t first)
{
    Batch batch;
    for (size_t c = 0; c < NCOL; ++c)
        batch.x[c] = table->column[c] + first;
    return batch;
}

static int verify_suffix(const Table *table, uint32_t *storage, size_t n)
{
    size_t first = table->n - n;
    Batch batch = slice(table, first);
    uint32_t *out = storage + GUARD + first;
    for (size_t k = 0; k < METHODS; ++k) {
        memset(out - GUARD, 0xff, (n + 2 * GUARD) * sizeof *out);
        methods[k](&batch, out, n);
        for (size_t j = 0; j < GUARD; ++j) {
            if ((out - GUARD)[j] != UINT32_MAX || out[n + j] != UINT32_MAX) {
                fprintf(stderr, "%s guard mismatch at length %zu\n", names[k], n);
                return 0;
            }
        }
        size_t bits = 0;
        for (size_t j = 0; j < n; ++j) {
            uint32_t expected = table->column[NCOL][first + j];
            uint32_t diff = expected ^ out[j];
            if (diff && !bits)
                fprintf(stderr, "%s mismatch at row %zu of suffix %zu"
                        " (expected %" PRIu32 ", got %" PRIu32 ")\n",
                        names[k], first + j, n, expected, out[j]);
            for (; diff; diff &= diff - 1)
                ++bits;
        }
        if (bits) {
            fprintf(stderr, "%zu differing bits\n", bits);
            return 0;
        }
    }
    return 1;
}

static int verify(const Table *table, uint32_t *storage)
{
    if (!verify_suffix(table, storage, table->n))
        return 0;
    /* Vary the starting alignment and exercise every residue mod 8 and 16,
       both on short inputs and after many complete vectors. */
    size_t tails = 0;
    for (size_t n = 0; n < table->n && n < 64; ++n) {
        if (!verify_suffix(table, storage, n))
            return 0;
        ++tails;
    }
    for (size_t n = table->n - 1; n >= 64 && table->n - n <= 16; --n) {
        if (!verify_suffix(table, storage, n))
            return 0;
        ++tails;
    }
    printf("scalar, AVX2, AVX-512F vs oracle: %zu rows, %zu extra tail lengths,"
           " 0 differing bits\n", table->n, tails);
    return 1;
}

static volatile uint32_t sink;

static int benchmark(const Table *table, uint32_t *out)
{
    enum { BLOCK = 512 };
    size_t passes = 1 + ((1u << 24) - 1) / table->n;
    double times[METHODS][TRIALS], median[METHODS];
    for (size_t trial = 0; trial < TRIALS; ++trial) {
        for (size_t j = 0; j < METHODS; ++j) {
            size_t k = (trial + j) % METHODS;
            clock_t start = clock();
            /* Repeat each block in cache, using the entire file per trial.
               Sample each call and check all final masks outside the timer. */
            for (size_t first = 0; first < table->n; first += BLOCK) {
                Batch batch = slice(table, first);
                size_t n = table->n - first;
                if (n > BLOCK)
                    n = BLOCK;
                for (size_t i = 0; i < passes; ++i) {
                    methods[k](&batch, out + first, n);
                    sink ^= out[first + i % n];
                }
            }
            clock_t stop = clock();
            if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start) {
                fputs("CPU clock unavailable\n", stderr);
                return 0;
            }
            if (memcmp(out, table->column[NCOL], table->n * sizeof *out)) {
                fprintf(stderr, "%s benchmark mismatch\n", names[k]);
                return 0;
            }
            times[k][trial] = 1e9 * (stop - start) / CLOCKS_PER_SEC / passes / table->n;
        }
    }
    printf("Process CPU ns/row, %d-row blocks, %zu passes, %d trials\n",
           BLOCK, passes, TRIALS);
    for (size_t k = 0; k < METHODS; ++k) {
        printf("%-8s", names[k]);
        for (size_t i = 0; i < TRIALS; ++i) {
            double t = times[k][i];
            printf(" %.3f", t);
            size_t j = i;
            while (j && times[k][j - 1] > t) {
                times[k][j] = times[k][j - 1];
                --j;
            }
            times[k][j] = t;
        }
        median[k] = times[k][TRIALS / 2];
        printf("  median %.3f  speedup %.2fx\n", median[k], median[0] / median[k]);
    }
    return 1;
}

int main(int argc, char **argv)
{
    if (argc != 2 && !(argc == 3 && !strcmp(argv[2], "bench"))) {
        fputs("invalid arguments, expected TABLE [bench]\n", stderr);
        return 2;
    }
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fputs("AVX2 and AVX-512F required\n", stderr);
        return 2;
    }
    Table table = {0};
    FILE *file = fopen(argv[1], "rb");
    int loaded = file && read_table(file, &table);
    if (file && fclose(file))
        loaded = 0;
    int status = 2;
    if (!loaded) {
        fputs("invalid table\n", stderr);
    } else {
        uint32_t *storage = malloc((table.n + 2 * GUARD) * sizeof *storage);
        if (!storage)
            fputs("allocation failed\n", stderr);
        else
            status = verify(&table, storage) &&
                     (argc == 2 || benchmark(&table, storage + GUARD)) ? 0 : 1;
        free(storage);
    }
    for (size_t c = 0; c <= NCOL; ++c)
        free(table.column[c]);
    return status;
}
