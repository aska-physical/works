/* Exact comparison and single-threaded process CPU-time measurements. */
#include "dma.h"

#include <ctype.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef void (*kernel)(size_t, const uint32_t *, uint32_t *);
static const kernel paths[] = {dma_scalar, dma_avx2, dma_avx512};
static const char *const names[] = {"scalar", "AVX2", "AVX-512F"};
enum { PATHS = 3, TRIALS = 7, REPEATS = 768 };

typedef struct {
    size_t n;
    uint32_t *inputs, *expected, *actual;
} batch;

static void fail(const char *message)
{
    fprintf(stderr, "%s\n", message);
    exit(EXIT_FAILURE);
}

static int nonspace(FILE *stream)
{
    int c;
    do {
        c = fgetc(stream);
    } while (c != EOF && isspace(c));
    return c;
}

static uint32_t read_word(FILE *stream)
{
    int c = nonspace(stream);
    if (c < '0' || c > '9') {
        fail("Missing or invalid unsigned word");
    }
    uint32_t value = 0;
    do {
        const uint32_t digit = (uint32_t)(c - '0');
        if (value > (UINT32_MAX - digit) / 10) {
            fail("Word out of range");
        }
        value = 10 * value + digit;
        c = fgetc(stream);
    } while (c >= '0' && c <= '9');
    if (c != EOF && !isspace(c)) {
        fail("Invalid word separator");
    }
    return value;
}

static batch load_sweep(const char *name)
{
    FILE *stream = fopen(name, "r");
    if (!stream) {
        fail("Cannot open sweep");
    }
    const size_t n = read_word(stream);
    const size_t bytes = (DMA_INPUTS + 2*DMA_OUTPUTS) * sizeof(uint32_t);
    if (n < 32 || n > SIZE_MAX / bytes) {
        fail("Invalid sweep size");
    }
    uint32_t *storage = calloc(n, bytes);
    if (!storage) {
        fail("Cannot allocate sweep");
    }
    batch data = {n, storage, storage + n*DMA_INPUTS,
                  storage + n*(DMA_INPUTS + DMA_OUTPUTS)};
    for (size_t i = 0; i < n; ++i) {
        uint32_t row[DMA_INPUTS];
        for (size_t j = 0; j < DMA_INPUTS; ++j) {
            row[j] = read_word(stream);
            data.inputs[j*n+i] = row[j];
        }
        if (!dma_valid(row)) {
            fprintf(stderr, "Invalid or unsafe lane %zu\n", i);
            exit(EXIT_FAILURE);
        }
        for (size_t j = 0; j < DMA_OUTPUTS; ++j) {
            data.expected[j*n+i] = read_word(stream);
        }
    }
    if (nonspace(stream) != EOF || ferror(stream) || fclose(stream)) {
        fail("Unexpected sweep trailer or read error");
    }
    return data;
}

static size_t differences(const uint32_t *actual, const uint32_t *expected, size_t words)
{
    size_t bits = 0;
    for (size_t j = 0; j < words; ++j) {
        uint32_t delta = actual[j] ^ expected[j];
        while (delta) {
            delta &= delta - 1;
            ++bits;
        }
    }
    return bits;
}

static void compare(size_t path, const batch *data)
{
    const size_t words = data->n * DMA_OUTPUTS;
    size_t bits = differences(data->actual, data->expected, words);
    if (bits) {
        size_t j = 0;
        while (data->actual[j] == data->expected[j]) {
            ++j;
        }
        fprintf(stderr, "DMA mismatch in %s, %zu differing bits, first at row %zu "
                "column %zu (%" PRIu32 " instead of %" PRIu32 ")\n",
                names[path], bits, j % data->n, j / data->n,
                data->actual[j], data->expected[j]);
        exit(EXIT_FAILURE);
    }
}

static void check_sizes(const batch *all)
{
    uint32_t in[32*DMA_INPUTS], expected[32*DMA_OUTPUTS], out[32*DMA_OUTPUTS];
    for (size_t n = 0; n < 32; ++n) {
        const batch prefix = {n, in, expected, out};
        for (size_t j = 0; j < DMA_INPUTS; ++j) {
            memcpy(in + j*n, all->inputs + j*all->n, n*sizeof(*in));
        }
        for (size_t j = 0; j < DMA_OUTPUTS; ++j) {
            memcpy(expected + j*n, all->expected + j*all->n, n*sizeof(*out));
        }
        for (size_t p = 0; p < PATHS; ++p) {
            memset(out, 0xff, sizeof(out));
            paths[p](n, in, out);
            compare(p, &prefix);
            for (size_t k = DMA_OUTPUTS*n; k < 32*DMA_OUTPUTS; ++k) {
                if (out[k] != UINT32_MAX) {
                    fail("Output overrun");
                }
            }
        }
    }
}

static void check_domain(void)
{
    /* Equilibrium, square root, branch triples and millistrain. */
    const uint32_t rejected[][DMA_INPUTS] = {
        {0,0,3,1,2, 0,0,1, 0,0,1, 1},
        {1,2,0,1,2, 0,0,1, 0,0,1, 1},
        {1,3,3,1,2, 0,0,1, 0,0,1, 1},
        {1,2,3,1,0, 0,0,1, 0,0,1, 1},
        {1,2,3,1,2, 0,1,1, 0,0,1, 1},
        {1,2,3,1,2, 0,0,1, 1,0,0, 1},
        {1,2,3,1,2, 1,0,1, 0,0,1, 1},
        {1,2,3,0,1, 0,0,1, 1,2,1, 1},
        {1,2,3,1,2, UINT32_MAX,0,1, 0,0,1, 1},
        {1,2,3,UINT32_MAX,UINT32_MAX, 0,0,1, 0,0,1, 1},
        {1,2,3,1,2, 1,32767,1, 1,4,1, 1},
        {1,2,3,1,32768, 0,0,1, 0,0,1, 1},
        {1,2,3,18919,1, 0,0,1, 0,0,1, 1},
        {1,2,3,1,2, 0,0,1, 0,0,1, UINT32_MAX}
    };
    for (size_t i = 0; i < sizeof(rejected)/sizeof(rejected[0]); ++i) {
        if (dma_valid(rejected[i])) {
            fail("Invalid input admitted");
        }
    }
}

static uint64_t median(uint64_t times[TRIALS])
{
    for (size_t i = 1; i < TRIALS; ++i) {
        const uint64_t x = times[i];
        size_t j = i;
        while (j && times[j-1] > x) {
            times[j] = times[j-1];
            --j;
        }
        times[j] = x;
    }
    return times[TRIALS/2];
}

static void benchmark(const batch *data)
{
    uint64_t ticks[PATHS][TRIALS];
    for (size_t i = 0; i < TRIALS; ++i) {
        for (size_t j = 0; j < PATHS; ++j) {
            const size_t p = (i + j) % PATHS;
            const clock_t start = clock();
            for (size_t k = 0; k < REPEATS; ++k) {
                paths[p](data->n, data->inputs, data->actual);
            }
            const clock_t finish = clock();
            if (start == (clock_t)-1 || finish == (clock_t)-1 || finish <= start) {
                fail("No process CPU timer");
            }
            ticks[p][i] = (uint64_t)finish - (uint64_t)start;
            compare(p, data);
        }
    }
    printf("%d trials of %zu rows per path, process CPU-time medians\n",
           TRIALS, data->n*REPEATS);
    const uint64_t baseline = median(ticks[0]);
    for (size_t p = 0; p < PATHS; ++p) {
        const uint64_t t = median(ticks[p]);
        const uint64_t us = (1000000*t + CLOCKS_PER_SEC/2) / CLOCKS_PER_SEC;
        const uint64_t factor = (1000*baseline + t/2) / t;
        printf("%s %" PRIu64 ".%03" PRIu64 " ms  %" PRIu64 ".%03" PRIu64 "x\n",
               names[p], us/1000, us%1000, factor/1000, factor%1000);
    }
}

int main(int argc, char **argv)
{
    if (argc != 3 || (strcmp(argv[1], "check") && strcmp(argv[1], "bench"))) {
        fail("Expected check or bench and a sweep file");
    }
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f")) {
        fail("The native checks require AVX2 and AVX-512F");
    }
    check_domain();
    const batch data = load_sweep(argv[2]);
    for (size_t p = 0; p < PATHS; ++p) {
        memset(data.actual, 0xff, data.n * DMA_OUTPUTS * sizeof(uint32_t));
        paths[p](data.n, data.inputs, data.actual);
        compare(p, &data);
    }
    check_sizes(&data);
    printf("Scalar, AVX2, AVX-512F vs rational oracle: %zu rows x %d outputs, "
           "0 differing bits. Lengths 0 to 31 passed.\n", data.n, DMA_OUTPUTS);
    if (!strcmp(argv[1], "bench")) {
        benchmark(&data);
    }
    free(data.inputs);
    return EXIT_SUCCESS;
}
