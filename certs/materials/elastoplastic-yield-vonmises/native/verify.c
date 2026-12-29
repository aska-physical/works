#define _POSIX_C_SOURCE 200809L

#include "stress.h"

#include <errno.h>
#include <inttypes.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { INPUTS = TENSORS * COMPONENTS + 1, SAMPLES = 9, REPEATS = 256 };

typedef struct {
    const char *name;
    Kernel run;
    double timings[SAMPLES];
} Engine;

static Batch data;
static Result expected, actual;

static int64_t *input(Batch *batch, int column, size_t i)
{
    if (column == INPUTS - 1)
        return &batch->yield[i];
    Tensor *t = &batch->stress[column / COMPONENTS];
    return &t->component[column % COMPONENTS][i];
}

static const char *spaces(const char *p)
{
    return p + strspn(p, " \t");
}

static int parse_row(const char *p, size_t i)
{
    for (int j = 0; j < INPUTS + FIELDS; ++j) {
        if (j && *p != ' ' && *p != '\t')
            return 0;
        p = spaces(p);
        if (!*p || !strchr("+-0123456789", *p))
            return 0;
        char *end;
        errno = 0;
        intmax_t x = strtoimax(p, &end, 10);
        if (errno || end == p || x < INT64_MIN || x > INT64_MAX)
            return 0;
        p = end;
        if (j < INPUTS) {
            int yield = j == INPUTS - 1;
            if (x < (yield ? 1 : -LIMIT) || x > (yield ? MAX_YIELD : LIMIT))
                return 0;
            *input(&data, j, i) = x;
        } else {
            expected.field[j - INPUTS][i] = x;
        }
    }
    return *spaces(p) == '\0';
}

/* Bound the record size, reject embedded NULs and require a terminator. */
static int read_row(size_t i)
{
    char line[1024];
    size_t n = 0;
    int ch;
    while ((ch = getchar()) != '\n') {
        if (ch == EOF || ch == 0 || n == sizeof(line) - 1)
            return 0;
        line[n++] = (char)ch;
    }
    if (n && line[n - 1] == '\r')
        --n;
    line[n] = '\0';
    return parse_row(line, i);
}

static size_t differing_bits(const Result *reference, size_t n)
{
    size_t bits = 0;
    for (int j = 0; j < FIELDS; ++j) {
        for (size_t i = 0; i < n; ++i) {
            uint64_t x = (uint64_t)actual.field[j][i];
            uint64_t y = (uint64_t)reference->field[j][i];
            bits += (size_t)__builtin_popcountll(x ^ y);
        }
    }
    return bits;
}

static int verify(Engine *e, size_t n)
{
    memset(&actual, 0x5a, sizeof(actual));
    e->run(&data, &actual, n);
    size_t bits = differing_bits(&expected, n);
    if (bits) {
        fprintf(stderr, "%s mismatch count=%zu differing_bits=%zu\n",
                e->name, n, bits);
        for (int j = 0; j < FIELDS; ++j) {
            for (size_t i = 0; i < n; ++i) {
                if (actual.field[j][i] != expected.field[j][i]) {
                    fprintf(stderr, "row=%zu field=%d got=%" PRId64
                            " expected=%" PRId64 "\n", i + 1, j + 1,
                            actual.field[j][i], expected.field[j][i]);
                    return 0;
                }
            }
        }
        return 0;
    }
    for (int j = 0; j < FIELDS; ++j) {
        for (size_t i = n; i < STRIDE; ++i) {
            if (actual.field[j][i] != INT64_C(0x5a5a5a5a5a5a5a5a)) {
                fprintf(stderr, "%s overwrote tail count=%zu\n", e->name, n);
                return 0;
            }
        }
    }
    return 1;
}

/* A one-unit change to any of these inputs must change at least one field:
   all shear components are nonzero, no diagonal of dev(B)=dev(C) is zero,
   and increasing Y from 3 to 4 crosses the Mises threshold sqrt(12). */
static int input_faults(Kernel run)
{
    static Batch probe;
    static Result answer;
    const int64_t row[INPUTS] = {1,2,3,1,1,1, 1,2,4,1,1,1, 1,2,4,1,1,1, 3};
    const int64_t fields[FIELDS] = {18,24,54,0,0,27,27,-5,1,-1};
    for (size_t i = 0; i < 8; ++i) {
        for (int j = 0; j < INPUTS; ++j)
            *input(&probe, j, i) = row[j];
        for (int j = 0; j < FIELDS; ++j)
            answer.field[j][i] = fields[j];
    }
    run(&probe, &actual, 8);
    if (differing_bits(&answer, 8))
        return 0;
    for (int j = 0; j < INPUTS; ++j) {
        int64_t *p = input(&probe, j, 0);
        ++*p;
        run(&probe, &actual, 8);
        --*p;
        if (!differing_bits(&answer, 8))
            return 0;
    }
    return INPUTS;
}

/* Flip individual result bits in a full vector and the final three rows. */
static int output_faults(void)
{
    int count = 0;
    for (int j = 0; j < FIELDS; ++j) {
        for (int k = 0; k < 11; ++k) {
            size_t i = (size_t)(k < 8 ? k : ROWS - 11 + k);
            int bit = count % 64;
            int64_t mask = bit == 63 ? INT64_MIN : INT64_C(1) << bit;
            actual.field[j][i] ^= mask;
            size_t bits = differing_bits(&expected, ROWS);
            actual.field[j][i] ^= mask;
            if (bits != 1)
                return 0;
            ++count;
        }
    }
    return count;
}

static int64_t now_ns(void)
{
    struct timespec stamp;
    if (clock_gettime(CLOCK_MONOTONIC, &stamp)) {
        perror("clock_gettime");
        exit(EXIT_FAILURE);
    }
    return stamp.tv_sec * INT64_C(1000000000) + stamp.tv_nsec;
}

static int compare_times(const void *u, const void *v)
{
    double a = *(const double *)u, b = *(const double *)v;
    return (a > b) - (a < b);
}

static int benchmark(Engine *engines, int count)
{
    /* Rotate the order to balance warmup and clock changes. Check the
       result of every timed group, outside the timed region. */
    for (int sample = 0; sample < SAMPLES; ++sample) {
        for (int j = 0; j < count; ++j) {
            Engine *e = &engines[(j + sample) % count];
            e->run(&data, &actual, ROWS);
            int64_t start = now_ns();
            for (int r = 0; r < REPEATS; ++r) {
                e->run(&data, &actual, ROWS);
                atomic_signal_fence(memory_order_seq_cst);
            }
            int64_t elapsed = now_ns() - start;
            if (elapsed <= 0 || differing_bits(&expected, ROWS))
                return 0;
            e->timings[sample] = (double)elapsed / (REPEATS * ROWS);
        }
    }
    printf("benchmark samples=%d batches=%d rows=%d\n", SAMPLES, REPEATS, ROWS);
    for (int j = 0; j < count; ++j) {
        Engine *e = &engines[j];
        qsort(e->timings, SAMPLES, sizeof(double), compare_times);
        double median = e->timings[SAMPLES / 2];
        printf("%s median_ns_per_row=%.3f speedup=%.3fx\n", e->name, median,
               engines[0].timings[SAMPLES / 2] / median);
    }
    return 1;
}

int main(int argc, char **argv)
{
    if (argc > 2 || (argc == 2 && strcmp(argv[1], "--bench"))) {
        fprintf(stderr, "usage: %s [--bench] < rows\n", argv[0]);
        return EXIT_FAILURE;
    }
    for (size_t i = 0; i < ROWS; ++i) {
        if (!read_row(i)) {
            fprintf(stderr, "invalid input row %zu\n", i + 1);
            return EXIT_FAILURE;
        }
    }
    if (getchar() != EOF || ferror(stdin)) {
        fputs("invalid input after last row\n", stderr);
        return EXIT_FAILURE;
    }

    Engine engines[3] = {{"scalar", scalar, {0}}};
    int count = 1;
    __builtin_cpu_init();
    if (__builtin_cpu_supports("avx2"))
        engines[count++] = (Engine){"avx2", avx2, {0}};
    if (__builtin_cpu_supports("avx512f"))
        engines[count++] = (Engine){"avx512f", avx512f, {0}};

    /* Dispatch to the widest supported kernel first, then cross-check all
       narrower kernels against the same independent integer answers. */
    printf("native dispatch=%s rows=%d fields=%d\n",
           engines[count - 1].name, ROWS, FIELDS);
    for (int j = count - 1; j >= 0; --j) {
        Engine *e = &engines[j];
        int inputs = input_faults(e->run);
        for (size_t n = ROWS - 7; n <= ROWS; ++n) {
            if (!verify(e, n))
                return EXIT_FAILURE;
        }
        int outputs = output_faults();
        if (!inputs || !outputs) {
            fprintf(stderr, "%s failed fault tests\n", e->name);
            return EXIT_FAILURE;
        }
        printf("%s differing_bits=0 prefixes=8 input_faults=%d output_faults=%d\n",
               e->name, inputs, outputs);
    }
    if (argc == 2 && !benchmark(engines, count)) {
        fputs("benchmark validation failed\n", stderr);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
