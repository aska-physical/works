/* Verification and CPU timing for the three integer kernels. */
#include "kernels.h"

#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { ROWS = 25228, WIDTH_MAX = 16, TRIALS = 7, SWEEPS = 1024 };

typedef void (*Kernel)(const Map *, Results *, size_t);
typedef struct {
    const char *name;
    Kernel run;
    void (*inject)(const Map *, Results *, size_t, enum fault);
} Engine;

static const Engine engines[] = {
    {"scalar", scalar, test_scalar},
    {"AVX2", avx2, test_avx2},
    {"AVX-512F", avx512f, test_avx512f}
};
enum { PATHS = sizeof engines / sizeof engines[0] };

static _Noreturn void fail(const char *reason)
{
    fprintf(stderr, "%s\n", reason);
    exit(EXIT_FAILURE);
}

static void check_cancellation(void)
{
    /* A finer grid than the SIMD map. The two work terms need 64 bits
       before they cancel, even though the residual fits in 16 bits. */
    const int64_t s = 512, x = 1230, y = 1643, a = 443, b = 443;
    const int64_t turbine = a * b * y * (x - s);
    const int64_t compressor = x * s * s * (x - s);
    const int64_t net = turbine - compressor;
    const int64_t denominator = a * x * s * s;
    if (net != -9334 || denominator != INT64_C(142839644160))
        fail("incorrect integer balance for the binary32 witness");
    printf("Cancellation witness: exact work %" PRId64 "/%" PRId64 "\n", net, denominator);
}

static int32_t *column(void)
{
    int32_t *p = calloc(ROWS, sizeof *p);
    if (!p)
        fail("could not allocate map column");
    return p;
}

static int parse_row(char *p, int32_t row[INPUTS + OUTPUTS])
{
    for (int k = 0; k < INPUTS + OUTPUTS; ++k) {
        char *end;
        if (*p != '-' && (*p < '0' || *p > '9'))
            return 0;
        errno = 0;
        const long value = strtol(p, &end, 10);
        const char separator = k + 1 == INPUTS + OUTPUTS ? '\n' : ' ';
        if (errno || end == p || value < INT32_MIN || value > INT32_MAX || *end != separator)
            return 0;
        row[k] = (int32_t)value;
        p = end + 1;
    }
    return *p == '\0' && in_domain(row[X], row[Y], row[A], row[B]);
}

static void read_map(Map *m, Results *oracle)
{
    FILE *file = fopen("data/maps.txt", "rb");
    if (!file)
        fail("cannot open data/maps.txt");
    for (size_t i = 0; i < ROWS; ++i) {
        char line[256];
        int32_t row[INPUTS + OUTPUTS];
        if (!fgets(line, sizeof line, file) || !parse_row(line, row)) {
            fprintf(stderr, "invalid or missing row %zu\n", i + 1);
            exit(EXIT_FAILURE);
        }
        for (int k = 0; k < INPUTS; ++k)
            m->col[k][i] = row[k];
        for (int k = 0; k < OUTPUTS; ++k)
            oracle->col[k][i] = row[INPUTS + k];
    }
    if (fgetc(file) != EOF || ferror(file) || fclose(file))
        fail("unexpected data or error after the last map row");
}

/* Count individual bits across all eight signed words, including both
   representations of the common work and efficiency numerator. */
static uint64_t different_bits(const Results *left, const Results *right, size_t n)
{
    uint64_t bits = 0;
    for (int k = 0; k < OUTPUTS; ++k)
        for (size_t i = 0; i < n; ++i) {
            const uint32_t delta = (uint32_t)left->col[k][i] ^ (uint32_t)right->col[k][i];
            bits += (unsigned)__builtin_popcount(delta);
        }
    return bits;
}

static void compare(const char *a, const Results *left, const char *b, const Results *right)
{
    const uint64_t bits = different_bits(left, right, ROWS);
    printf("%s / %s: %" PRIu64 " differing bits\n", a, b, bits);
    if (bits)
        fail("map comparison failed");
}

static void check_tails(const Engine *engine, const Map *m, const Results *oracle, Results *out)
{
    /* Include empty, scalar-only, complete vector and mixed lengths.
       Leave a whole vector of sentinel values after each valid prefix. */
    for (size_t n = 0; n < 2 * WIDTH_MAX; ++n) {
        for (int k = 0; k < OUTPUTS; ++k)
            for (size_t i = 0; i < n + WIDTH_MAX; ++i)
                out->col[k][i] = INT32_MIN;
        engine->run(m, out, n);
        if (different_bits(oracle, out, n))
            fail("incorrect tail");
        for (int k = 0; k < OUTPUTS; ++k)
            for (size_t i = n; i < n + WIDTH_MAX; ++i)
                if (out->col[k][i] != INT32_MIN)
                    fail("write beyond tail");
    }
}

static void check_faults(const Engine *engine, const Map *m, const Results *oracle, Results *out)
{
    /* Exclude the scalar remainder so each vector fault must be detected
       from full SIMD blocks. Test the sound control with this same entry. */
    const size_t n = ROWS - ROWS % WIDTH_MAX;
    engine->inject(m, out, n, SOUND);
    if (different_bits(oracle, out, n))
        fail("fault-free control failed");
    for (int f = SOUND + 1; f < FAULT_LIMIT; ++f) {
        /* A mismatch must come from this fault, never a previous run. */
        for (int k = 0; k < OUTPUTS; ++k)
            memcpy(out->col[k], oracle->col[k], n * sizeof(int32_t));
        engine->inject(m, out, n, (enum fault)f);
        if (!different_bits(oracle, out, n)) {
            fprintf(stderr, "%s mutation %d survived\n", engine->name, f);
            exit(EXIT_FAILURE);
        }
    }
}

/* A reproducible word checksum outside the timing interval. */
static uint64_t checksum(const Results *r)
{
    uint64_t h = UINT64_C(14695981039346656037);
    for (int k = 0; k < OUTPUTS; ++k)
        for (size_t i = 0; i < ROWS; ++i) {
            h ^= (uint32_t)r->col[k][i];
            h *= UINT64_C(1099511628211);
        }
    return h;
}

static uint64_t median(uint64_t t[TRIALS])
{
    for (int i = 1; i < TRIALS; ++i) {
        const uint64_t value = t[i];
        int j = i;
        while (j > 0 && t[j - 1] > value) {
            t[j] = t[j - 1];
            --j;
        }
        t[j] = value;
    }
    return t[TRIALS / 2];
}

static void benchmark(const Map *m, const Results *oracle, Results *out)
{
    uint64_t ticks[PATHS][TRIALS];
    const uint64_t expected = checksum(oracle);
    for (int trial = 0; trial < TRIALS; ++trial)
        for (int step = 0; step < PATHS; ++step) {
            const int p = (step + trial) % PATHS;
            /* Force every sweep through an observable function pointer.
               Warm up the same output columns for every timed run. */
            Kernel volatile run = engines[p].run;
            run(m, out, ROWS);
            const clock_t start = clock();
            for (int j = 0; j < SWEEPS; ++j)
                run(m, out, ROWS);
            const clock_t stop = clock();
            if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start)
                fail("CPU timer unavailable or insufficient resolution");
            ticks[p][trial] = (uint64_t)(stop - start);
            if (checksum(out) != expected)
                fail("timed result changed");
        }
    printf("CPU medians over %d trials of %d sweeps, checksum %016" PRIx64 "\n",
           TRIALS, SWEEPS, expected);
    const uint64_t baseline = median(ticks[0]);
    for (int p = 0; p < PATHS; ++p) {
        const uint64_t elapsed = median(ticks[p]);
        const uint64_t us = elapsed * UINT64_C(1000000) / CLOCKS_PER_SEC;
        const uint64_t ratio = (100 * baseline + elapsed / 2) / elapsed;
        printf("%s: %" PRIu64 " us, %" PRIu64 ".%02" PRIu64 "x scalar\n",
               engines[p].name, us, ratio / 100, ratio % 100);
    }
}

int main(int argc, char **argv)
{
    if (argc != 1 && (argc != 2 || strcmp(argv[1], "--bench") != 0))
        fail("expected no arguments or --bench");
    if (!__builtin_cpu_supports("avx2") || !__builtin_cpu_supports("avx512f"))
        fail("full verification requires AVX2 and AVX-512F");

    check_cancellation();
    Map map;
    Results oracle, actual[PATHS], scratch;
    for (int k = 0; k < INPUTS; ++k)
        map.col[k] = column();
    for (int k = 0; k < OUTPUTS; ++k) {
        oracle.col[k] = column();
        scratch.col[k] = column();
        for (int p = 0; p < PATHS; ++p)
            actual[p].col[k] = column();
    }
    read_map(&map, &oracle);
    printf("Native verification of %d rows and %d output fields\n", ROWS, OUTPUTS);
    for (int p = 0; p < PATHS; ++p) {
        const Engine *engine = &engines[p];
        engine->run(&map, &actual[p], ROWS);
        compare(engine->name, &actual[p], "oracle", &oracle);
        for (int q = 0; q < p; ++q)
            compare(engine->name, &actual[p], engines[q].name, &actual[q]);
        check_tails(engine, &map, &oracle, &scratch);
        check_faults(engine, &map, &oracle, &scratch);
    }
    const int mutations = PATHS * (FAULT_LIMIT - 1);
    printf("All tail lengths passed, native mutations killed %d/%d\n", mutations, mutations);
    if (argc == 2)
        benchmark(&map, &oracle, &scratch);

    for (int k = 0; k < INPUTS; ++k)
        free(map.col[k]);
    for (int k = 0; k < OUTPUTS; ++k) {
        free(oracle.col[k]);
        free(scratch.col[k]);
        for (int p = 0; p < PATHS; ++p)
            free(actual[p].col[k]);
    }
    return EXIT_SUCCESS;
}
