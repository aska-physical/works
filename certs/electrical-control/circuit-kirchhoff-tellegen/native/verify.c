#include "engine.h"

#include <ctype.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static Batch batches[MAX_BATCHES];
static int64_t work[(2*MAX_N + MAX_M + 2) * MAX_LANES];

static void release_batches(void)
{
    for (size_t j = 0; j < MAX_BATCHES; ++j)
        free(batches[j].u);
}

static void fail(const char *why)
{
    fprintf(stderr, "native: %s\n", why);
    exit(EXIT_FAILURE);
}

static int nonspace(FILE *f)
{
    int c;
    do {
        c = fgetc(f);
    } while (isspace(c));
    return c;
}

/* Check each digit before accumulation. Even expected outputs lie strictly
 * above INT64_MIN, so no token ever needs a magnitude above INT64_MAX. */
static int64_t number(FILE *f, int64_t lo, int64_t hi)
{
    int c = nonspace(f);
    bool negative = c == '-';
    if (negative || c == '+')
        c = fgetc(f);
    if (!isdigit(c))
        fail("missing or malformed integer");
    int64_t x = 0;
    do {
        int digit = c - '0';
        if (x > (INT64_MAX - digit) / 10)
            fail("integer overflow");
        x = 10*x + digit;
        c = fgetc(f);
    } while (isdigit(c));
    if (c != EOF && !isspace(c))
        fail("invalid integer delimiter");
    if (negative)
        x = -x;
    if (x < lo || x > hi)
        fail("integer out of range");
    return x;
}

static size_t output_size(const Batch *b)
{
    return (2*b->n + b->m + 2) * b->lanes;
}

static Result view(const Batch *b, int64_t *p)
{
    const size_t nodes = b->n * b->lanes, edges = b->m * b->lanes;
    return (Result){p, p + nodes, p + nodes + edges,
                    p + nodes + edges + b->lanes,
                    p + nodes + edges + 2*b->lanes};
}

static void read_batch(FILE *f, Batch *b)
{
    const size_t n = b->n = (size_t)number(f, 2, MAX_N);
    const size_t m = b->m = (size_t)number(f, 1, MAX_M);
    const size_t w = b->lanes = (size_t)number(f, 1, MAX_LANES);
    for (size_t e = 0; e < m; ++e) {
        b->tail[e] = (size_t)number(f, 0, (int64_t)n - 1);
        b->head[e] = (size_t)number(f, 0, (int64_t)n - 1);
        if (b->tail[e] == b->head[e])
            fail("self-loop");
    }

    const size_t words = (2*n + 3*m)*w + output_size(b);
    b->u = malloc(words * sizeof *b->u);
    if (!b->u)
        fail("allocation failed");
    b->i = b->u + n*w;
    b->g = b->i + m*w;
    b->r = b->g + m*w;
    b->injection = b->r + m*w;
    b->oracle = b->injection + n*w;

    /* Read one independent network at a time, transpose for SIMD. */
    for (size_t k = 0; k < w; ++k) {
        for (size_t a = 0; a < n; ++a)
            b->u[a*w + k] = number(f, -MAX_STATE, MAX_STATE);
        for (size_t e = 0; e < m; ++e)
            b->i[e*w + k] = number(f, -MAX_STATE, MAX_STATE);
        for (size_t e = 0; e < m; ++e)
            b->g[e*w + k] = number(f, 1, MAX_WEIGHT);
        for (size_t e = 0; e < m; ++e)
            b->r[e*w + k] = number(f, 1, MAX_WEIGHT);
        for (size_t a = 0; a < n; ++a)
            b->injection[a*w + k] = number(f, -MAX_INJECTION, MAX_INJECTION);
        for (size_t p = k; p < output_size(b); p += w)
            b->oracle[p] = number(f, -INT64_MAX, INT64_MAX);
    }
}

static bool matches(const Batch *b)
{
    return memcmp(b->oracle, work, output_size(b) * sizeof *work) == 0;
}

static void check(const Batch *b, Engine engine, size_t batch_id)
{
    /* No unassigned slot may inherit a correct result from a prior run. */
    for (size_t j = 0; j < output_size(b); ++j)
        work[j] = ~b->oracle[j];
    engine.run(b, view(b, work));
    if (!matches(b)) {
        size_t j = 0;
        while (work[j] == b->oracle[j])
            ++j;
        fprintf(stderr, "native: %s batch=%zu lane=%zu row=%zu "
                "got=%" PRId64 " expected=%" PRId64 "\n",
                engine.name, batch_id, j % b->lanes, j / b->lanes,
                work[j], b->oracle[j]);
        exit(EXIT_FAILURE);
    }
}

static void perturb(const Batch *b, Engine engine, int64_t *input, int64_t upper)
{
    const int64_t original = *input;
    *input += (original == upper ? -1 : 1);
    engine.run(b, view(b, work));
    *input = original;
    if (matches(b))
        fail("input mutation escaped detection");
}

static size_t mutations(Batch *b, Engine engine)
{
    Result out = view(b, work);
    const size_t last = b->lanes - 1;
    int64_t *fields[] = {out.divergence, out.drop, out.tellegen, out.power, out.residual};
    size_t count = 0;
    for (size_t j = 0; j < sizeof fields / sizeof *fields; ++j) {
        fields[j][last] ^= INT64_C(1) << (j * 13);
        if (matches(b))
            fail("output mutation escaped detection");
        fields[j][last] ^= INT64_C(1) << (j * 13);
        ++count;
    }
    perturb(b, engine, b->u + b->tail[0]*b->lanes, MAX_STATE);
    perturb(b, engine, b->i, MAX_STATE);
    perturb(b, engine, b->injection + last, MAX_INJECTION);
    count += 3;
    /* Changing a weight multiplying zero has no observable effect. */
    const Result reference = view(b, b->oracle);
    for (size_t j = 0; j < b->m*b->lanes; ++j) {
        if (reference.drop[j] != 0) {
            perturb(b, engine, b->g + j, MAX_WEIGHT);
            ++count;
            break;
        }
    }
    for (size_t j = 0; j < b->m*b->lanes; ++j) {
        if (b->i[j] != 0) {
            perturb(b, engine, b->r + j, MAX_WEIGHT);
            ++count;
            break;
        }
    }
    return count;
}

/* CPU time for the five fused evaluations, excluding file I/O, checks and
 * mutations. Each call is through a runtime-selected function pointer and
 * feeds a volatile sink. The same batches are replayed in every trial. */
static volatile int64_t sink;

static double measure(Engine engine, size_t count, size_t repeats)
{
    const clock_t begin = clock();
    for (size_t rep = 0; rep < repeats; ++rep) {
        for (size_t j = 0; j < count; ++j) {
            const Batch *b = &batches[j];
            Result out = view(b, work);
            engine.run(b, out);
            sink = out.power[rep % b->lanes];
        }
    }
    const clock_t end = clock();
    if (begin == (clock_t)-1 || end == (clock_t)-1 || end < begin)
        fail("clock unavailable");
    return (double)(end - begin) / CLOCKS_PER_SEC;
}

static int compare(const void *a, const void *b)
{
    const double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void benchmark(const Engine *engines, size_t paths, size_t count, size_t edges)
{
    enum { TRIALS = 7 };
    size_t repeats[ENGINE_COUNT];
    double ns[ENGINE_COUNT][TRIALS];
    for (size_t j = 0; j < paths; ++j) {
        repeats[j] = 1;
        while (measure(engines[j], count, repeats[j]) < 0.01) {
            if (repeats[j] > SIZE_MAX / 2)
                fail("clock resolution insufficient");
            repeats[j] *= 2;
        }
    }
    for (size_t trial = 0; trial < TRIALS; ++trial) {
        for (size_t index = 0; index < paths; ++index) {
            const size_t j = (trial + index) % paths;
            const double seconds = measure(engines[j], count, repeats[j]);
            if (seconds <= 0)
                fail("nonpositive elapsed time");
            ns[j][trial] = seconds * 1e9 / (double)repeats[j] / (double)edges;
        }
    }
    for (size_t j = 0; j < paths; ++j) {
        qsort(ns[j], TRIALS, sizeof(double), compare);
        const double median = ns[j][TRIALS / 2];
        printf("bench fused %s trials=%d repeats=%zu median=%.3f ns/edge "
               "speedup=%.3fx\n", engines[j].name, TRIALS, repeats[j],
               median, ns[0][TRIALS / 2] / median);
    }
}

int main(int argc, char **argv)
{
    if (argc < 2 || argc > 3 || (argc == 3 && strcmp(argv[2], "--bench") != 0))
        fail("usage: verify FILE [--bench]");
    if (atexit(release_batches) != 0)
        fail("cannot register cleanup");
    FILE *f = fopen(argv[1], "rb");
    if (!f)
        fail("cannot open input");
    const size_t count = (size_t)number(f, 1, MAX_BATCHES);
    size_t networks = 0, edges = 0, outputs = 0;
    for (size_t j = 0; j < count; ++j) {
        Batch *b = &batches[j];
        read_batch(f, b);
        networks += b->lanes;
        edges += b->m * b->lanes;
        outputs += output_size(b);
    }
    if (nonspace(f) != EOF || ferror(f) || fclose(f) != 0)
        fail("trailing data or read error");

    Engine engines[ENGINE_COUNT];
    const size_t paths = dispatch(engines);
    printf("native batches=%zu networks=%zu edges=%zu outputs/path=%zu dispatch=%s\n",
           count, networks, edges, outputs, engines[paths - 1].name);
    for (size_t j = 0; j < paths; ++j) {
        size_t killed = 0;
        for (size_t k = 0; k < count; ++k) {
            check(&batches[k], engines[j], k);
            killed += mutations(&batches[k], engines[j]);
        }
        printf("native %s differing_bits=0 mutations_rejected=%zu PASS\n",
               engines[j].name, killed);
    }
    if (argc == 3)
        benchmark(engines, paths, count, edges);
    return EXIT_SUCCESS;
}
