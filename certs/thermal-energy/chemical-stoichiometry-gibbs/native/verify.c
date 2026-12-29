#include "engine.h"

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static const char tags[] = "LRMJ";
static Backend available[3];
static size_t count;
static Batch queues[KINDS];
static Result expected, observed;
static size_t checked[KINDS], nonzero, mutations;

static void require(bool ok, const char *message)
{
    if (!ok) {
        fprintf(stderr, "native: %s\n", message);
        exit(EXIT_FAILURE);
    }
}

static bool identical(const Result *a, const Result *b)
{
    return memcmp(a->residual, b->residual, sizeof a->residual) == 0 &&
           memcmp(a->sign, b->sign, sizeof a->sign) == 0 &&
           memcmp(a->forward, b->forward, sizeof a->forward) == 0 &&
           memcmp(a->backward, b->backward, sizeof a->backward) == 0;
}

/* The selected backend runs first. Repeat with every available fallback.
   Compare inactive lanes too, so a write past the last row fails. */
static bool verify(Kind kind, const Batch *b)
{
    bool narrow;
    memset(&expected, 0x5a, sizeof expected);
    if (!preflight(kind, b, &expected, &narrow))
        return false;
    for (size_t k = count; k-- > 0;) {
        memset(&observed, 0x5a, sizeof observed);
        available[k].run(kind, b, &observed, narrow);
        require(identical(&expected, &observed), available[k].name);
    }
    checked[kind] += b->n;
    for (size_t i = 0; i < b->n; ++i)
        nonzero += b->claim[i] != 0;
    return true;
}

/* A deliberately unbalanced row has a known signed discrepancy e.
   The reaction formulas below give the expected discrepancies. */
static void generate(Kind kind, Batch *b, size_t n, bool wide)
{
    /* Even the narrow batches exercise products beyond 32 bits. */
    const int shift = kind == ACTION ? 10 : kind == RIGHT ? 25 : 22;
    const int64_t scale = wide ? (INT64_C(1) << 34) + 17 : (INT64_C(1) << shift);
    b->n = n;
    for (size_t i = 0; i < n; ++i) {
        const int64_t t = (int64_t)i;
        const int64_t e = t % 3 - 1;
        if (kind == ACTION) {
            /* 2X + Y <-> 3Z. Cross-multiply the two monomials. */
            const int64_t x = 2 + t % 17, y = 1 + 5 * t % 13, z = 2 + 7 * t % 17;
            b->x[0][i] = (z * z * z + e) * scale;
            b->x[1][i] = b->x[2][i] = x;
            b->x[3][i] = y;
            b->x[4][i] = x * x * y * scale;
            b->x[5][i] = b->x[6][i] = b->x[7][i] = z;
            b->claim[i] = e * x * x * y * scale;
        } else if (kind == RIGHT) {
            /* Four opposite column pairs carry matched signed fluxes. */
            for (int64_t j = 0; j < 4; ++j) {
                const int64_t flux = ((j + 5) * t % 101 - 50) * scale;
                b->x[2 * j][i] = b->x[2 * j + 1][i] = flux;
                b->x[TERMS + 2 * j][i] = -1 - j;
                b->x[TERMS + 2 * j + 1][i] = 1 + j;
            }
            b->x[7][i] += e * scale;
            b->claim[i] = 4 * e * scale;
        } else {
            /* C3H8, O2, CO2, H2O, C2H6, CO, CH4, H2.
               Combine propane combustion, partial ethane oxidation and
               steam reforming. Each weight is a combination of C,H,O counts. */
            const int64_t p = 1 + t % 17, h = 1 + t % 13, o = 1 + t % 7;
            const int64_t w[TERMS] = {3*p+8*h, 2*o, p+2*o, 2*h+o, 2*p+6*h, p+o, p+4*h, 2*h};
            const int64_t a = t % 81 - 40, d = t % 61 - 30, c = t % 41 - 20;
            const int64_t change[TERMS] = {-a, -5*a-5*d, 3*a, 4*a+6*d-c, -2*d, 4*d+c, -c, 3*c+e};
            for (size_t j = 0; j < TERMS; ++j) {
                const int64_t initial = kind == MOIETY ? (500 + t) * scale : 0;
                b->x[j][i] = w[j];
                b->x[TERMS + j][i] = initial + change[j] * scale;
                b->x[2 * TERMS + j][i] = initial;
            }
            b->claim[i] = 2 * h * e * scale;
        }
    }
}

static void reject(Kind kind, const Batch *b)
{
    require(!verify(kind, b), "accepted a corrupt input");
    ++mutations;
}

static void edge_cases(void)
{
    Batch *b = &queues[LEFT];
    memset(b, 0, sizeof *b);
    b->n = 17;
    const int64_t limit[] = {INT64_MIN, INT64_MAX, INT32_MIN, INT32_MAX, 0};
    for (size_t i = 0; i < b->n; ++i) {
        b->x[0][i] = limit[i % 5];
        b->x[TERMS][i] = 1;
        b->claim[i] = limit[i % 5];
    }
    require(verify(LEFT, b), "signed limits");
    b->x[TERMS][0] = -1; /* INT64_MIN * -1 */
    reject(LEFT, b);
    b->x[TERMS][0] = 1;
    b->x[1][1] = b->x[2][1] = 1;
    b->x[TERMS + 1][1] = 1;
    b->x[TERMS + 2][1] = -1; /* prefix overflows even though the total fits */
    reject(LEFT, b);

    memset(b, 0, sizeof *b);
    b->n = 17;
    b->x[0][0] = -1;
    reject(MOIETY, b);
    b->x[0][0] = 0;
    b->x[TERMS][0] = -1;
    reject(MOIETY, b);
    b->x[TERMS][0] = 0;
    b->x[2 * TERMS][0] = -1;
    reject(MOIETY, b);

    for (size_t i = 0; i < b->n; ++i) {
        b->x[0][i] = b->x[4][i] = 1;
        b->x[1][i] = b->x[5][i] = 50000;
        b->x[2][i] = b->x[6][i] = 50000;
        b->x[3][i] = b->x[7][i] = (int64_t)i;
    }
    require(verify(ACTION, b), "wide intermediate");
    b->x[0][0] = 0;
    reject(ACTION, b);
    b->x[0][0] = 1;
    b->x[5][0] = -1;
    reject(ACTION, b);
    b->x[5][0] = INT64_MAX; /* overflow before a zero final factor */
    reject(ACTION, b);
}

static void self_test(void)
{
    for (Kind kind = LEFT; kind < KINDS; ++kind) {
        Batch *b = &queues[kind];
        for (int wide = 0; wide <= 1; ++wide) {
            generate(kind, b, CAPACITY, wide != 0);
            require(verify(kind, b), "full batch");
            for (b->n = 1; b->n <= 17; ++b->n)
                require(verify(kind, b), "tail");
            b->n = CAPACITY - 3;
            require(verify(kind, b), "partial batch");
            /* Alter an input and then the claimed answer, independently. */
            const size_t field = kind == ACTION ? 0 : TERMS;
            b->x[field][1]++;
            reject(kind, b);
            b->x[field][1]--;
            b->claim[b->n - 1] ^= 1;
            reject(kind, b);
        }
    }
    edge_cases();
    generate(ACTION, &queues[ACTION], 17, false);
    require(verify(ACTION, &queues[ACTION]), "output mutation baseline");
    int64_t *fields[] = {observed.residual, observed.sign, observed.forward, observed.backward};
    for (size_t j = 0; j < 4; ++j) {
        for (size_t i = 0; i <= 16; i += 16) {
            fields[j][i] ^= 1;
            require(!identical(&expected, &observed), "missed output mutation");
            fields[j][i] ^= 1;
            ++mutations;
        }
    }
}

static int64_t number(char **p)
{
    require(isspace((unsigned char)**p), "missing separator");
    errno = 0;
    char *end;
    const intmax_t v = strtoimax(*p, &end, 10);
    require(end != *p && !errno && v >= INT64_MIN && v <= INT64_MAX, "invalid int64");
    *p = end;
    return (int64_t)v;
}

static void flush(Kind kind)
{
    Batch *b = &queues[kind];
    if (b->n) {
        require(verify(kind, b), "invalid domain, overflow or incorrect residual");
        b->n = 0;
    }
}

static void read_rows(const char *path)
{
    FILE *file = fopen(path, "r");
    require(file != NULL, "cannot open row file");
    char line[1024];
    while (fgets(line, sizeof line, file)) {
        require(strchr(line, '\n') != NULL, "missing newline or oversized row");
        const char *tag = strchr(tags, line[0]);
        require(tag && *tag, "unknown row type");
        Kind kind = (Kind)(tag - tags);
        Batch *b = &queues[kind];
        char *p = line + 1;
        b->claim[b->n] = number(&p);
        const size_t fields = kind == ACTION ? 8 : kind == MOIETY ? 3 * TERMS : 2 * TERMS;
        for (size_t j = 0; j < fields; ++j)
            b->x[j][b->n] = number(&p);
        while (isspace((unsigned char)*p))
            ++p;
        require(!*p, "extra fields");
        if (++b->n == CAPACITY)
            flush(kind);
    }
    require(!ferror(file) && fclose(file) == 0, "row read failed");
    for (Kind kind = LEFT; kind < KINDS; ++kind) {
        flush(kind);
        require(checked[kind] != 0, "missing row type");
    }
}

static int compare_clock(const void *a, const void *b)
{
    const clock_t x = *(const clock_t *)a;
    const clock_t y = *(const clock_t *)b;
    return (x > y) - (x < y);
}

static volatile uint64_t sink;

static void benchmark(bool wide)
{
    enum { LENGTH = 256, REPEATS = 2048, SAMPLES = 9 };
    clock_t elapsed[3][SAMPLES];
    for (Kind kind = LEFT; kind < KINDS; ++kind) {
        bool narrow;
        generate(kind, &queues[kind], LENGTH, wide);
        require(verify(kind, &queues[kind]), "benchmark baseline");
        require(preflight(kind, &queues[kind], &expected, &narrow) && narrow != wide,
                "benchmark multiplicand width");
    }
    /* Rotate timing order across samples. Keep range validation and data
       generation outside the measured region for all implementations. */
    for (size_t s = 0; s < SAMPLES; ++s) {
        for (size_t pos = 0; pos < count; ++pos) {
            const size_t k = (pos + s) % count;
            const clock_t begin = clock();
            for (size_t j = 0; j < REPEATS; ++j) {
                for (Kind kind = LEFT; kind < KINDS; ++kind) {
                    available[k].run(kind, &queues[kind], &observed, !wide);
                    sink += (uint64_t)observed.residual[j % LENGTH];
                }
            }
            const clock_t end = clock();
            require(begin != (clock_t)-1 && end != (clock_t)-1 && end > begin, "timer");
            elapsed[k][s] = end - begin;
        }
    }
    const size_t lanes = KINDS * LENGTH * REPEATS;
    for (size_t k = 0; k < count; ++k) {
        qsort(elapsed[k], SAMPLES, sizeof(clock_t), compare_clock);
        const double ticks = (double)elapsed[k][SAMPLES / 2];
        printf("bench %s %s rows=%zu median_ns/row=%.3f speedup=%.3fx\n",
               wide ? "wide" : "narrow", available[k].name, lanes,
               ticks * 1.0e9 / CLOCKS_PER_SEC / lanes, elapsed[0][SAMPLES / 2] / ticks);
    }
}

int main(int argc, char **argv)
{
    count = dispatch(available);
    if (argc == 2 && strcmp(argv[1], "--check") == 0)
        self_test();
    else if (argc == 3 && strcmp(argv[1], "--rows") == 0)
        read_rows(argv[2]);
    else if (argc == 2 && strcmp(argv[1], "--bench") == 0) {
        benchmark(false);
        benchmark(true);
        return EXIT_SUCCESS;
    } else {
        fprintf(stderr, "usage: %s --check | --rows FILE | --bench\n", argv[0]);
        return EXIT_FAILURE;
    }
    printf("native %s selected=%s checked=", argv[1], available[count - 1].name);
    for (size_t k = 0; k < count; ++k)
        printf("%s%s", k ? "," : "", available[k].name);
    for (Kind kind = LEFT; kind < KINDS; ++kind)
        printf(" %c=%zu", tags[kind], checked[kind]);
    printf(" nonzero=%zu mutations=%zu differing_bits=0 PASS\n", nonzero, mutations);
    return EXIT_SUCCESS;
}
