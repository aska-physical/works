#define _POSIX_C_SOURCE 200809L
#include "filters.h"

#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { RECORDS = 256, BLOCKS = RECORDS / LANES };
_Static_assert(RECORDS % LANES == 0, "incomplete packet");
static Inputs cases[BLOCKS];
static Outputs gold[BLOCKS], actual[BLOCKS];

static int words(int n)
{
    return 3 * n * n + n;
}

/* The fixture grammar is a compact array of signed decimal integers
   terminated by LF. Check the bound before every multiply and add. */
static bool number(FILE *f, int64_t bound, int delimiter, int64_t *out)
{
    int c = fgetc(f);
    bool negative = c == '-';
    if (negative)
        c = fgetc(f);
    if (c == '0') {
        *out = 0;
        return !negative && fgetc(f) == delimiter;
    }
    if (c < '1' || c > '9')
        return false;
    int64_t value = 0;
    do {
        int digit = c - '0';
        if (value > bound / 10 || (value == bound / 10 && digit > bound % 10))
            return false;
        value = value * 10 + digit;
        c = fgetc(f);
    } while (c >= '0' && c <= '9');
    *out = negative ? -value : value;
    return c == delimiter;
}

static bool record(FILE *f, int n, Inputs *in, Outputs *expected, int lane)
{
    int64_t dimension;
    const int s = n * n;
    const int64_t large = INT64_C(1) << 40;
    if (fgetc(f) != '[' || !number(f, DIM, ',', &dimension) || dimension != n ||
        !number(f, 512, ',', &in->d[lane]) || in->d[lane] < 1)
        return false;

    const struct {
        Packet *data;
        int count;
        int64_t bound;
    } fields[] = {
        {in->p, s, 512}, {in->h, s, 512}, {in->k, s, 512}, {in->r, s, 512},
        {in->a, s, 8}, {in->q, s, 512}, {in->x, n, large}, {in->z, n, large}
    };
    for (size_t i = 0; i < sizeof fields / sizeof fields[0]; ++i)
        for (int j = 0; j < fields[i].count; ++j)
            if (!number(f, fields[i].bound, ',', &fields[i].data[j][lane]))
                return false;
    for (int i = 0; i < words(n); ++i)
        if (!number(f, INT64_C(1) << 56, i + 1 == words(n) ? ']' : ',',
                    &expected->word[i][lane]))
            return false;
    return fgetc(f) == '\n';
}

static unsigned differences(int n, const Outputs *out, const Outputs *ref)
{
    unsigned count = 0;
    for (int i = 0; i < words(n); ++i) {
        for (int j = 0; j < LANES; ++j) {
            uint64_t bits = (uint64_t)out->word[i][j] ^ (uint64_t)ref->word[i][j];
            while (bits != 0) {
                ++count;
                bits &= bits - 1;
            }
        }
    }
    return count;
}

/* Flip a rotating bit in each result word, including bit 63. Check that
   the whole packet comparator detects exactly one changed bit each time. */
static bool corrupt(int n, Outputs *out, const Outputs *ref, unsigned *faults)
{
    for (int i = 0; i < words(n); ++i) {
        for (int lane = 0; lane < LANES; ++lane) {
            int64_t *slot = &out->word[i][lane];
            const int64_t saved = *slot;
            const uint64_t bits = (uint64_t)saved ^ (UINT64_C(1) << (*faults % 64));
            memcpy(slot, &bits, sizeof bits);
            unsigned changes = differences(n, out, ref);
            *slot = saved;
            if (changes != 1)
                return false;
            ++*faults;
        }
    }
    return true;
}

static void run(int n, Kernel kernel)
{
    for (int b = 0; b < BLOCKS; ++b)
        kernel(n, &cases[b], &actual[b]);
}

static bool verify(int n, Engine engine)
{
    /* Every output must be written, including exact zeros. */
    memset(actual, 0x5a, sizeof actual);
    run(n, engine.run);
    unsigned faults = 0;
    for (int b = 0; b < BLOCKS; ++b) {
        unsigned bits = differences(n, &actual[b], &gold[b]);
        if (bits != 0) {
            fprintf(stderr, "%s n=%d block=%d differing_bits=%u\n", engine.name, n, b, bits);
            return false;
        }
        if (!corrupt(n, &actual[b], &gold[b], &faults)) {
            fprintf(stderr, "%s n=%d block=%d missed corruption\n", engine.name, n, b);
            return false;
        }
    }
    printf("native n=%d engine=%s records=%d differing_bits=0 mutations=%u\n",
           n, engine.name, RECORDS, faults);
    return true;
}

static int64_t nanos(void)
{
    struct timespec now;
    if (clock_gettime(CLOCK_MONOTONIC, &now) != 0) {
        perror("clock_gettime");
        exit(EXIT_FAILURE);
    }
    return (int64_t)now.tv_sec * INT64_C(1000000000) + now.tv_nsec;
}

static bool bench(int n, const Engine *engines, size_t count)
{
    enum { SAMPLES = 7, PASSES = 512 };
    int64_t elapsed[MAX_ENGINES][SAMPLES];
    /* Rotate the starting engine. Time only whole-batch kernel calls.
       Recheck the final outputs outside each timing interval. */
    for (int trial = 0; trial < SAMPLES; ++trial) {
        for (size_t i = 0; i < count; ++i) {
            size_t e = (i + trial) % count;
            Kernel kernel = engines[e].run;
            run(n, kernel);
            int64_t start = nanos();
            for (int rep = 0; rep < PASSES; ++rep)
                run(n, kernel);
            int64_t duration = nanos() - start;
            if (duration <= 0)
                return false;
            for (int b = 0; b < BLOCKS; ++b)
                if (differences(n, &actual[b], &gold[b]))
                    return false;
            int j = trial;
            while (j > 0 && elapsed[e][j-1] > duration) {
                elapsed[e][j] = elapsed[e][j-1];
                --j;
            }
            elapsed[e][j] = duration;
        }
    }
    for (size_t e = 0; e < count; ++e) {
        double median = (double)elapsed[e][SAMPLES/2];
        printf("bench n=%d engine=%s ns/filter=%.2f speedup=%.3fx\n",
               n, engines[e].name, median / (PASSES * RECORDS),
               elapsed[0][SAMPLES/2] / median);
    }
    return true;
}

static bool process(FILE *f, bool timed)
{
    Engine engines[MAX_ENGINES];
    size_t count = dispatch(engines);
    printf("native dispatch=%s\n", engines[count-1].name);
    for (int n = 2; n <= DIM; n *= 2) {
        for (int r = 0; r < RECORDS; ++r) {
            if (!record(f, n, &cases[r/LANES], &gold[r/LANES], r % LANES)) {
                fprintf(stderr, "invalid or missing n=%d record %d\n", n, r + 1);
                return false;
            }
        }
        for (size_t e = count; e > 0; --e)
            if (!verify(n, engines[e-1]))
                return false;
        if (timed && !bench(n, engines, count)) {
            fprintf(stderr, "benchmark failed for n=%d\n", n);
            return false;
        }
    }
    if (fgetc(f) != EOF || ferror(f)) {
        fprintf(stderr, "trailing data or read error\n");
        return false;
    }
    return true;
}

int main(int argc, char **argv)
{
    if (argc != 2 && !(argc == 3 && strcmp(argv[2], "--bench") == 0)) {
        fprintf(stderr, "usage: %s data/native.jsonl [--bench]\n", argv[0]);
        return EXIT_FAILURE;
    }
    FILE *f = fopen(argv[1], "rb");
    if (!f) {
        perror(argv[1]);
        return EXIT_FAILURE;
    }
    bool ok = process(f, argc == 3);
    return fclose(f) == 0 && ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
