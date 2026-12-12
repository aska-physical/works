#define _POSIX_C_SOURCE 200809L
#include "kernels.h"

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <stdbool.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

enum { CLAIMS = 3, FIELDS = INPUTS + CLAIMS };
typedef int64_t Row[FIELDS];

_Alignas(64) static Batch input;
_Alignas(64) static Result expected, actual;
static size_t waves, pairs;
static Engine engines[MAX_ENGINES];
static size_t available;
static const Engine *selected;

typedef struct {
    uint64_t below, at, above, modes;
} Counts;

static void require(bool condition, const char *reason)
{
    if (!condition) {
        fprintf(stderr, "verification failed at %s\n", reason);
        exit(EXIT_FAILURE);
    }
}

static void reset(void)
{
    waves = pairs = 0;
    /* Guard the unused part of each output column, including vector tails. */
    memset(&expected, 0xa5, sizeof expected);
}

/* Check rational definitions independently of the two product identities. */
static bool ratios(const int64_t *v, int64_t k, int64_t delta)
{
    int64_t c = v[C], h = v[H];
    /* All products here are bounded by INT32_MAX * 10000^2.
     * An integer delta with a rational positive root has an integer root. */
    int64_t top = k * c * v[VP_DEN];
    if (top % v[VP_NUM] != 0)
        return false;
    int64_t z = top / v[VP_NUM];
    return z > 0 && z < k && z * z == delta
        && v[VG_NUM] * k == c * z * v[VG_DEN]
        && v[TE_NUM] * z == h * k * v[TE_DEN]
        && v[TM_NUM] * k == h * z * v[TM_DEN];
}

/* File order: K X Y delta state modes C H then four numerator/denominator
 * pairs. Compact the propagating subset into the conservation columns. */
static bool accept(const Row row)
{
    int64_t k = row[K], x = row[X], y = row[Y];
    if (waves >= CAPACITY || k <= 0 || k > INT32_MAX ||
        x < 0 || x > INT32_MAX || y < 0 || y > INT32_MAX || (x == 0 && y == 0))
        return false;
    int64_t d = (k - x) * (k + x) - y * y;
    int state = d < 0 ? -1 : d == 0 ? 0 : 1;
    int count = d <= 0 ? 0 : (x > 0) + (y > 0);
    if (row[3] != d || row[4] != state || row[5] != count)
        return false;
    int64_t v[INPUTS] = {k, x, y};
    for (int j = C; j < INPUTS; ++j) {
        v[j] = row[j + CLAIMS];
        if (d > 0 ? (v[j] < 1 || v[j] > MAX_COMPONENT) : v[j] != 0)
            return false;
    }
    if (d > 0) {
        if (!ratios(v, k, d))
            return false;
        for (int j = C; j < INPUTS; ++j)
            input.col[j][pairs] = v[j];
        expected.col[VELOCITY][pairs] = 0;
        expected.col[IMPEDANCE][pairs] = 0;
        ++pairs;
    }
    for (int j = K; j <= Y; ++j)
        input.col[j][waves] = v[j];
    expected.col[DELTA][waves] = d;
    expected.col[STATE][waves] = state;
    expected.col[MODES][waves] = count;
    ++waves;
    return true;
}

static bool identical(void)
{
    for (int j = 0; j < OUTPUTS; ++j)
        if (memcmp(actual.col[j], expected.col[j], sizeof actual.col[j]) != 0)
            return false;
    return true;
}

static Counts totals(const Result *r)
{
    Counts t = {0};
    for (size_t i = 0; i < waves; ++i) {
        t.below += r->col[STATE][i] == -1;
        t.at += r->col[STATE][i] == 0;
        t.above += r->col[STATE][i] == 1;
        t.modes += (uint64_t)r->col[MODES][i];
    }
    return t;
}

static void run(const Engine *e)
{
    memset(&actual, 0xa5, sizeof actual);
    e->classify(&input, &actual, waves);
    e->conserve(&input, &actual, pairs);
    require(identical(), e->name);
}

static void verify(Counts *accum)
{
    Counts ref = totals(&expected);
    require(ref.above == pairs, "pair count");
    /* Check every alternative and use the dispatched result for totals. */
    for (size_t j = 0; j < available; ++j)
        if (&engines[j] != selected)
            run(&engines[j]);
    run(selected);
    Counts t = totals(&actual);
    require(t.below == ref.below && t.at == ref.at &&
            t.above == ref.above && t.modes == ref.modes, "mode totals");
    accum->below += t.below;
    accum->at += t.at;
    accum->above += t.above;
    accum->modes += t.modes;
    reset();
}

static void report(const char *label, Counts t)
{
    printf("%s rows=%" PRIu64 " below=%" PRIu64 " at=%" PRIu64
           " above=%" PRIu64 " modes=%" PRIu64 " products=%" PRIu64
           " differing_bits=0\n", label, t.below + t.at + t.above,
           t.below, t.at, t.above, t.modes, 2 * t.above);
}

/* Return 0 at clean EOF, -1 on malformed, truncated or oversized input. */
static int read_row(FILE *file, Row row)
{
    char line[512];
    size_t n = 0;
    int byte;
    while ((byte = fgetc(file)) != EOF && byte != '\n') {
        if (byte == 0 || n == sizeof line - 1)
            return -1;
        line[n++] = (char)byte;
    }
    if (ferror(file))
        return -1;
    if (byte == EOF && n == 0)
        return 0;
    line[n] = '\0';
    char *p = line;
    for (int j = 0; j < FIELDS; ++j) {
        char *end;
        errno = 0;
        intmax_t v = strtoimax(p, &end, 10);
        if (end == p || errno || v < INT64_MIN || v > INT64_MAX ||
            (*end && !isspace((unsigned char)*end)))
            return -1;
        row[j] = (int64_t)v;
        p = end;
    }
    while (isspace((unsigned char)*p))
        ++p;
    return *p ? -1 : 1;
}

static void replay(const char *path)
{
    FILE *file = fopen(path, "rb");
    require(file != NULL, "replay open");
    Counts count = {0};
    size_t n = 0;
    reset();
    for (;;) {
        Row row;
        int status = read_row(file, row);
        if (status == 0)
            break;
        ++n;
        if (status < 0 || !accept(row)) {
            fprintf(stderr, "invalid replay row %zu\n", n);
            fclose(file);
            exit(EXIT_FAILURE);
        }
        if (waves == CAPACITY)
            verify(&count);
    }
    require(fclose(file) == 0 && n > 0, "replay empty or unreadable");
    if (waves)
        verify(&count);
    report("replay", count);
}

static uint32_t draw(void)
{
    static uint32_t seed = UINT32_C(0xd5b27931);
    seed ^= seed << 13;
    seed ^= seed >> 17;
    seed ^= seed << 5;
    return seed;
}

/* A Pythagorean triple in the transverse plane, then one in (kc,kz).
 * Each scale is chosen so that the largest wavenumber fits the kernel. */
static void generate(int state)
{
    static const int directions[][3] = {
        {0, 1, 1}, {1, 0, 1}, {3, 4, 5}, {12, 5, 13}, {8, 15, 17}, {7, 24, 25}
    };
    const int *dir = directions[draw() % (sizeof directions / sizeof *directions)];
    int64_t u = 2 + draw() % 12, v = 1 + draw() % (u - 1);
    int64_t a = u * u + v * v, z = u * u - v * v, t = 2 * u * v;
    int64_t scale = 1 + draw() % (INT32_MAX / (dir[2] * a));
    int64_t unit = scale * dir[2], kc = t * unit;
    int64_t k = state > 0 ? a * unit : kc + state;
    int64_t x = dir[0] * t * scale, y = dir[1] * t * scale;
    Row row = {k, x, y, k * k - kc * kc, state, 0};
    if (state > 0) {
        row[5] = dir[2] == 1 ? 1 : 2;
        int64_t c = 1 + draw() % 31, h = 1 + draw() % 31;
        int64_t cert[] = {c, h, c * a, z, c * z, a, h * a, z, h * z, a};
        memcpy(row + 6, cert, sizeof cert);
    }
    require(accept(row), "generated certificate");
}

static void synthetic(void)
{
    Counts count = {0};
    reset();
    for (int j = 0; j < 128; ++j) {
        for (int i = 0; i < CAPACITY; ++i) {
            int kind = draw() % 4;
            generate(kind >= 2 ? 1 : kind - 1);
        }
        verify(&count);
    }
    report("synthetic", count);

    /* Exercise every tail length, empty batches, and extreme signed deltas. */
    for (int n = 0; n <= 17; ++n) {
        for (int i = 0; i < n; ++i)
            generate(1);
        verify(&count);
    }
    const int64_t limit = INT32_MAX;
    for (int i = 0; i < 8; ++i) {
        Row low = {1, limit, limit, 1 - 2 * limit * limit, -1, 0};
        Row edge = {limit, 0, limit, 0, 0, 0};
        require(accept(low) && accept(edge), "range endpoints");
    }
    verify(&count);
}

static void mutations(void)
{
    reset();
    Row good = {25, 9, 12, 400, 1, 2, 3, 7, 15, 4, 12, 5, 35, 4, 28, 5};
    require(accept(good), "mutation baseline");
    size_t rejected = 0, faults = 0, flips = 0;
    for (int j = 0; j < FIELDS; ++j) {
        Row bad;
        memcpy(bad, good, sizeof good);
        ++bad[j];
        require(!accept(bad), "single field corruption");
        ++rejected;
        bad[j] = INT64_MAX;
        require(!accept(bad), "out of range");
        ++rejected;
    }
    /* Keep both products exact while swapping phase with group. */
    Row swapped = {25, 9, 12, 400, 1, 2, 3, 7, 12, 5, 15, 4, 35, 4, 28, 5};
    Row origin = {1, 0, 0, 1, 1, 0};
    Row fake = {3, 3, 0, 0, 0, 0, 1};
    require(!accept(swapped) && !accept(origin) && !accept(fake), "invalid mode");
    rejected += 3;

    for (int i = 1; i < 17; ++i)
        generate(1);
    for (size_t j = 0; j < available; ++j) {
        run(&engines[j]);
        for (int col = 0; col < OUTPUTS; ++col) {
            for (size_t i = 0; i < waves; ++i) {
                actual.col[col][i] ^= 1;
                require(!identical(), "output bit flip");
                actual.col[col][i] ^= 1;
                ++flips;
            }
        }
    }

    /* Inject a single fault per lane in each of the ten product operands.
     * The independent reference multiplies both denominators first. */
    for (int col = C; col <= INPUTS; ++col) {
        for (size_t i = 0; i < pairs; ++i) {
            if (col < INPUTS) {
                ++input.col[col][i];
                require(input.col[col][i] <= MAX_COMPONENT, "fault bound");
            } else {
                for (int j = C; j < INPUTS; ++j)
                    input.col[j][i] = MAX_COMPONENT;
            }
            for (int j = 0; j < 2; ++j) {
                int first = j == 0 ? VP_NUM : TE_NUM;
                int ref = j == 0 ? C : H;
                int64_t a = input.col[first][i] * input.col[first + 2][i];
                int64_t b = input.col[first + 1][i] * input.col[first + 3][i];
                int64_t base = input.col[ref][i];
                expected.col[VELOCITY + j][i] = a - b * (base * base);
            }
            require(expected.col[VELOCITY][i] != 0 || expected.col[IMPEDANCE][i] != 0,
                    "silent fault");
            ++faults;
        }
        for (size_t j = 0; j < available; ++j)
            run(&engines[j]);
        if (col < INPUTS)
            for (size_t i = 0; i < pairs; ++i)
                --input.col[col][i];
    }
    printf("mutations rejected_rows=%zu detected_operand_faults=%zu detected_output_flips=%zu\n",
           rejected, faults, flips);
}

static double seconds(void)
{
    struct timespec ts;
    require(clock_gettime(CLOCK_MONOTONIC, &ts) == 0, "clock");
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static int by_time(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void benchmark(bool products)
{
    enum { SAMPLES = 9, REPEATS = 1024 };
    double times[MAX_ENGINES][SAMPLES];
    reset();
    for (int i = 0; i < CAPACITY; ++i)
        generate(products ? 1 : (int)(draw() % 3) - 1);
    for (size_t j = 0; j < available; ++j)
        run(&engines[j]);

    /* Rotate the first implementation each round. Only kernel calls are timed. */
    for (size_t s = 0; s < SAMPLES; ++s) {
        for (size_t pos = 0; pos < available; ++pos) {
            size_t j = (pos + s) % available;
            Kernel fn = products ? engines[j].conserve : engines[j].classify;
            run(&engines[j]);
            double start = seconds();
            for (int i = 0; i < REPEATS; ++i)
                fn(&input, &actual, CAPACITY);
            times[j][s] = (seconds() - start) * 1e9 / (CAPACITY * REPEATS);
            require(times[j][s] > 0 && identical(), "benchmark output");
        }
    }
    printf("bench %s median_ns_per_row samples=%d repeats=%d rows=%d",
           products ? "products" : "cutoff", SAMPLES, REPEATS, CAPACITY);
    for (size_t j = 0; j < available; ++j) {
        qsort(times[j], SAMPLES, sizeof(double), by_time);
        double median = times[j][SAMPLES / 2];
        printf(" %s=%.3f(%.2fx)", engines[j].name, median, times[0][SAMPLES / 2] / median);
    }
    putchar('\n');
}

int main(int argc, char **argv)
{
    const char *path = NULL;
    bool bench = false;
    for (int j = 1; j < argc; ++j) {
        if (!strcmp(argv[j], "--bench") && !bench)
            bench = true;
        else if (!strcmp(argv[j], "--replay") && !path && j + 1 < argc)
            path = argv[++j];
        else {
            fprintf(stderr, "usage: %s [--replay FILE] [--bench]\n", argv[0]);
            return EXIT_FAILURE;
        }
    }
    available = detect_engines(engines);
    selected = &engines[available - 1];
    printf("engines");
    for (size_t j = 0; j < available; ++j)
        printf(" %s", engines[j].name);
    printf(" selected=%s\n", selected->name);
    if (path)
        replay(path);
    synthetic();
    mutations();
    if (bench) {
        benchmark(false);
        benchmark(true);
    }
    return EXIT_SUCCESS;
}
