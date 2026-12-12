#define _POSIX_C_SOURCE 200809L
#include "engine.h"

#include <ctype.h>
#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

_Alignas(64) static Batch batch;
_Alignas(64) static Results expected, actual;

static void require(int condition, const char *error)
{
    if (!condition) {
        fprintf(stderr, "native verification failed: %s\n", error);
        exit(EXIT_FAILURE);
    }
}

static int valid(char kind, const int64_t row[INPUTS])
{
    static const int64_t lmin[] = {-400000000, -400000000, -400000000, 0, 1, 1, 1};
    static const int64_t lmax[] = {400000000, 400000000, 400000000,
                                   1000000000, 1000000000, 1000000000, 1000000000};
    static const int64_t jmin[] = {-100, 0, -100, 0, 1, 1, -20000};
    static const int64_t jmax[] = {100, 100, 100, 100, 20000, 20000, 20000};
    const int64_t *lo = kind == 'L' ? lmin : jmin;
    const int64_t *hi = kind == 'L' ? lmax : jmax;
    if (kind != 'L' && kind != 'J')
        return 0;
    for (size_t k = 0; k < INPUTS; ++k)
        if (row[k] < lo[k] || row[k] > hi[k])
            return 0;
    return kind == 'L' || ((row[P] || row[Q]) && (row[S] || row[T]));
}

/* The reference uses first differences, a half-angle determinant for the
   peak, and squared critical-current margins. No SIMD routines are called. */
static void prepare(char kind, size_t j, const int64_t row[INPUTS])
{
    require(j < CAPACITY && valid(kind, row), "invalid input domain");
    for (size_t k = 0; k < INPUTS; ++k)
        batch.x[k][j] = row[k];

    if (kind == 'L') {
        const int64_t before = row[CENTER] - row[LEFT];
        const int64_t after = row[RIGHT] - row[CENTER];
        const int64_t n = row[K2_N], complement = row[K2_D] - n;
        expected.y[RESIDUAL][j] = before*row[ALPHA_D] - after*row[ALPHA_D]
                                 + row[CENTER]*row[ALPHA_N];
        expected.y[GL_CLASS][j] = n == complement ? 0 : (n < complement ? -1 : 1);
    } else {
        const int64_t p = row[P], q = row[Q], s = row[S], t = row[T];
        const int64_t a = row[IC1], b = row[IC2];
        const int64_t area = p*t - q*s, inner = p*s + q*t;
        const int64_t den = area*area + inner*inner;
        const int64_t gap = row[IB]*row[IB] - a*a;
        expected.y[DC_N][j] = (a*p)*(q+q);
        expected.y[DC_D][j] = p*p + q*q;
        expected.y[SQ_N][j] = 2*(a*p*q*(s*s+t*t) + b*s*t*(p*p+q*q));
        expected.y[SQ_D][j] = den;
        expected.y[PEAK2_N][j] = (a-b)*(a-b)*area*area + (a+b)*(a+b)*inner*inner;
        expected.y[BIAS_CLASS][j] = gap == 0 ? 0 : (gap < 0 ? -1 : 1);
    }
}

static Kernel select_kernel(Engine e, char kind)
{
    return kind == 'L' ? e.london : e.josephson;
}

static size_t width(char kind)
{
    return kind == 'L' ? L_OUTPUTS : J_OUTPUTS;
}

static int equal_row(char kind, size_t j)
{
    for (size_t k = 0; k < width(kind); ++k)
        if (expected.y[k][j] != actual.y[k][j])
            return 0;
    return 1;
}

static void verify(Engine engine, char kind, size_t count)
{
    memset(&actual, 0xa5, sizeof actual);
    select_kernel(engine, kind)(&batch, &actual, count);
    for (size_t j = 0; j < count; ++j) {
        if (!equal_row(kind, j)) {
            fprintf(stderr, "%s %c mismatch at row %zu\n", engine.name, kind, j);
            exit(EXIT_FAILURE);
        }
    }
    /* Include unrequested columns and capacity padding in the overrun check. */
    require(memcmp(actual.y, expected.y, sizeof actual.y) == 0, "boundary write");
}

static void generate(char kind, size_t n)
{
    memset(&expected, 0xa5, sizeof expected);
    for (size_t j = 0; j < n; ++j) {
        const int64_t i = (int64_t)j;
        if (kind == 'L') {
            /* Geometric triples with r=u/v, spanning both field signs. */
            const int64_t u = 1 + (541*i)%9999, v = 10000 + (937*i)%10001;
            const int64_t sign = (i%2 == 0) ? 1 : -1;
            int64_t row[] = {sign*v*v, sign*u*v, sign*u*u, (v-u)*(v-u), u*v,
                             499999999 + i%3, 1000000000};
            if (i%5 == 0)
                ++row[CENTER];
            if (i%7 == 0) {
                row[ALPHA_N] = 0;
                row[LEFT] = row[RIGHT] = row[CENTER];
            }
            if (i%11 == 0) {
                row[LEFT] = row[RIGHT] = -sign*400000000;
                row[CENTER] = sign*400000000;
                row[ALPHA_N] = row[ALPHA_D] = 1000000000;
            }
            prepare(kind, j, row);
        } else {
            const int64_t a = 1 + (773*i)%19999;
            int64_t row[] = {(13*i)%201 - 100, 1 + (17*i)%100,
                             (79*i)%201 - 100, 1 + (97*i)%100,
                             a, 1 + (1237*i)%20000, (i%2 ? 1 : -1)*(a + i%3 - 1)};
            if (i%5 == 0) {
                row[P] = row[Q] = row[T] = 100;
                row[S] = (i%10 ? -100 : 100);
                row[IC1] = row[IC2] = 20000;
                row[IB] = (i%10 ? -20000 : 20000);
            } else if (i%11 == 0) {
                row[P] = row[T] = 0;
                row[S] = 1;
            }
            prepare(kind, j, row);
        }
    }
}

/* Use rows that change an observable for every single-input increment. */
static size_t mutations(Engine engine, char kind)
{
    static const int64_t l[] = {17, 10, 8, 1, 2, 1, 2};
    static const int64_t junc[] = {3, 4, 1, 2, 13, 7, -13};
    const int64_t *row = kind == 'L' ? l : junc;
    const size_t n = 17;
    size_t killed = 0;
    memset(&expected, 0xa5, sizeof expected);
    for (size_t j = 0; j < n; ++j)
        prepare(kind, j, row);
    verify(engine, kind, n);
    for (size_t j = 0; j < n; ++j) {
        for (size_t k = 0; k < width(kind); ++k) {
            actual.y[k][j] ^= INT64_C(1) << ((j*5+k)%63);
            require(!equal_row(kind, j), "output bit flip survived");
            actual.y[k][j] = expected.y[k][j];
            ++killed;
        }
        for (size_t k = 0; k < INPUTS; ++k) {
            ++batch.x[k][j];
            select_kernel(engine, kind)(&batch, &actual, n);
            require(!equal_row(kind, j), "input corruption survived");
            --batch.x[k][j];
            ++killed;
        }
        select_kernel(engine, kind)(&batch, &actual, n);
        require(equal_row(kind, j), "mutation recovery failed");
    }
    return killed;
}

static int parse(const char *line, char *kind, int64_t row[INPUTS])
{
    while (isspace((unsigned char)*line))
        ++line;
    if (*line != 'L' && *line != 'J')
        return 0;
    *kind = *line++;
    for (size_t k = 0; k < INPUTS; ++k) {
        char *end;
        if (!isspace((unsigned char)*line))
            return 0;
        errno = 0;
        intmax_t x = strtoimax(line, &end, 10);
        if (errno || end == line || x < INT64_MIN || x > INT64_MAX)
            return 0;
        row[k] = (int64_t)x;
        line = end;
    }
    while (isspace((unsigned char)*line))
        ++line;
    return !*line && valid(*kind, row);
}

static size_t malformed(void)
{
    const char *bad[] = {"", "X 1 2 3 1 2 1 2", "L1 2 3 1 2 1 2", "J 1 1 1 1 1 1",
                         "L 0 0 0 1 2 1 2 extra", "J 1 1 1 1 2 3 4 5",
                         "L 0 1 2 1 0 1 2", "L 0 0 0 0 1 0 1", "L 0 1 2 -1 1 1 2",
                         "J 0 0 1 2 1 2 3", "J 1 1 0 0 1 2 3", "J 1 1 1 2 0 2 3",
                         "J 2 1 1 2 1 1 20001", "J 1 2 3 4 5 6 999999999999999999999",
                         "J 1 2 3 4 5 6 7.0"};
    size_t killed = 0;
    char kind;
    int64_t row[INPUTS];
    for (size_t i = 0; i < sizeof bad / sizeof *bad; ++i) {
        require(!parse(bad[i], &kind, row), "malformed line accepted");
        ++killed;
    }
    for (size_t k = 0; k < INPUTS; ++k) {
        for (size_t m = 0; m < INPUTS; ++m)
            row[m] = 1;
        row[k] = INT64_MIN;
        require(!valid('L', row) && !valid('J', row), "lower limit escaped");
        row[k] = INT64_MAX;
        require(!valid('L', row) && !valid('J', row), "upper limit escaped");
        killed += 4;
    }
    return killed;
}

static void check(Engine *engines, size_t count)
{
    const size_t invalid = malformed();
    size_t rows = 0, killed = 0;
    for (size_t k = 0; k < 2; ++k) {
        const char kind = k ? 'J' : 'L';
        for (size_t trial = 0; trial < 20; ++trial) {
            const size_t n = trial < 18 ? trial : CAPACITY - (trial % 2);
            generate(kind, n);
            for (size_t i = 0; i < count; ++i)
                verify(engines[i], kind, n);
            rows += n;
        }
        for (size_t i = 0; i < count; ++i)
            killed += mutations(engines[i], kind);
    }
    printf("native engines=");
    for (size_t i = 0; i < count; ++i)
        printf("%s%s", i ? "," : "", engines[i].name);
    printf(" dispatch=%s rows_per_engine=%zu differing_bits=0 mutations_killed=%zu invalid_rejected=%zu\n",
           engines[count-1].name, rows, killed, invalid);
}

static void emit(Engine e, char kind, size_t n)
{
    verify(e, kind, n);
    for (size_t j = 0; j < n; ++j) {
        for (size_t k = 0; k < width(kind); ++k)
            printf("%s%" PRId64, k ? " " : "", actual.y[k][j]);
        putchar('\n');
    }
}

static void stream(Engine e)
{
    char line[256], active = 0;
    size_t count = 0, used = 0;
    memset(&expected, 0xa5, sizeof expected);
    for (;;) {
        const int ch = getchar();
        if (ch == EOF && !used)
            break;
        if (ch != '\n' && ch != EOF) {
            require(ch != 0 && used+1 < sizeof line, "invalid line length or NUL");
            line[used++] = (char)ch;
            continue;
        }
        line[used] = '\0';
        used = 0;
        char kind;
        int64_t row[INPUTS];
        require(parse(line, &kind, row), "invalid line");
        if (count && (kind != active || count == CAPACITY)) {
            emit(e, active, count);
            memset(&expected, 0xa5, sizeof expected);
            count = 0;
        }
        active = kind;
        prepare(active, count++, row);
        if (ch == EOF)
            break;
    }
    require(!ferror(stdin), "read failure");
    if (count)
        emit(e, active, count);
    require(fflush(stdout) == 0, "write failure");
}

enum { BENCH_ROWS = 256, ITERATIONS = 16384, SAMPLES = 9 };

static double seconds(void)
{
    struct timespec ts;
    require(clock_gettime(CLOCK_MONOTONIC, &ts) == 0, "clock failed");
    return (double)ts.tv_sec + (double)ts.tv_nsec*1e-9;
}

static double measure(Engine engine, char kind)
{
    double sorted[SAMPLES];
    Kernel fn = select_kernel(engine, kind);
    verify(engine, kind, BENCH_ROWS);
    for (size_t i = 0; i < SAMPLES; ++i) {
        const double start = seconds();
        for (size_t repeat = 0; repeat < ITERATIONS; ++repeat)
            fn(&batch, &actual, BENCH_ROWS);
        const double elapsed = seconds() - start;
        require(elapsed > 0.0, "clock resolution");
        require(memcmp(expected.y, actual.y, sizeof actual.y) == 0, "timed result mismatch");
        size_t pos = i;
        while (pos > 0 && elapsed < sorted[pos-1]) {
            sorted[pos] = sorted[pos-1];
            --pos;
        }
        sorted[pos] = elapsed;
    }
    return sorted[SAMPLES/2];
}

static void bench(Engine *engines, size_t count)
{
    printf("bench batch=%d iterations=%d median_samples=%d\n", BENCH_ROWS, ITERATIONS, SAMPLES);
    for (size_t k = 0; k < 2; ++k) {
        const char kind = k ? 'J' : 'L';
        generate(kind, BENCH_ROWS);
        double baseline = 0;
        for (size_t i = 0; i < count; ++i) {
            const double time = measure(engines[i], kind);
            if (i == 0)
                baseline = time;
            printf("%s %s %.3f ns/row %.3fx\n", k ? "Josephson/SQUID" : "London/GL",
                   engines[i].name, time*1e9/(ITERATIONS*BENCH_ROWS), baseline/time);
        }
    }
}

int main(int argc, char **argv)
{
    Engine engines[3];
    const size_t count = discover(engines);
    if (argc == 1 || (argc == 2 && !strcmp(argv[1], "--check")))
        check(engines, count);
    else if (argc == 2 && !strcmp(argv[1], "--bench"))
        bench(engines, count);
    else if (argc == 2 && !strcmp(argv[1], "--stream"))
        stream(engines[count-1]);
    else {
        fputs("usage: verifier [--check|--bench|--stream]\n", stderr);
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
