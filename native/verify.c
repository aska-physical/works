#include "engine.h"

#include <errno.h>
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static _Alignas(64) Inputs input;
static _Alignas(64) Results expected, observed;
static Engine engines[MAX_ENGINES];
static size_t count;
static int mutations;

/* Direct sums over conventional sites, independent of parity classification. */
static int64_t intensity(int crystal, int64_t h, int64_t k, int64_t l)
{
    static const int sites[4][8][3] = {
        {{0,0,0}},
        {{0,0,0}, {2,2,2}},
        {{0,0,0}, {0,2,2}, {2,0,2}, {2,2,0}},
        {{0,0,0}, {0,2,2}, {2,0,2}, {2,2,0},
         {1,1,1}, {1,3,3}, {3,1,3}, {3,3,1}}
    };
    static const int phase[4][2] = {{1,0}, {0,1}, {-1,0}, {0,-1}};
    int64_t re = 0, im = 0;
    for (int j = 0; j < (1 << crystal); ++j) {
        const int *p = sites[crystal][j];
        int m = (int)((p[0] * h + p[1] * k + p[2] * l) % 4);
        if (m < 0)
            m += 4;
        re += phase[m][0];
        im += phase[m][1];
    }
    return re * re + im * im;
}

/* Expand h^T (M^T M) h and the six signed permutations of U. */
static void oracle(size_t i)
{
    int64_t mask = 0, norm = 0, det = 0;
    for (int j = SC; j <= DIAMOND; ++j) {
        int64_t f = intensity(j, input.v[H][i], input.v[K][i], input.v[L][i]);
        expected.v[j][i] = f;
        if (!f)
            mask |= 1 << j;
    }
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            int64_t gram = 0;
            for (int r = 0; r < 3; ++r)
                gram += input.v[M + 3*r + a][i] * input.v[M + 3*r + b][i];
            norm += input.v[a][i] * gram * input.v[b][i];
        }
        int b = (a + 1) % 3, c = (a + 2) % 3;
        det += input.v[U + a][i] * input.v[U + 3 + b][i] * input.v[U + 6 + c][i];
        det -= input.v[U + a][i] * input.v[U + 3 + c][i] * input.v[U + 6 + b][i];
    }
    expected.v[NORM2][i] = norm;
    expected.v[DET][i] = det;
    expected.v[EXTINCT][i] = mask;
    expected.v[UNIT][i] = llabs(det) == 1;
}

static void clear_block(void)
{
    memset(&expected, 0xa5, sizeof expected);
}

static int matches(void)
{
    /* Includes guards, untouched columns and unused lanes. */
    return memcmp(&observed.v, &expected.v, sizeof expected.v) == 0;
}

static int verify(size_t start, size_t end, int inject)
{
    for (size_t e = 0; e < count; ++e) {
        memset(&observed, 0xa5, sizeof observed);
        for (int k = 0; k < KERNELS; ++k)
            engines[e].run[k](&input, &observed, start, end);
        if (!matches()) {
            for (int j = 0; j < OUTPUTS; ++j) {
                for (size_t i = 0; i < STRIDE; ++i) {
                    if (observed.v[j][i] != expected.v[j][i]) {
                        fprintf(stderr, "%s column %d lane %zu got %" PRId64 " expected %" PRId64 "\n",
                                engines[e].name, j, i, observed.v[j][i], expected.v[j][i]);
                        return 0;
                    }
                }
            }
            return 0;
        }
        if (inject) {
            for (int j = 0; j < OUTPUTS; ++j) {
                for (int b = 0; b < 64; ++b) {
                    unsigned char *bytes = (unsigned char *)&observed.v[j][start + b % 9];
                    bytes[b/8] ^= 1u << (b % 8);
                    if (matches()) {
                        fprintf(stderr, "undetected bit flip in %s column %d bit %d\n",
                                engines[e].name, j, b);
                        return 0;
                    }
                    bytes[b/8] ^= 1u << (b % 8);
                    ++mutations;
                }
            }
        }
    }
    return 1;
}

static uint32_t random_word(void)
{
    static uint32_t state = 0x15d647fu;
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state;
}

static void sample(size_t i, int h, int k, int l)
{
    input.v[H][i] = h;
    input.v[K][i] = k;
    input.v[L][i] = l;
    for (int j = 0; j < 9; ++j) {
        input.v[M + j][i] = (int)(random_word() % (2 * M_LIMIT + 1)) - M_LIMIT;
        input.v[U + j][i] = (int)(random_word() % (2 * U_LIMIT + 1)) - U_LIMIT;
    }
    if (i % 3 == 0) {
        input.v[U + 3][i] = input.v[U + 6][i] = input.v[U + 7][i] = 0;
        input.v[U][i] = input.v[U + 4][i] = 1;
        input.v[U + 8][i] = (int)(i % 5) - 2;
    }
}

static int grid(void)
{
    enum { RADIUS = 32 };
    size_t n = 0;
    clear_block();
    for (int h = -RADIUS; h <= RADIUS; ++h)
        for (int k = -RADIUS; k <= RADIUS; ++k)
            for (int l = -RADIUS; l <= RADIUS; ++l) {
                size_t i = 1 + n % BLOCK;
                sample(i, h, k, l);
                oracle(i);
                ++n;
                if (i == BLOCK) {
                    if (!verify(1, BLOCK + 1, 0))
                        return 0;
                    clear_block();
                }
            }
    if (!verify(1, 1 + n % BLOCK, 0))
        return 0;

    /* All start offsets and tails, including empty ranges and extreme products. */
    size_t edge = 0;
    for (size_t start = 0; start < 8; ++start) {
        for (size_t length = 0; length <= 17; ++length) {
            clear_block();
            for (size_t i = start; i < start + length; ++i) {
                int h = (i & 1) ? H_LIMIT : -H_LIMIT;
                sample(i, h, h, h);
                for (int j = 0; j < 9; ++j) {
                    input.v[M + j][i] = (i & 2) ? -M_LIMIT : M_LIMIT;
                    input.v[U + j][i] = ((j == 3 || j > 5) && j != 8) ? -U_LIMIT : U_LIMIT;
                }
                if (i & 4)
                    for (int j = 0; j < 3; ++j)
                        input.v[U + j][i] *= -1;
                oracle(i);
                ++edge;
            }
            if (!verify(start, start + length, start == 1 && length == 9))
                return 0;
        }
    }
    printf("grid=%zu edge=%zu bit_mutations=%d differing_bits=0\n", n, edge, mutations);
    return 1;
}

enum { FIELDS = INPUTS + DET + 1 };
static int parse(const char *s, int64_t row[FIELDS])
{
    if (*s++ != '[')
        return 0;
    for (int j = 0; j < FIELDS; ++j) {
        if (*s == '-') {
            if (s[1] < '1' || s[1] > '9')
                return 0;
        } else if (*s < '0' || *s > '9')
            return 0;
        char *next;
        errno = 0;
        intmax_t value = strtoimax(s, &next, 10);
        if (errno || value < INT64_MIN || value > INT64_MAX || (*s == '0' && next > s + 1))
            return 0;
        if (j < INPUTS) {
            int limit = j < M ? H_LIMIT : j < U ? M_LIMIT : U_LIMIT;
            if (value > limit || value < -limit)
                return 0;
        }
        row[j] = value;
        if (*next != (j + 1 == FIELDS ? ']' : ','))
            return 0;
        s = next + 1;
    }
    return strcmp(s, "\n") == 0;
}

/* The oracle only receives checked inputs. No calculation uses a claimed
   output as an operand, even if it spans the entire signed 64-bit range. */
static int check_record(const char *line, size_t i)
{
    int64_t row[FIELDS];
    if (!parse(line, row))
        return 0;
    for (int j = 0; j < INPUTS; ++j)
        input.v[j][i] = row[j];
    oracle(i);
    for (int j = SC; j <= DET; ++j)
        if (row[INPUTS + j] != expected.v[j][i])
            return 0;
    return 1;
}

static int bad_records(void)
{
    /* (111) with M=U=I. Corrupt each bound and each claimed result. */
    const char good[] = "[1,1,1,1,0,0,0,1,0,0,0,1,1,0,0,0,1,0,0,0,1,1,0,16,32,3,1]\n";
    const char *bad_first[] = {"1", "[", "[1e0", "[00", "[-0", "[+1", "[ 1"};
    const char *bad_final[] = {"", "1]", "1]\n!", "1,0]\n", "9223372036854775808]\n",
                               "-9223372036854775809]\n"};
    int64_t row[FIELDS], parsed[FIELDS];
    char line[1024];
    size_t rejected = 0;
    if (!parse(good, row) || !check_record(good, 0))
        return 0;
    for (size_t j = 0; j < sizeof bad_first / sizeof *bad_first; ++j) {
        snprintf(line, sizeof line, "%s%s", bad_first[j], good + 2);
        if (parse(line, parsed))
            return 0;
        ++rejected;
    }
    for (size_t j = 0; j < sizeof bad_final / sizeof *bad_final; ++j) {
        snprintf(line, sizeof line, "%.*s%s", (int)sizeof good - 4, good, bad_final[j]);
        if (parse(line, parsed))
            return 0;
        ++rejected;
    }
    for (int j = 0; j < FIELDS; ++j) {
        int bound = j < M ? H_LIMIT : j < U ? M_LIMIT : U_LIMIT;
        for (int sign = -1; sign <= 1; sign += 2) {
            int64_t poison = j < INPUTS ? sign * (bound + 1) : row[j] + sign;
            size_t used = 0;
            for (int k = 0; k < FIELDS; ++k) {
                int n = snprintf(line + used, sizeof line - used, "%c%" PRId64 "%s",
                                 k ? ',' : '[', k == j ? poison : row[k], k == FIELDS - 1 ? "]\n" : "");
                if (n < 0 || (size_t)n >= sizeof line - used)
                    return 0;
                used += (size_t)n;
            }
            if (parse(line, parsed) != (j >= INPUTS) || check_record(line, 0))
                return 0;
            ++rejected;
        }
    }
    printf("record_mutations=%zu rejected\n", rejected);
    return 1;
}

static int cases(FILE *f)
{
    char line[1024];
    size_t n = 0;
    clear_block();
    while (fgets(line, sizeof line, f)) {
        size_t i = n % BLOCK + 1;
        if (!check_record(line, i)) {
            fprintf(stderr, "invalid native certificate at record %zu\n", n + 1);
            return 0;
        }
        ++n;
        if (i == BLOCK) {
            if (!verify(1, BLOCK + 1, 0))
                return 0;
            clear_block();
        }
    }
    if (ferror(f) || !n || !verify(1, 1 + n % BLOCK, 0))
        return 0;
    printf("external_records=%zu differing_bits=0\n", n);
    return 1;
}

static int benchmark(void)
{
    enum { SAMPLES = 9, REPEATS = 4096 };
    const char *names[KERNELS] = {"bragg", "metric", "basis"};
    clear_block();
    for (size_t i = 0; i < BLOCK; ++i) {
        int h = (int)(random_word() % 2000001) - H_LIMIT;
        int k = (int)(random_word() % 2000001) - H_LIMIT;
        int l = (int)(random_word() % 2000001) - H_LIMIT;
        sample(i, h, k, l);
        oracle(i);
    }
    if (!verify(0, BLOCK, 0))
        return 0;
    printf("median CPU ns/row over %d samples of %d x %d rows\n", SAMPLES, REPEATS, BLOCK);
    for (int k = 0; k < KERNELS; ++k) {
        double times[MAX_ENGINES][SAMPLES];
        for (size_t s = 0; s < SAMPLES; ++s) {
            for (size_t t = 0; t < count; ++t) {
                size_t e = (s + t) % count;
                Kernel *run = engines[e].run[k];
                run(&input, &observed, 0, BLOCK);
                clock_t before = clock();
                for (int r = 0; r < REPEATS; ++r)
                    run(&input, &observed, 0, BLOCK);
                clock_t after = clock();
                if (before == (clock_t)-1 || after == (clock_t)-1 || after <= before || !matches())
                    return 0;
                double elapsed = 1e9 * (after - before) / CLOCKS_PER_SEC / REPEATS / BLOCK;
                size_t pos = s;
                while (pos && times[e][pos - 1] > elapsed) {
                    times[e][pos] = times[e][pos - 1];
                    --pos;
                }
                times[e][pos] = elapsed;
            }
        }
        printf("%-6s", names[k]);
        for (size_t e = 0; e < count; ++e) {
            double median = times[e][SAMPLES / 2];
            printf("  %s %.3f (%.2fx)", engines[e].name, median, times[0][SAMPLES / 2] / median);
        }
        putchar('\n');
    }
    return 1;
}

int main(int argc, char **argv)
{
    count = dispatch(engines);
    printf("native");
    for (size_t e = 0; e < count; ++e)
        printf(" %s", engines[e].name);
    printf(" default=%s\n", engines[count - 1].name);
    int ok = 0;
    if (argc == 1) {
        ok = grid() && bad_records();
    } else if (argc == 2 && !strcmp(argv[1], "--bench")) {
        ok = benchmark();
    } else if (argc == 3 && !strcmp(argv[1], "--cases")) {
        FILE *f = fopen(argv[2], "rb");
        if (!f) {
            perror(argv[2]);
            return EXIT_FAILURE;
        }
        ok = cases(f);
        if (fclose(f))
            ok = 0;
    } else {
        fputs("usage: verify [--bench | --cases file.jsonl]\n", stderr);
    }
    if (!ok)
        fputs("native check failed\n", stderr);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
