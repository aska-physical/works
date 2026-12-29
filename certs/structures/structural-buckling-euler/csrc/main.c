#include "beam.h"

#include <ctype.h>
#include <inttypes.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

/* The CLI reuses bounded buffers. The library has no mutable state. */
enum { CAPACITY = 2 * (BEAM_MAX_ELEMENTS + 1) };
_Alignas(64) static int64_t x[CAPACITY], ax[CAPACITY], bx[CAPACITY];
static const char *const names[] = {"scalar", "avx2", "avx512f", "auto"};

static void list(void)
{
    for (int isa = BEAM_SCALAR; isa < BEAM_AUTO; ++isa)
        if (beam_available(isa))
            printf("%s%s", isa ? " " : "", names[isa]);
    putchar('\n');
}

/* Parse decimal tokens without an overflowing library conversion.
 * Return 0 only on clean EOF between records. */
static int integer(int64_t *out)
{
    int c;
    do {
        c = getchar();
    } while (isspace(c));
    if (c == EOF)
        return ferror(stdin) ? -1 : 0;
    const int negative = c == '-';
    if (negative)
        c = getchar();
    if (!isdigit(c))
        return -1;
    int64_t value = 0;
    unsigned digits = 0;
    do {
        const int digit = c - '0';
        if (++digits > 19 || value > (INT64_MAX - digit)/10)
            return -1;
        value = value*10 + digit;
        c = getchar();
    } while (isdigit(c));
    if (c != EOF && !isspace(c))
        return -1;
    *out = negative ? -value : value;
    return 1;
}

static int batch(enum beam_isa isa)
{
    if (!beam_available(isa)) {
        fputs("unavailable instruction set\n", stderr);
        return 1;
    }
    for (;;) {
        int64_t n, p, q;
        const int status = integer(&n);
        if (!status)
            return fflush(stdout) == EOF || ferror(stdout);
        if (status < 0 || n < 1 || n > BEAM_MAX_ELEMENTS ||
            integer(&p) != 1 || integer(&q) != 1)
            break;
        const size_t count = 2*((size_t)n + 1);
        size_t k = 0;
        while (k < count && integer(&x[k]) == 1)
            ++k;
        struct beam_forms s;
        if (k != count || beam_apply(isa, (size_t)n, p, q, x, ax, bx, &s) != BEAM_OK)
            break;
        printf("%" PRId64 " %" PRId64 " %" PRId64, s.numerator, s.denominator, s.margin);
        for (size_t i = 0; i < count; ++i)
            printf(" %" PRId64, ax[i]);
        for (size_t i = 0; i < count; ++i)
            printf(" %" PRId64, bx[i]);
        putchar('\n');
        if (ferror(stdout))
            return 1;
    }
    fputs("invalid or out-of-range input record\n", stderr);
    return 1;
}

/* Independent verifier. Interpolate a cubic w0 + t*z + c*z^2 + d*z^3.
 * Integrating its squared second and first derivatives on [0,1] yields
 * the two integer forms. Even perturbing a DOF by 1, |t|, |c|, |d|
 * stay below 10 * 2^20, so these local expressions fit in int64_t. */
static void integrate(const int64_t v[4], int64_t *a, int64_t *b)
{
    const int64_t t = v[1];
    const int64_t c = 3*(v[2] - v[0]) - 2*t - v[3];
    const int64_t d = 2*(v[0] - v[2]) + t + v[3];
    *a = 4*c*c + 12*c*d + 12*d*d;
    *b = 30*t*t + 60*t*c + 60*t*d + 40*c*c + 90*c*d + 54*d*d;
}

static int verify(size_t n, int64_t p, int64_t q)
{
    static int64_t ra[CAPACITY], rb[CAPACITY];
    const size_t bytes = 2*(n+1)*sizeof(*x);
    memset(ra, 0, bytes);
    memset(rb, 0, bytes);
    int64_t num = 0, den = 0;
    for (size_t j = 0; j < 2*n; j += 2) {
        int64_t v[4], a, b;
        memcpy(v, x+j, sizeof v);
        integrate(v, &a, &b);
        num += a;
        den += b;
        /* Polarization recovers every local product from energies. */
        for (size_t i = 0; i < 4; ++i) {
            int64_t ap, bp, am, bm;
            v[i]++;
            integrate(v, &ap, &bp);
            v[i] -= 2;
            integrate(v, &am, &bm);
            v[i]++;
            if ((ap-am)%4 || (bp-bm)%4)
                return 0;
            ra[j+i] += (ap-am)/4;
            rb[j+i] += (bp-bm)/4;
        }
    }
    /* Two mesh sizes deliberately misalign both output buffers. */
    const size_t offset = n == 31 || n == 32;
    for (int isa = BEAM_SCALAR; isa <= BEAM_AUTO; ++isa) {
        if (!beam_available(isa))
            continue;
        /* Mark untouched lanes before comparing each kernel. */
        memset(ax+offset, 0x5a, bytes);
        memset(bx+offset, 0x5a, bytes);
        struct beam_forms s = {-1, -1, 0};
        if (beam_apply(isa, n, p, q, x, ax+offset, bx+offset, &s) != BEAM_OK ||
            memcmp(ax+offset, ra, bytes) || memcmp(bx+offset, rb, bytes) ||
            s.numerator != num || s.denominator != den || s.margin != q*num-p*den) {
            fprintf(stderr, "mismatch for %s, %zu elements\n", names[isa], n);
            return 0;
        }
    }
    return 1;
}

/* A fixed arithmetic pattern also exercises signed products in the tails. */
static void fixture(size_t n)
{
    for (size_t i = 0; i < 2*(n+1); ++i)
        x[i] = (int64_t)((i*i + 319*i + 31) % 8191) - 4095;
}

static int edge_cases(void)
{
    struct beam_forms s;
    x[0] = x[1] = 0;
    x[2] = 1;
    x[3] = 2;
    /* N=4, D=40. Check both signs and a zero buckling margin. */
    for (int q = 9; q <= 11; ++q)
        if (!verify(1, 1, q) ||
            beam_apply(BEAM_AUTO, 1, 1, q, x, ax, bx, &s) != BEAM_OK ||
            s.margin != 4*q-40)
            return 0;
    if (beam_apply(BEAM_AUTO, 1, INT64_MAX, 1, x, ax, bx, &s) != BEAM_RANGE ||
        beam_apply(BEAM_AUTO, 1, 0, INT64_MAX, x, ax, bx, &s) != BEAM_RANGE ||
        beam_apply(BEAM_AUTO, 0, 0, 1, x, ax, bx, &s) != BEAM_INVALID ||
        beam_apply(BEAM_AUTO, SIZE_MAX, 0, 1, x, ax, bx, &s) != BEAM_INVALID ||
        beam_apply(BEAM_AUTO, 1, -1, 1, x, ax, bx, &s) != BEAM_INVALID ||
        beam_apply(BEAM_AUTO, 1, 0, 0, x, ax, bx, &s) != BEAM_INVALID ||
        beam_apply(BEAM_AUTO, 1, 0, 1, NULL, ax, bx, &s) != BEAM_INVALID ||
        beam_apply(BEAM_AUTO, 1, 0, 1, x, ax, ax, &s) != BEAM_INVALID ||
        beam_apply(BEAM_AUTO+1, 1, 0, 1, x, ax, bx, &s) != BEAM_UNAVAILABLE)
        return 0;
    const int64_t bad[] = {INT64_MIN, INT64_MAX, -BEAM_MAX_INPUT-1, BEAM_MAX_INPUT+1};
    for (size_t i = 0; i < sizeof bad / sizeof bad[0]; ++i) {
        x[3] = bad[i];
        if (beam_apply(BEAM_AUTO, 1, 0, 1, x, ax, bx, &s) != BEAM_RANGE)
            return 0;
    }
    return 1;
}

static int selftest(void)
{
    const size_t sizes[] = {
        1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 15, 16, 17, 31, 32, 33,
        127, 128, 129, 1023, 1024, 1025, BEAM_MAX_ELEMENTS
    };
    const size_t count = sizeof sizes / sizeof sizes[0];
    for (size_t k = 0; k < count; ++k) {
        const size_t n = sizes[k];
        fixture(n);
        if (!verify(n, 7, 19))
            return 1;
        for (size_t i = 0; i <= n; ++i) {
            x[2*i] = (i%2 ? -1 : 1) * BEAM_MAX_INPUT;
            x[2*i+1] = (i%3 ? 1 : -1) * BEAM_MAX_INPUT;
        }
        if (!verify(n, 1, 1))
            return 1;
        for (size_t i = 0; i <= n; ++i) {
            x[2*i] = -BEAM_MAX_INPUT;
            x[2*i+1] = 0;
        }
        if (!verify(n, 1, 1))
            return 1;
        for (size_t i = 0; i <= n; ++i) {
            x[2*i] = 3*(int64_t)i-71;
            x[2*i+1] = 3;
        }
        if (!verify(n, 0, 1))
            return 1;
    }
    if (!edge_cases()) {
        fputs("boundary check failed\n", stderr);
        return 1;
    }
    printf("verified %zu native cases across %zu mesh sizes plus invalid inputs\n",
           4*count+3, count);
    return 0;
}

static int bench(void)
{
    const size_t sizes[] = {255, 4095, BEAM_MAX_ELEMENTS};
    for (size_t i = 0; i < sizeof sizes / sizeof sizes[0]; ++i) {
        const size_t n = sizes[i];
        const size_t repeats = 4194304/(n+1);
        fixture(n);
        if (!verify(n, 7, 19))
            return 1;
        double baseline = 0.0;
        for (int isa = BEAM_SCALAR; isa < BEAM_AUTO; ++isa) {
            if (!beam_available(isa))
                continue;
            struct beam_forms s = {0};
            double seconds[5];
            for (size_t sample = 0; sample < 5; ++sample) {
                const clock_t start = clock();
                for (size_t j = 0; j < repeats; ++j)
                    if (beam_apply(isa, n, 7, 19, x, ax, bx, &s) != BEAM_OK)
                        return 1;
                const clock_t stop = clock();
                if (start == (clock_t)-1 || stop == (clock_t)-1 || stop <= start)
                    return 1;
                const double elapsed = ((double)stop - (double)start)/CLOCKS_PER_SEC;
                size_t j = sample;
                while (j && seconds[j-1] > elapsed) {
                    seconds[j] = seconds[j-1];
                    --j;
                }
                seconds[j] = elapsed;
            }
            if (isa == BEAM_SCALAR)
                baseline = seconds[2];
            const double nodes = (double)((n+1)*repeats);
            printf("elements=%zu %-7s %.2f Mnode/s %.2fx margin=%" PRId64 "\n",
                   n, names[isa], nodes/seconds[2]/1e6, baseline/seconds[2], s.margin);
        }
    }
    return 0;
}

int main(int argc, char **argv)
{
    if (argc == 2) {
        if (!strcmp(argv[1], "list")) {
            list();
            return 0;
        }
        if (!strcmp(argv[1], "selftest"))
            return selftest();
        if (!strcmp(argv[1], "bench"))
            return bench();
    }
    if (argc == 3 && !strcmp(argv[1], "batch"))
        for (int isa = BEAM_SCALAR; isa <= BEAM_AUTO; ++isa)
            if (!strcmp(argv[2], names[isa]))
                return batch(isa);
    fputs("usage: beam list | selftest | bench | batch scalar|avx2|avx512f|auto\n", stderr);
    return 2;
}
