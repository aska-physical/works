/* Independent exact check of one discrete time step per line. */
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

enum { CELLS = 256, FIELDS = 6 + 2 * CELLS, LINE_BYTES = 41 * FIELDS };
enum method { FTCS, BE, CN };
static const int64_t bound = 1000000000;

typedef struct {
    int64_t p, q;
} fraction;

static int64_t gcd(int64_t a, int64_t b)
{
    while (b) {
        int64_t r = a % b;
        a = b;
        b = r;
    }
    return a;
}

/* Consume a canonical unsigned decimal, leaving any separator for the caller. */
static bool decimal(const char **cursor, int64_t *value)
{
    const char *s = *cursor;
    if (*s < '0' || *s > '9')
        return false;
    int64_t x = *s++ - '0';
    if (x != 0) {
        while (*s >= '0' && *s <= '9') {
            int digit = *s++ - '0';
            if (x > (INT64_MAX - digit) / 10)
                return false;
            x = 10 * x + digit;
        }
    }
    *value = x;
    *cursor = s;
    return true;
}

static bool rational(const char *s, fraction *v)
{
    bool negative = *s == '-';
    if (negative)
        ++s;
    if (!decimal(&s, &v->p) || (negative && !v->p))
        return false;
    v->q = 1;
    if (*s == '/') {
        ++s;
        if (!decimal(&s, &v->q) || v->q < 2 || gcd(v->p, v->q) != 1)
            return false;
    }
    if (negative)
        v->p = -v->p;
    return *s == '\0';
}

/* Lift a whole group to its least common denominator. Zero signals rejection. */
static int64_t lift(char **fields, int n, int64_t *out)
{
    fraction v[2 * CELLS];
    int64_t d = 1;
    for (int i = 0; i < n; ++i) {
        if (!rational(fields[i], &v[i]))
            return 0;
        int64_t factor = v[i].q / gcd(d, v[i].q);
        if (d > INT64_MAX / factor)
            return 0;
        d *= factor;
    }
    for (int i = 0; i < n; ++i) {
        int64_t factor = d / v[i].q;
        int64_t limit = bound / factor;
        if (v[i].p < -limit || v[i].p > limit)
            return 0;
        out[i] = v[i].p * factor;
    }
    return d;
}

static int dimension(const char *s)
{
    int64_t x;
    if (!decimal(&s, &x) || *s || x < 1 || x > CELLS)
        return 0;
    return (int)x;
}

static int split(char *line, char **fields)
{
    int n = 0;
    while (line) {
        if (!*line || *line == ' ' || n == FIELDS)
            return 0;
        fields[n++] = line;
        line = strchr(line, ' ');
        if (line)
            *line++ = '\0';
    }
    return n;
}

/* The CFL bound makes the right side a D-scaled convex combination.
   Missing Neumann neighbors use the boundary cell itself. */
static bool explicit_rows(const int64_t *u, const int64_t *v, int w, int h,
                          bool periodic, int64_t x, int64_t y, int64_t d)
{
    int n = w * h;
    for (int i = 0; i < n; ++i) {
        int left  = i % w ? i - 1 : (periodic ? i + w - 1 : i);
        int right = i % w < w - 1 ? i + 1 : (periodic ? i - w + 1 : i);
        int up    = i >= w ? i - w : (periodic ? i + n - w : i);
        int down  = i + w < n ? i + w : (periodic ? i - n + w : i);
        int64_t rhs = (d - 2 * (x + y)) * u[i]
                    + x * (u[left] + u[right]) + y * (u[up] + u[down]);
        if (d * v[i] != rhs)
            return false;
    }
    return true;
}

static int64_t neighbors(const int64_t *u, int i, int n)
{
    return (i > 0 ? u[i - 1] : 0) + (i + 1 < n ? u[i + 1] : 0);
}

/* Check A v = B u directly. A has off-diagonal -x and strict row margin
   'base'. Each side has magnitude at most 6 * bound^2. Compare without
   subtraction, since their difference could exceed the signed range. */
static bool implicit_rows(const int64_t *u, const int64_t *v, int n, bool cn,
                          int64_t x, int64_t d, bool *dmp)
{
    int64_t base = cn ? 2 * d : d;
    int64_t b = cn ? x : 0;
    for (int i = 0; i < n; ++i) {
        int degree = (i > 0) + (i + 1 < n);
        int64_t diag_a = base + degree * x;
        int64_t diag_b = base - degree * b;
        if (x <= 0 || diag_a <= degree * x)
            return false;
        if (diag_b < 0)
            *dmp = false;
        int64_t lhs = diag_a * v[i] - x * neighbors(v, i, n);
        int64_t rhs = diag_b * u[i] + b * neighbors(u, i, n);
        if (lhs != rhs)
            return false;
    }
    return true;
}

static const char *invariants(const int64_t *u, const int64_t *v, int n, bool dmp)
{
    int64_t lo = u[0], hi = u[0], residual = 0, before = 0, after = 0;
    for (int i = 0; i < n; ++i) {
        if (u[i] < lo)
            lo = u[i];
        if (u[i] > hi)
            hi = u[i];
        residual += v[i] - u[i];
        int64_t uu = u[i] * u[i], vv = v[i] * v[i];
        if (before > INT64_MAX - uu || after > INT64_MAX - vv)
            return "energy out of range";
        before += uu;
        after += vv;
    }
    if (residual)
        return "mass changed";
    if (after > before)
        return "energy increased";
    if (dmp) {
        for (int i = 0; i < n; ++i)
            if (v[i] < lo || v[i] > hi)
                return "maximum principle violated";
    }
    return NULL;
}

static const char *check(char *line)
{
    char *f[FIELDS];
    int count = split(line, f);
    if (count < 8)
        return "invalid field list";
    enum method method;
    if (!strcmp(f[0], "ftcs"))
        method = FTCS;
    else if (!strcmp(f[0], "be"))
        method = BE;
    else if (!strcmp(f[0], "cn"))
        method = CN;
    else
        return "unknown method";
    bool periodic = !strcmp(f[1], "periodic");
    if (!periodic && strcmp(f[1], "neumann"))
        return "unknown boundary";
    int w = dimension(f[2]), h = dimension(f[3]), n = w * h;
    if (!n || n > CELLS || count != 6 + 2 * n)
        return "invalid shape or field count";
    int64_t rates[2], grid[2 * CELLS];
    int64_t d = lift(f + 4, 2, rates);
    if (!d || d > bound || !lift(f + 6, 2 * n, grid))
        return "noncanonical or out-of-range rational";
    int64_t x = rates[0], y = rates[1];
    if (x < 0 || y < 0 || (h == 1 && y))
        return "invalid diffusion rate";
    const int64_t *u = grid, *v = grid + n;
    bool dmp = true;
    if (method == FTCS) {
        if (2 * (x + y) > d)
            return "CFL bound exceeded";
        if (!explicit_rows(u, v, w, h, periodic, x, y, d))
            return "nonzero explicit residual";
    } else {
        if (periodic || h != 1 || !x)
            return "invalid implicit problem";
        if (!implicit_rows(u, v, n, method == CN, x, d, &dmp))
            return "invalid implicit row";
    }
    return invariants(u, v, n, dmp);
}

static int verify(FILE *stream)
{
    char line[LINE_BYTES + 1];
    size_t used = 0, count = 0;
    int ch;
    while ((ch = getc(stream)) != EOF) {
        if (ch != '\n') {
            if (ch < ' ' || ch > '~' || used == LINE_BYTES) {
                fprintf(stderr, "line %zu: invalid byte or length\n", count + 1);
                return 1;
            }
            line[used++] = (char)ch;
            continue;
        }
        line[used] = '\0';
        const char *error = check(line);
        if (error) {
            fprintf(stderr, "line %zu: %s\n", count + 1, error);
            return 1;
        }
        ++count;
        used = 0;
    }
    if (ferror(stream)) {
        fputs("read failed\n", stderr);
        return 2;
    }
    if (!count || used) {
        fputs("expected nonempty LF-terminated records\n", stderr);
        return 1;
    }
    printf("verified %zu records\n", count);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc != 2) {
        fputs("usage: verify FILE|-\n", stderr);
        return 2;
    }
    if (!strcmp(argv[1], "-"))
        return verify(stdin);
    FILE *stream = fopen(argv[1], "rb");
    if (!stream) {
        perror(argv[1]);
        return 2;
    }
    int result = verify(stream);
    if (fclose(stream) != 0) {
        perror(argv[1]);
        return 2;
    }
    return result;
}
