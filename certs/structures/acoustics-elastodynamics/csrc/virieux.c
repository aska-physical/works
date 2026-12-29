#include "virieux.h"

#if !defined(EV_SCALAR_ONLY) && (defined(__i386__) || defined(__x86_64__)) && \
    (defined(__GNUC__) || defined(__clang__))
#define EV_SIMD 1
#include <immintrin.h>
#endif

typedef struct {
    size_t nx, ny;
    int32_t *vx, *vy, *xx, *yy, *xy;
    int32_t a, b, c, k;
    int32_t vlim, slim;
} grid;

typedef struct {
    size_t base, prev, next;
} row;

static inline row rows(const grid *g, size_t y)
{
    return (row){
        y * g->nx,
        (y ? y - 1 : g->ny - 1) * g->nx,
        (y + 1 == g->ny ? 0 : y + 1) * g->nx
    };
}

static inline int outside(int32_t value, int32_t limit)
{
    return value < -limit || value > limit;
}

/* Offset by an exact multiple of 256 to keep C division equivalent to floor. */
static inline int32_t scale(int32_t numerator)
{
    return (int32_t)(((int64_t)numerator - INT32_MIN) / 256) + INT32_MIN / 256;
}

static inline int velocity(const grid *g, row r, size_t x)
{
    const size_t i = r.base + x;
    const size_t left = x ? i - 1 : r.base + g->nx - 1;
    const size_t right = x + 1 == g->nx ? r.base : i + 1;
    const int32_t fx = (g->xx[right] - g->xx[i]) + (g->xy[i] - g->xy[r.prev + x]);
    const int32_t fy = (g->xy[i] - g->xy[left]) + (g->yy[r.next + x] - g->yy[i]);
    g->vx[i] += scale(g->a * fx);
    g->vy[i] += scale(g->a * fy);
    return outside(g->vx[i], g->vlim) | outside(g->vy[i], g->vlim);
}

static inline int stress(const grid *g, row r, size_t x)
{
    const size_t i = r.base + x;
    const size_t left = x ? i - 1 : r.base + g->nx - 1;
    const size_t right = x + 1 == g->nx ? r.base : i + 1;
    const int32_t dx = g->vx[i] - g->vx[left];
    const int32_t dy = g->vy[i] - g->vy[r.prev + x];
    const int32_t shear = (g->vx[r.next + x] - g->vx[i]) + (g->vy[right] - g->vy[i]);
    g->xx[i] += scale(g->k * dx + g->b * dy);
    g->yy[i] += scale(g->b * dx + g->k * dy);
    g->xy[i] += scale(g->c * shear);
    return outside(g->xx[i], g->slim) | outside(g->yy[i], g->slim) |
           outside(g->xy[i], g->slim);
}

static int scalar(const grid *g, size_t steps)
{
    for (size_t t = 0; t < steps; ++t) {
        int bad = 0;
        for (size_t y = 0; y < g->ny; ++y) {
            const row r = rows(g, y);
            for (size_t x = 0; x < g->nx; ++x)
                bad |= velocity(g, r, x);
        }
        if (bad)
            return EV_RANGE;
        for (size_t y = 0; y < g->ny; ++y) {
            const row r = rows(g, y);
            for (size_t x = 0; x < g->nx; ++x)
                bad |= stress(g, r, x);
        }
        if (bad)
            return EV_RANGE;
    }
    return EV_OK;
}

#ifdef EV_SIMD
#define EV_WIDTH 8
#include "virieux_simd.h"
#undef EV_WIDTH
#define EV_WIDTH 16
#include "virieux_simd.h"
#undef EV_WIDTH
#endif

unsigned ev_paths(void)
{
    unsigned paths = EV_SCALAR;
#ifdef EV_SIMD
    if (__builtin_cpu_supports("avx2"))
        paths |= EV_AVX2;
    if (__builtin_cpu_supports("avx512f"))
        paths |= EV_AVX512F;
#endif
    return paths;
}

int ev_run(int32_t *fields, size_t nx, size_t ny, size_t steps,
           int32_t a, int32_t b, int32_t c, int path)
{
    if (!fields || !nx || !ny || nx > SIZE_MAX / (5 * sizeof(*fields)) / ny)
        return EV_ARGUMENT;
    if (path != EV_SCALAR && path != EV_AVX2 && path != EV_AVX512F)
        return EV_PATH;
    if (!(ev_paths() & (unsigned)path))
        return EV_PATH;
    if (a <= 0 || c <= 0 || 3 * (int64_t)b + 2 * (int64_t)c <= 0)
        return EV_MATERIAL;

    /* Guard k before multiplying even for extreme signed inputs. */
    const int64_t k = b + 2 * (int64_t)c;
    if (k >= 32768 || 2 * k * a >= 65536)
        return EV_CFL;

    /*
     * The bounds imply 0 < a,k < 32768 and c, |b| < k.
     * At magnitudes V,S the velocity numerators are at most 4*a*S.
     * Stress numerators are at most 2*(k+|b|)*V since k+|b| >= 2*c.
     * Both input bounds are <= INT32_MAX/4. Each scaled increment
     * has magnitude <= 2^23, so the addition itself always fits.
     */
    const size_t n = nx * ny;
    const grid g = {
        nx, ny, fields, fields + n, fields + 2 * n, fields + 3 * n, fields + 4 * n,
        a, b, c, (int32_t)k,
        INT32_MAX / (2 * ((int32_t)k + (b < 0 ? -b : b))),
        INT32_MAX / (4 * a)
    };

    int bad = 0;
    for (size_t i = 0; i < 2 * n; ++i)
        bad |= outside(fields[i], g.vlim);
    for (size_t i = 2 * n; i < 5 * n; ++i)
        bad |= outside(fields[i], g.slim);
    if (bad)
        return EV_RANGE;
#ifdef EV_SIMD
    if (path == EV_AVX2)
        return avx2(&g, steps);
    if (path == EV_AVX512F)
        return avx512f(&g, steps);
#endif
    return scalar(&g, steps);
}
