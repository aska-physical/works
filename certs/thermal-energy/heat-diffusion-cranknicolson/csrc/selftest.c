#include "heat.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(condition) do { \
    if (!(condition)) { \
        fprintf(stderr, "line %d failed: %s\n", __LINE__, #condition); \
        exit(EXIT_FAILURE); \
    } \
} while (0)

enum { CAPACITY = 512 };

static void invalid_inputs(void)
{
    int64_t u[] = {1, 2, 3, 4}, tmp[] = {5, 6, 7, 8};
    CHECK(!heat_supported(-1) && !heat_supported(4));
    CHECK(heat_supported(HEAT_AUTO) && heat_supported(HEAT_SCALAR));
    CHECK(heat_run(NULL, tmp, 4, 1, 1, 2, 0, 0) == HEAT_INVALID);
    CHECK(heat_run(u, NULL, 4, 1, 1, 2, 0, 0) == HEAT_INVALID);
    CHECK(heat_run(u, u, 4, 1, 1, 2, 0, 0) == HEAT_INVALID);
    CHECK(heat_run(u, u + 1, 2, 1, 1, 2, 0, 0) == HEAT_INVALID);
    CHECK(heat_run(u + 1, u, 2, 1, 1, 2, 0, 0) == HEAT_INVALID);
    CHECK(heat_run(u, tmp, 0, 1, 1, 2, 0, 0) == HEAT_INVALID);
    CHECK(heat_run(u, tmp, 4, 0, 1, 2, 0, 0) == HEAT_INVALID);
    CHECK(heat_run(u, tmp, SIZE_MAX, 2, 1, 2, 0, 0) == HEAT_INVALID);
    CHECK(heat_run(u, tmp, 1, SIZE_MAX, 1, 2, 0, 0) == HEAT_INVALID);
    CHECK(heat_run(u, tmp, 4, 1, 1, 1, 0, 0) == HEAT_INVALID);
    CHECK(heat_run(u, tmp, 4, 1, 1, 4, 0, 0) == HEAT_INVALID);
    CHECK(heat_run(u, tmp, 4, 1, 1, 2, 2, 0) == HEAT_INVALID);
    CHECK(heat_run(u, tmp, 4, 1, 1, 2, 0, -1) == HEAT_INVALID);
    CHECK(heat_run(u, tmp, 4, 1, 1, 2, 0, 4) == HEAT_INVALID);
    for (int isa = HEAT_AVX2; isa <= HEAT_AVX512F; ++isa)
        if (!heat_supported(isa))
            CHECK(heat_run(u, tmp, 4, 1, 1, 2, 0, isa) == HEAT_UNAVAILABLE);
    u[3] = HEAT_LIMIT + 1;
    CHECK(heat_run(u, tmp, 4, 1, 1, 2, 0, 0) == HEAT_INVALID);
    u[3] = INT64_MIN;
    CHECK(heat_run(u, tmp, 4, 1, 0, 2, 0, 0) == HEAT_INVALID);
    CHECK(memcmp(u, (int64_t[]){1, 2, 3, INT64_MIN}, sizeof(u)) == 0);
    CHECK(memcmp(tmp, (int64_t[]){5, 6, 7, 8}, sizeof(tmp)) == 0);
}

/* Accumulate in two unsigned words so even sums outside int64_t are exact. */
struct mass { uint64_t lo, hi; };

static struct mass measure(const int64_t *u, size_t cells, int64_t *lo, int64_t *hi)
{
    struct mass m = {0, 0};
    *lo = *hi = u[0];
    for (size_t i = 0; i < cells; ++i) {
        if (u[i] < *lo) *lo = u[i];
        if (u[i] > *hi) *hi = u[i];
        uint64_t previous = m.lo;
        m.lo += (uint64_t)u[i];
        m.hi += m.lo < previous;
        m.hi -= u[i] < 0;
    }
    return m;
}

/* Reference sweep visits each face once, depositing equal and opposite
 * transfers. For a two-cell periodic axis there are two distinct faces. */
static void exchange(const int64_t *u, int64_t *v, size_t i, size_t j, int d)
{
    int64_t transfer = (u[j] - u[i]) / d;
    v[i] += transfer;
    v[j] -= transfer;
}

static void reference(int64_t *u, size_t w, size_t h, int shift, int bc)
{
    int64_t v[CAPACITY];
    memcpy(v, u, w * h * sizeof(*u));
    for (size_t i = 0; i < w * h; ++i) {
        if (i % w != w - 1)
            exchange(u, v, i, i + 1, 1 << shift);
        else if (bc == HEAT_PERIODIC)
            exchange(u, v, i, i + 1 - w, 1 << shift);
        if (i + w < w * h)
            exchange(u, v, i, i + w, 1 << shift);
        else if (bc == HEAT_PERIODIC)
            exchange(u, v, i, i % w, 1 << shift);
    }
    memcpy(u, v, w * h * sizeof(*u));
}

static void sample(int64_t *u, size_t n, int pattern)
{
    for (size_t i = 0; i < n; ++i) {
        int64_t j = (int64_t)i;
        switch (pattern) {
        case 0: u[i] = (j * (j + 231) % 503 - 246) * 1073741821 + j; break;
        case 1: u[i] = (j * 19 + j * j * 3) % 23 - 11; break;
        case 2: u[i] = j % 2 ? -HEAT_LIMIT : HEAT_LIMIT; break;
        case 3: u[i] = i == n / 2 ? HEAT_LIMIT : 0; break;
        default: u[i] = -HEAT_LIMIT; break;
        }
    }
}

static size_t trajectories, transitions;

static void exercise(size_t w, size_t h, size_t steps, int pattern, int shift, int bc)
{
    int64_t expected[CAPACITY];
    int64_t grids[HEAT_AVX512F + 1][CAPACITY];
    size_t cells = w * h, bytes = cells * sizeof(*expected);
    CHECK(cells <= CAPACITY);
    /* Exact-size allocations expose out-of-bounds tail loads to sanitizers. */
    int64_t *tmp = malloc(bytes), *batch = malloc(bytes);
    CHECK(tmp && batch);
    sample(expected, cells, pattern);
    for (int isa = HEAT_AUTO; isa <= HEAT_AVX512F; ++isa)
        memcpy(grids[isa], expected, bytes);

    int64_t lo, hi;
    struct mass original = measure(expected, cells, &lo, &hi);
    for (size_t k = 0; k < steps; ++k) {
        reference(expected, w, h, shift, bc);
        int64_t next_lo, next_hi;
        struct mass next = measure(expected, cells, &next_lo, &next_hi);
        CHECK(next.lo == original.lo && next.hi == original.hi);
        CHECK(next_lo >= lo && next_hi <= hi);
        lo = next_lo;
        hi = next_hi;
        for (int isa = HEAT_AUTO; isa <= HEAT_AVX512F; ++isa) {
            if (!heat_supported(isa)) continue;
            CHECK(heat_run(grids[isa], tmp, w, h, 1, shift, bc, isa) == HEAT_OK);
            if (memcmp(grids[isa], expected, bytes)) {
                fprintf(stderr, "%zux%zu step=%zu pattern=%d shift=%d bc=%d isa=%d\n",
                        w, h, k + 1, pattern, shift, bc, isa);
                exit(EXIT_FAILURE);
            }
        }
        ++transitions;
    }

    for (int isa = HEAT_AUTO; isa <= HEAT_AVX512F; ++isa) {
        if (!heat_supported(isa)) continue;
        sample(batch, cells, pattern);
        CHECK(heat_run(batch, tmp, w, h, steps, shift, bc, isa) == HEAT_OK);
        CHECK(memcmp(batch, expected, bytes) == 0);
    }
    free(batch);
    free(tmp);
    ++trajectories;
}

int main(void)
{
    invalid_inputs();
    for (int bc = HEAT_NEUMANN; bc <= HEAT_PERIODIC; ++bc) {
        for (int s = 2; s <= 3; ++s) {
            for (size_t w = 1; w <= 35; ++w)
                for (int p = 0; p < 5; ++p) {
                    exercise(w, 1, 5, p, s, bc);
                    exercise(w, 2, 6, p, s, bc);
                    exercise(w, 7, 9, p, s, bc);
                }
            exercise(17, 3, 0, 0, s, bc);
            exercise(65, 1, 4096, 0, s, bc);
            exercise(41, 9, 4096, 3, s, bc);
        }
    }
    printf("native trajectories=%zu transitions=%zu scalar=1 avx2=%d avx512f=%d\n",
           trajectories, transitions, heat_supported(HEAT_AVX2), heat_supported(HEAT_AVX512F));
    return EXIT_SUCCESS;
}
