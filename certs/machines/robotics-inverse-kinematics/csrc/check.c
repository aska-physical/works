/* Standalone native checks for optimized and instrumented builds. */
#include "kinematics.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CHECK(expr) do { \
    if (!(expr)) { \
        fprintf(stderr, "check.c line %d failed: %s\n", __LINE__, #expr); \
        exit(EXIT_FAILURE); \
    } \
} while (0)

static int64_t *words(size_t count)
{
    int64_t *p = count ? calloc(count, sizeof(*p)) : NULL;
    CHECK(p || !count);
    return p;
}

/* Compare against a right-associated homogeneous product, including row 4. */
static void make_chain(size_t n, size_t depth, size_t s, int64_t *links, int64_t *pose)
{
    static const int64_t joint[][4][4] = {
        {{5,0,0,5}, {0,5,0,5}, {0,0,5,-5}, {0,0,0,5}},
        {{3,-4,0,2}, {4,3,0,-5}, {0,0,5,0}, {0,0,0,5}},
        {{5,0,0,-1}, {0,0,5,3}, {0,-5,0,4}, {0,0,0,5}},
        {{-4,0,3,0}, {0,5,0,1}, {-3,0,-4,5}, {0,0,0,5}}
    };
    int64_t t[4][4] = {{1,0,0,0}, {0,1,0,0}, {0,0,1,0}, {0,0,0,1}};
    for (size_t d = depth; d > 0; --d) {
        const int64_t (*x)[4] = joint[s % 4 ? (s + d) % 4 : 0];
        int64_t product[4][4] = {{0}};
        for (size_t r = 0; r < 4; ++r)
            for (size_t c = 0; c < 4; ++c) {
                if (r < 3)
                    links[(12*(d-1) + 4*r+c)*n + s] = x[r][c];
                for (size_t k = 0; k < 4; ++k)
                    product[r][c] += x[r][k] * t[k][c];
            }
        memcpy(t, product, sizeof t);
    }
    for (size_t r = 0; r < 3; ++r)
        for (size_t c = 0; c < 4; ++c)
            pose[(4*r+c)*n + s] = t[r][c];
}

static int exercise(size_t n, size_t depth)
{
    const int64_t limit = KIN_COMPONENT_LIMIT;
    int64_t *links = words(n*12*depth), *jac = words(n*36), *force = words(n*6);
    int64_t *pose = words(n*12), *tau = words(n*6);
    int64_t *expected_pose = words(n*12), *expected_tau = words(n*6);
    for (size_t s = 0; s < n; ++s) {
        make_chain(n, depth, s, links, expected_pose);
        for (size_t i = 0; i < 6; ++i) {
            int64_t f = s % 2 ? -limit : limit;
            force[i*n+s] = f;
            for (size_t j = 0; j < 6; ++j) {
                int64_t entry = s < 2 ? limit : (int64_t)(s + 6*i + j) - 30;
                jac[(6*i+j)*n+s] = entry;
                expected_tau[j*n+s] += f * entry;
            }
        }
    }

    int count = 0;
    for (int isa = KIN_AUTO; isa <= KIN_AVX512F; ++isa) {
        memset(pose, 0x7f, 12*n*sizeof(*pose));
        memset(tau, 0x7f, 6*n*sizeof(*tau));
        int result = kin_run(isa, n, depth, links, jac, force, pose, tau);
        if (!kin_supported(isa)) {
            CHECK(result == KIN_UNSUPPORTED);
            continue;
        }
        CHECK(result == KIN_OK);
        CHECK(memcmp(pose, expected_pose, 12*n*sizeof(*pose)) == 0);
        CHECK(memcmp(tau, expected_tau, 6*n*sizeof(*tau)) == 0);
        ++count;

        int64_t old = force[6*n-1];
        force[6*n-1] = INT64_MIN;
        CHECK(kin_run(isa, n, depth, links, jac, force, pose, tau) == KIN_DOMAIN);
        force[6*n-1] = old;
        if (depth) {
            size_t k = (12*depth - 12)*n + n - 1;
            old = links[k];
            links[k] = 1;
            CHECK(kin_run(isa, n, depth, links, jac, force, pose, tau) == KIN_DOMAIN);
            links[k] = old;
        }
    }
    CHECK(kin_run(KIN_AUTO, n, depth, links, jac, force, pose, pose+1) == KIN_ARGUMENT);
    CHECK(kin_run(KIN_AUTO, SIZE_MAX, depth, links, jac, force, pose, tau) == KIN_ARGUMENT);
    CHECK(kin_run(-1, n, depth, links, jac, force, pose, tau) == KIN_UNSUPPORTED);
    free(expected_tau);
    free(expected_pose);
    free(tau);
    free(pose);
    free(force);
    free(jac);
    free(links);
    return count;
}

int main(void)
{
    int count = 0;
    for (size_t n = 1; n <= 17; ++n)
        for (size_t depth = 0; depth <= KIN_MAX_DEPTH; ++depth)
            count += exercise(n, depth);
    printf("native batch comparisons=%d\n", count);
    return EXIT_SUCCESS;
}
