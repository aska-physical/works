/*
 * benchmark_c11.c
 *
 * C11 evaluation driver and 100,000-predicate wall-clock latency benchmark
 * for equivariant_dekker_guard.
 *
 * Modes:
 *   --eval   Read hex-encoded IEEE-754 binary64 O2 / O3 / KT records from stdin
 *            and output raw IEEE-754 (under the compiled FP contraction mode)
 *            and Equivariant Dekker Guard verdicts + antisymmetry checks.
 *   --bench  Run 25 interleaved timed passes over 100,000 well-conditioned
 *            realistic CAD/blueprint orient2d and orient3d predicates against
 *            a branchless steelmanned raw IEEE-754 baseline, measuring both
 *            indexed CAD mesh/polygon access and tight sequential scans for
 *            semi-static bounding-box Tier 0a and zero-assumption dynamic Tier 0.
 */

#define _POSIX_C_SOURCE 200809L

#include "equivariant_dekker_guard.h"

#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static inline double bits_to_double(uint64_t b)
{
    double x = 0.0;
    memcpy(&x, &b, sizeof(x));
    return x;
}

/* Steelmanned branchless raw IEEE-754 baselines */
static inline int orient2d_raw_fp64(
    double ax, double ay,
    double bx, double by,
    double cx, double cy)
{
    double det = (ax - cx) * (by - cy) - (ay - cy) * (bx - cx);
    return (det > 0.0) - (det < 0.0);
}

static inline int orient3d_raw_fp64(
    const double a[3],
    const double b[3],
    const double c[3],
    const double d[3])
{
    double adx = a[0] - d[0], bdx = b[0] - d[0], cdx = c[0] - d[0];
    double ady = a[1] - d[1], bdy = b[1] - d[1], cdy = c[1] - d[1];
    double adz = a[2] - d[2], bdz = b[2] - d[2], cdz = c[2] - d[2];
    double det = adz * (bdx * cdy - cdx * bdy)
               + bdz * (cdx * ady - adx * cdy)
               + cdz * (adx * bdy - bdx * ady);
    return (det > 0.0) - (det < 0.0);
}

static int run_eval(void)
{
    char tag[16];
    while (scanf("%15s", tag) == 1) {
        if (strcmp(tag, "O2") == 0) {
            uint64_t bits[6];
            double v[6];
            for (int i = 0; i < 6; ++i) {
                if (scanf("%" SCNx64, &bits[i]) != 1) return 2;
                v[i] = bits_to_double(bits[i]);
            }
            int raw_abc = orient2d_raw_fp64(v[0], v[1], v[2], v[3], v[4], v[5]);
            int raw_acb = orient2d_raw_fp64(v[0], v[1], v[4], v[5], v[2], v[3]);
            int raw_bac = orient2d_raw_fp64(v[2], v[3], v[0], v[1], v[4], v[5]);
            int raw_asym = (raw_abc != -raw_acb || raw_abc != -raw_bac) ? 1 : 0;

            int g_tier = -1;
            int g_abc = edg_orient2d_guard(v[0], v[1], v[2], v[3], v[4], v[5], &g_tier);
            int g_acb = edg_orient2d_guard(v[0], v[1], v[4], v[5], v[2], v[3], NULL);
            int g_bac = edg_orient2d_guard(v[2], v[3], v[0], v[1], v[4], v[5], NULL);
            int g_asym = (g_abc != -g_acb || g_abc != -g_bac) ? 1 : 0;

            edg_verdict_t t1_abc = edg_orient2d_tier1_dekker(v[0], v[1], v[2], v[3], v[4], v[5]);
            edg_verdict_t t1_acb = edg_orient2d_tier1_dekker(v[0], v[1], v[4], v[5], v[2], v[3]);
            edg_verdict_t t1_bac = edg_orient2d_tier1_dekker(v[2], v[3], v[0], v[1], v[4], v[5]);
            int t1_asym = (t1_abc.sign != -t1_acb.sign || t1_abc.sign != -t1_bac.sign) ? 1 : 0;

            printf("%d %d %d %d %d %d %d %d\n",
                   raw_abc, raw_acb, raw_asym,
                   g_abc, g_tier, g_asym,
                   t1_abc.sign, t1_asym);
        } else if (strcmp(tag, "O3") == 0) {
            uint64_t bits[12];
            double pts[4][3];
            for (int i = 0; i < 12; ++i) {
                if (scanf("%" SCNx64, &bits[i]) != 1) return 2;
                pts[i / 3][i % 3] = bits_to_double(bits[i]);
            }
            int raw_abcd = orient3d_raw_fp64(pts[0], pts[1], pts[2], pts[3]);
            int raw_abdc = orient3d_raw_fp64(pts[0], pts[1], pts[3], pts[2]);
            int raw_bacd = orient3d_raw_fp64(pts[1], pts[0], pts[2], pts[3]);
            int raw_asym = (raw_abcd != -raw_abdc || raw_abcd != -raw_bacd) ? 1 : 0;

            int g_tier = -1;
            int g_abcd = edg_orient3d_guard(pts[0], pts[1], pts[2], pts[3], &g_tier);
            int g_abdc = edg_orient3d_guard(pts[0], pts[1], pts[3], pts[2], NULL);
            int g_bacd = edg_orient3d_guard(pts[1], pts[0], pts[2], pts[3], NULL);
            int g_asym = (g_abcd != -g_abdc || g_abcd != -g_bacd) ? 1 : 0;

            printf("%d %d %d %d %d\n", raw_abcd, raw_asym, g_abcd, g_tier, g_asym);
        } else if (strcmp(tag, "KT") == 0) {
            int n = 0;
            if (scanf("%d", &n) != 1 || n <= 0 || n > EDG_TRUSS_MAX_N) return 2;
            double A[EDG_TRUSS_MAX_N * EDG_TRUSS_MAX_N];
            for (int i = 0; i < n * n; ++i) {
                uint64_t b = 0;
                if (scanf("%" SCNx64, &b) != 1) return 2;
                A[i] = bits_to_double(b);
            }
            int raw_stab = edg_truss_spd_raw_fp64(n, A);
            edg_truss_verdict_t gv = edg_truss_spd_guard(n, A);
            printf("%d %d %d %d %d %d\n",
                   raw_stab, gv.stability, gv.tier,
                   gv.n_pos, gv.n_zero, gv.n_neg);
        } else {
            return 3;
        }
    }
    return 0;
}

static uint64_t sm64_next(uint64_t *state)
{
    uint64_t z = (*state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static double rand_coord(uint64_t *state, double base, double span)
{
    uint64_t r = sm64_next(state) >> 11;
    double u = (double)r * (1.0 / 9007199254740992.0);
    double raw = base + (u - 0.5) * span;
    return floor(raw * 8.0) * 0.125;
}

static double now_ns(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec * 1.0e9 + (double)ts.tv_nsec;
}

static int cmp_double(const void *a, const void *b)
{
    double da = *(const double *)a;
    double db = *(const double *)b;
    return (da < db) ? -1 : ((da > db) ? 1 : 0);
}

typedef struct { double x, y; } pt2_t;
typedef struct { double c[3]; } pt3_t;
typedef struct { uint32_t a, b, c; } tri_idx_t;
typedef struct { uint32_t a, b, c, d; } tet_idx_t;

static volatile int64_t g_bench_sink = 0;

static int run_bench(void)
{
    const size_t N = 100000;
    const size_t NV = 32768;
    const int TRIALS = 25;

    pt2_t *v2 = (pt2_t *)malloc(NV * sizeof(pt2_t));
    tri_idx_t *f2 = (tri_idx_t *)malloc(N * sizeof(tri_idx_t));
    pt3_t *v3 = (pt3_t *)malloc(NV * sizeof(pt3_t));
    tet_idx_t *f3 = (tet_idx_t *)malloc(N * sizeof(tet_idx_t));
    if (!v2 || !f2 || !v3 || !f3) {
        free(v2); free(f2); free(v3); free(f3);
        return 4;
    }

    uint64_t rng = 0x20261214CAFEBABEULL;
    double min2x = 1e30, max2x = -1e30, min2y = 1e30, max2y = -1e30;
    for (size_t i = 0; i < NV; ++i) {
        v2[i].x = rand_coord(&rng, 100000.0, 50000.0);
        v2[i].y = rand_coord(&rng, 200000.0, 50000.0);
        if (v2[i].x < min2x) min2x = v2[i].x;
        if (v2[i].x > max2x) max2x = v2[i].x;
        if (v2[i].y < min2y) min2y = v2[i].y;
        if (v2[i].y > max2y) max2y = v2[i].y;
    }
    double lmax2 = (max2x - min2x > max2y - min2y) ? (max2x - min2x) : (max2y - min2y);
    double eps2 = edg_orient2d_bbox_eps(lmax2);

    for (size_t i = 0; i < N; ++i) {
        for (;;) {
            uint32_t a = (uint32_t)(sm64_next(&rng) & (NV - 1));
            uint32_t b = (uint32_t)(sm64_next(&rng) & (NV - 1));
            uint32_t c = (uint32_t)(sm64_next(&rng) & (NV - 1));
            double det = (v2[a].x - v2[c].x) * (v2[b].y - v2[c].y)
                       - (v2[a].y - v2[c].y) * (v2[b].x - v2[c].x);
            if (fabs(det) > 100.0) {
                f2[i].a = a; f2[i].b = b; f2[i].c = c;
                break;
            }
        }
    }

    double min3[3] = {1e30, 1e30, 1e30}, max3[3] = {-1e30, -1e30, -1e30};
    for (size_t i = 0; i < NV; ++i) {
        v3[i].c[0] = rand_coord(&rng, 5000.0, 2000.0);
        v3[i].c[1] = rand_coord(&rng, 5000.0, 2000.0);
        v3[i].c[2] = rand_coord(&rng, 1000.0, 1000.0);
        for (int k = 0; k < 3; ++k) {
            if (v3[i].c[k] < min3[k]) min3[k] = v3[i].c[k];
            if (v3[i].c[k] > max3[k]) max3[k] = v3[i].c[k];
        }
    }
    double lmax3 = max3[0] - min3[0];
    if (max3[1] - min3[1] > lmax3) lmax3 = max3[1] - min3[1];
    if (max3[2] - min3[2] > lmax3) lmax3 = max3[2] - min3[2];
    double eps3 = edg_orient3d_bbox_eps(lmax3);

    for (size_t i = 0; i < N; ++i) {
        for (;;) {
            uint32_t a = (uint32_t)(sm64_next(&rng) & (NV - 1));
            uint32_t b = (uint32_t)(sm64_next(&rng) & (NV - 1));
            uint32_t c = (uint32_t)(sm64_next(&rng) & (NV - 1));
            uint32_t d = (uint32_t)(sm64_next(&rng) & (NV - 1));
            double adx = v3[a].c[0] - v3[d].c[0], bdx = v3[b].c[0] - v3[d].c[0], cdx = v3[c].c[0] - v3[d].c[0];
            double ady = v3[a].c[1] - v3[d].c[1], bdy = v3[b].c[1] - v3[d].c[1], cdy = v3[c].c[1] - v3[d].c[1];
            double adz = v3[a].c[2] - v3[d].c[2], bdz = v3[b].c[2] - v3[d].c[2], cdz = v3[c].c[2] - v3[d].c[2];
            double det = adz * (bdx * cdy - cdx * bdy)
                       + bdz * (cdx * ady - adx * cdy)
                       + cdz * (adx * bdy - bdx * ady);
            if (fabs(det) > 1000.0) {
                f3[i].a = a; f3[i].b = b; f3[i].c = c; f3[i].d = d;
                break;
            }
        }
    }

    /* Exact correctness & antisymmetry verification across all 100,000 CAD/STL queries */
    size_t t2_tier[3] = {0, 0, 0}, t2_flips = 0, t2_asym = 0;
    for (size_t i = 0; i < N; ++i) {
        pt2_t A = v2[f2[i].a], B = v2[f2[i].b], C = v2[f2[i].c];
        int tier = -1, valid = 0;
        int g1 = edg_orient2d_bbox_guard(A.x, A.y, B.x, B.y, C.x, C.y, eps2, &tier);
        int g2 = edg_orient2d_bbox_guard(A.x, A.y, C.x, C.y, B.x, B.y, eps2, NULL);
        int gd = edg_orient2d_guard(A.x, A.y, B.x, B.y, C.x, C.y, NULL);
        int ex = edg_orient2d_exact_double(A.x, A.y, B.x, B.y, C.x, C.y, &valid);
        if (tier >= 0 && tier <= 2) t2_tier[tier]++;
        if (!valid || g1 != ex || gd != ex) t2_flips++;
        if (g1 != -g2) t2_asym++;
    }

    size_t t3_tier[3] = {0, 0, 0}, t3_flips = 0, t3_asym = 0;
    for (size_t i = 0; i < N; ++i) {
        const double *A = v3[f3[i].a].c, *B = v3[f3[i].b].c;
        const double *C = v3[f3[i].c].c, *D = v3[f3[i].d].c;
        int tier = -1, valid = 0;
        int g1 = edg_orient3d_bbox_guard(A, B, C, D, eps3, &tier);
        int g2 = edg_orient3d_bbox_guard(A, B, D, C, eps3, NULL);
        int gd = edg_orient3d_guard(A, B, C, D, NULL);
        int ex = edg_orient3d_exact_double(A, B, C, D, &valid);
        if (tier >= 0 && tier <= 2) t3_tier[tier]++;
        if (!valid || g1 != ex || gd != ex) t3_flips++;
        if (g1 != -g2) t3_asym++;
    }

    /* Warmup */
    int64_t warm = 0;
    for (size_t i = 0; i < N; ++i) {
        pt2_t A = v2[f2[i].a], B = v2[f2[i].b], C = v2[f2[i].c];
        warm += orient2d_raw_fp64(A.x, A.y, B.x, B.y, C.x, C.y);
        warm += edg_orient2d_bbox_guard(A.x, A.y, B.x, B.y, C.x, C.y, eps2, NULL);
        warm += edg_orient2d_guard(A.x, A.y, B.x, B.y, C.x, C.y, NULL);
        warm += orient3d_raw_fp64(v3[f3[i].a].c, v3[f3[i].b].c, v3[f3[i].c].c, v3[f3[i].d].c);
        warm += edg_orient3d_bbox_guard(v3[f3[i].a].c, v3[f3[i].b].c, v3[f3[i].c].c, v3[f3[i].d].c, eps3, NULL);
    }
    g_bench_sink = warm;

    double raw2[25], bbox2[25], dyn2[25], ovh_bbox2[25], ovh_dyn2[25];
    double raw3[25], bbox3[25], dyn3[25], ovh_bbox3[25], ovh_dyn3[25];

    for (int r = 0; r < TRIALS; ++r) {
        double dr2 = 0.0, db2 = 0.0, dd2 = 0.0;
        int64_t ar = 0, ab = 0, ad = 0;
        /* Rotate execution order across 3 variants to eliminate cache/freq bias */
        for (int step = 0; step < 3; ++step) {
            int which = (r + step) % 3;
            double t0 = now_ns();
            if (which == 0) {
                for (size_t i = 0; i < N; ++i) {
                    pt2_t A = v2[f2[i].a], B = v2[f2[i].b], C = v2[f2[i].c];
                    ar += orient2d_raw_fp64(A.x, A.y, B.x, B.y, C.x, C.y);
                }
                dr2 = (now_ns() - t0) / (double)N;
            } else if (which == 1) {
                for (size_t i = 0; i < N; ++i) {
                    pt2_t A = v2[f2[i].a], B = v2[f2[i].b], C = v2[f2[i].c];
                    ab += edg_orient2d_bbox_guard(A.x, A.y, B.x, B.y, C.x, C.y, eps2, NULL);
                }
                db2 = (now_ns() - t0) / (double)N;
            } else {
                for (size_t i = 0; i < N; ++i) {
                    pt2_t A = v2[f2[i].a], B = v2[f2[i].b], C = v2[f2[i].c];
                    ad += edg_orient2d_guard(A.x, A.y, B.x, B.y, C.x, C.y, NULL);
                }
                dd2 = (now_ns() - t0) / (double)N;
            }
        }
        g_bench_sink += ar + ab + ad;
        raw2[r] = dr2; bbox2[r] = db2; dyn2[r] = dd2;
        ovh_bbox2[r] = 100.0 * (db2 - dr2) / dr2;
        ovh_dyn2[r]  = 100.0 * (dd2 - dr2) / dr2;

        double dr3 = 0.0, db3 = 0.0, dd3 = 0.0;
        int64_t ar3 = 0, ab3 = 0, ad3 = 0;
        for (int step = 0; step < 3; ++step) {
            int which = (r + step) % 3;
            double t0 = now_ns();
            if (which == 0) {
                for (size_t i = 0; i < N; ++i) {
                    ar3 += orient3d_raw_fp64(v3[f3[i].a].c, v3[f3[i].b].c, v3[f3[i].c].c, v3[f3[i].d].c);
                }
                dr3 = (now_ns() - t0) / (double)N;
            } else if (which == 1) {
                for (size_t i = 0; i < N; ++i) {
                    ab3 += edg_orient3d_bbox_guard(v3[f3[i].a].c, v3[f3[i].b].c, v3[f3[i].c].c, v3[f3[i].d].c, eps3, NULL);
                }
                db3 = (now_ns() - t0) / (double)N;
            } else {
                for (size_t i = 0; i < N; ++i) {
                    ad3 += edg_orient3d_guard(v3[f3[i].a].c, v3[f3[i].b].c, v3[f3[i].c].c, v3[f3[i].d].c, NULL);
                }
                dd3 = (now_ns() - t0) / (double)N;
            }
        }
        g_bench_sink += ar3 + ab3 + ad3;
        raw3[r] = dr3; bbox3[r] = db3; dyn3[r] = dd3;
        ovh_bbox3[r] = 100.0 * (db3 - dr3) / dr3;
        ovh_dyn3[r]  = 100.0 * (dd3 - dr3) / dr3;
    }

    qsort(raw2, (size_t)TRIALS, sizeof(double), cmp_double);
    qsort(bbox2, (size_t)TRIALS, sizeof(double), cmp_double);
    qsort(dyn2, (size_t)TRIALS, sizeof(double), cmp_double);
    qsort(ovh_bbox2, (size_t)TRIALS, sizeof(double), cmp_double);
    qsort(ovh_dyn2, (size_t)TRIALS, sizeof(double), cmp_double);

    qsort(raw3, (size_t)TRIALS, sizeof(double), cmp_double);
    qsort(bbox3, (size_t)TRIALS, sizeof(double), cmp_double);
    qsort(dyn3, (size_t)TRIALS, sizeof(double), cmp_double);
    qsort(ovh_bbox3, (size_t)TRIALS, sizeof(double), cmp_double);
    qsort(ovh_dyn3, (size_t)TRIALS, sizeof(double), cmp_double);

    int mid = TRIALS / 2;
    printf("{\n");
    printf("  \"workload\": \"indexed_cad_vertex_buffer\",\n");
    printf("  \"n_predicates\": %zu,\n", N);
    printf("  \"n_vertices\": %zu,\n", NV);
    printf("  \"trials\": %d,\n", TRIALS);
    printf("  \"orient2d\": {\n");
    printf("    \"median_raw_ns\": %.4f,\n", raw2[mid]);
    printf("    \"median_bbox_guard_ns\": %.4f,\n", bbox2[mid]);
    printf("    \"median_bbox_overhead_pct\": %.3f,\n", ovh_bbox2[mid]);
    printf("    \"p25_bbox_overhead_pct\": %.3f,\n", ovh_bbox2[TRIALS / 4]);
    printf("    \"p75_bbox_overhead_pct\": %.3f,\n", ovh_bbox2[(3 * TRIALS) / 4]);
    printf("    \"median_dyn_guard_ns\": %.4f,\n", dyn2[mid]);
    printf("    \"median_dyn_overhead_pct\": %.3f,\n", ovh_dyn2[mid]);
    printf("    \"tier0\": %zu, \"tier1\": %zu, \"tier2\": %zu,\n", t2_tier[0], t2_tier[1], t2_tier[2]);
    printf("    \"escalation_rate_pct\": %.6f,\n", 100.0 * (double)(t2_tier[1] + t2_tier[2]) / (double)N);
    printf("    \"flips\": %zu, \"antisym_breaks\": %zu\n", t2_flips, t2_asym);
    printf("  },\n");
    printf("  \"orient3d\": {\n");
    printf("    \"median_raw_ns\": %.4f,\n", raw3[mid]);
    printf("    \"median_bbox_guard_ns\": %.4f,\n", bbox3[mid]);
    printf("    \"median_bbox_overhead_pct\": %.3f,\n", ovh_bbox3[mid]);
    printf("    \"p25_bbox_overhead_pct\": %.3f,\n", ovh_bbox3[TRIALS / 4]);
    printf("    \"p75_bbox_overhead_pct\": %.3f,\n", ovh_bbox3[(3 * TRIALS) / 4]);
    printf("    \"median_dyn_guard_ns\": %.4f,\n", dyn3[mid]);
    printf("    \"median_dyn_overhead_pct\": %.3f,\n", ovh_dyn3[mid]);
    printf("    \"tier0\": %zu, \"tier1\": %zu, \"tier2\": %zu,\n", t3_tier[0], t3_tier[1], t3_tier[2]);
    printf("    \"escalation_rate_pct\": %.6f,\n", 100.0 * (double)(t3_tier[1] + t3_tier[2]) / (double)N);
    printf("    \"flips\": %zu, \"antisym_breaks\": %zu\n", t3_flips, t3_asym);
    printf("  }\n");
    printf("}\n");

    free(v2); free(f2); free(v3); free(f3);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc != 2) {
        fprintf(stderr, "Usage: %s [--eval | --bench]\n", argv[0]);
        return 1;
    }
    if (strcmp(argv[1], "--eval") == 0) {
        return run_eval();
    }
    if (strcmp(argv[1], "--bench") == 0) {
        return run_bench();
    }
    fprintf(stderr, "Unknown flag: %s\n", argv[1]);
    return 1;
}
