/*
 * equivariant_dekker_guard.h
 *
 * Three-tier Wilkinson-tube sign-stability and FMA-equivariant Dekker guard
 * for 2D/3D computational geometry predicates (orient2d, orient3d, det2x2)
 * and symmetric structural tangent-stiffness (K_T) buckling inertia.
 *
 * Tier 0: Fast IEEE-754 binary64 with rigorous Wilkinson-tube error bound.
 * Tier 1: Canonical lexicographic ordering + FMA-equivariant Dekker TwoProd /
 *         Knuth TwoSum double-double arithmetic (exact permutation antisymmetry
 *         even under -O3 -ffp-contract=fast).
 * Tier 2: Exact stack-allocated multi-word integer arithmetic over exact
 *         IEEE-754 dyadic mantissa/exponent decoding (zero heap allocation).
 *
 * Prior art: Shewchuk (1997) adaptive geometric predicates; Dekker (1971) and
 * Ogita-Rump-Oishi (2005) error-free transformations; Higham (2002) backward
 * error analysis; Bareiss (1968) fraction-free elimination.
 */

#ifndef EQUIVARIANT_DEKKER_GUARD_H
#define EQUIVARIANT_DEKKER_GUARD_H

#include <math.h>
#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Status / tier indicators */
#define EDG_TIER_FAST     0
#define EDG_TIER_DEKKER   1
#define EDG_TIER_EXACT    2
#define EDG_TIER_INVALID (-1)

/* Maximum supported truss K_T matrix dimension in stack-allocated exact Tier 2 */
#define EDG_TRUSS_MAX_N   8

/*
 * Rigorous Tier 0 Wilkinson-tube error-bound constants (valid under both
 * -ffp-contract=off and -ffp-contract=fast for IEEE-754 binary64, u = 2^-53):
 *   orient2d: 5 * 2^-53 = 5.551115123125783e-16
 *   orient3d: 10 * 2^-53 = 1.1102230246251565e-15
 *   det2x2:   4 * 2^-53 = 4.440892098500626e-16
 */
#define EDG_ORIENT2D_ERRBOUND_T0  5.551115123125783e-16
#define EDG_ORIENT2D_UNDERFLOW_T0 1.0e-290

#define EDG_ORIENT3D_ERRBOUND_T0  1.1102230246251565e-15
#define EDG_ORIENT3D_UNDERFLOW_T0 1.0e-270

#define EDG_DET2X2_ERRBOUND_T0    4.440892098500626e-16
#define EDG_DET2X2_UNDERFLOW_T0   1.0e-290

#if defined(__GNUC__) || defined(__clang__)
#define EDG_UNLIKELY(x) __builtin_expect(!!(x), 0)
#define EDG_COLD __attribute__((cold, noinline))
#else
#define EDG_UNLIKELY(x) (x)
#define EDG_COLD
#endif

typedef struct {
    int sign; /* -1, 0, or +1 (0 on invalid) */
    int tier; /* EDG_TIER_FAST, EDG_TIER_DEKKER, EDG_TIER_EXACT, or EDG_TIER_INVALID */
} edg_verdict_t;

typedef struct {
    int n_pos;     /* exact positive inertia on Tier 2; n on Tier 0 SPD; 0 on Tier 0 fast buckling */
    int n_zero;    /* exact zero inertia on Tier 2; 0 on Tier 0 */
    int n_neg;     /* exact negative inertia on Tier 2; >=1 lower-bound witness on Tier 0 buckling */
    int stability; /* +1 SPD (stable), 0 PSD singular (critical), -1 indefinite/neg (buckling) */
    int tier;      /* EDG_TIER_FAST, EDG_TIER_EXACT, or EDG_TIER_INVALID */
} edg_truss_verdict_t;

/* Out-of-line Tier 1 (FMA-equivariant Dekker) + Tier 2 (Exact multi-word) slow paths */
EDG_COLD int edg_orient2d_escalate(
    double ax, double ay,
    double bx, double by,
    double cx, double cy,
    int *tier_out);

EDG_COLD int edg_orient3d_escalate(
    const double a[3],
    const double b[3],
    const double c[3],
    const double d[3],
    int *tier_out);

EDG_COLD int edg_det2x2_escalate(
    double a, double b,
    double c, double d,
    int *tier_out);

EDG_COLD int edg_orient2d_bbox_fallback(
    double ax, double ay,
    double bx, double by,
    double cx, double cy,
    int *tier_out);

EDG_COLD int edg_orient3d_bbox_fallback(
    const double a[3],
    const double b[3],
    const double c[3],
    const double d[3],
    int *tier_out);

/* Standalone Tier 1 FMA-equivariant Dekker predicates (exact permutation antisymmetry) */
edg_verdict_t edg_det2x2_tier1_dekker(double a, double b, double c, double d);
edg_verdict_t edg_orient2d_tier1_dekker(
    double ax, double ay,
    double bx, double by,
    double cx, double cy);

/* Exact Tier 2 entrypoints (direct stack-allocated multi-word integer arithmetic) */
int edg_orient2d_exact_double(
    double ax, double ay,
    double bx, double by,
    double cx, double cy,
    int *valid_out);

int edg_orient3d_exact_double(
    const double a[3],
    const double b[3],
    const double c[3],
    const double d[3],
    int *valid_out);

/* Inline Tier 0 fast path for orient2d (zero sorting overhead outside tube) */
static inline int edg_orient2d_guard(
    double ax, double ay,
    double bx, double by,
    double cx, double cy,
    int *tier_out)
{
    double acx = ax - cx;
    double bcx = bx - cx;
    double acy = ay - cy;
    double bcy = by - cy;
    double detleft = acx * bcy;
    double detright = acy * bcx;
    double det = detleft - detright;
    double detsum = fabs(detleft) + fabs(detright);
    double errbound = EDG_ORIENT2D_ERRBOUND_T0 * detsum + EDG_ORIENT2D_UNDERFLOW_T0;

    if (EDG_UNLIKELY(!(fabs(det) > errbound))) {
        return edg_orient2d_escalate(ax, ay, bx, by, cx, cy, tier_out);
    }
    if (tier_out != NULL) {
        *tier_out = EDG_TIER_FAST;
    }
    return (det > 0.0) ? 1 : -1;
}

/* Inline Tier 0 fast path for orient3d (zero sorting overhead outside tube) */
static inline int edg_orient3d_guard(
    const double a[3],
    const double b[3],
    const double c[3],
    const double d[3],
    int *tier_out)
{
    double adx = a[0] - d[0];
    double bdx = b[0] - d[0];
    double cdx = c[0] - d[0];
    double ady = a[1] - d[1];
    double bdy = b[1] - d[1];
    double cdy = c[1] - d[1];
    double adz = a[2] - d[2];
    double bdz = b[2] - d[2];
    double cdz = c[2] - d[2];

    double bdxcdy = bdx * cdy;
    double cdxbdy = cdx * bdy;
    double cdxady = cdx * ady;
    double adxcdy = adx * cdy;
    double adxbdy = adx * bdy;
    double bdxady = bdx * ady;

    double det = adz * (bdxcdy - cdxbdy)
               + bdz * (cdxady - adxcdy)
               + cdz * (adxbdy - bdxady);

    double permanent = (fabs(bdxcdy) + fabs(cdxbdy)) * fabs(adz)
                     + (fabs(cdxady) + fabs(adxcdy)) * fabs(bdz)
                     + (fabs(adxbdy) + fabs(bdxady)) * fabs(cdz);

    double errbound = EDG_ORIENT3D_ERRBOUND_T0 * permanent + EDG_ORIENT3D_UNDERFLOW_T0;

    if (EDG_UNLIKELY(!(fabs(det) > errbound))) {
        return edg_orient3d_escalate(a, b, c, d, tier_out);
    }
    if (tier_out != NULL) {
        *tier_out = EDG_TIER_FAST;
    }
    return (det > 0.0) ? 1 : -1;
}

/*
 * Semi-static CAD/STL bounding-box filter (Tier 0a -> Tier 0b -> Tier 1 -> Tier 2).
 * Given sheet/mesh coordinate span L_max >= max |u_k - v_k| (computed once at
 * CAD/STL load time), returns a fail-closed Wilkinson-tube threshold eps.
 * Any non-finite or overflow-prone L_max returns +INFINITY, forcing exact escalation.
 */
static inline double edg_orient2d_bbox_eps(double l_max)
{
    if (!(l_max >= 0.0 && l_max <= 1.0e140)) {
        return HUGE_VAL;
    }
    return 2.05 * EDG_ORIENT2D_ERRBOUND_T0 * l_max * l_max + EDG_ORIENT2D_UNDERFLOW_T0;
}

/*
 * Fail-closed IEEE-754 binary64 check for bbox_eps >= 0 and bbox_eps < |det| < +inf.
 * Non-finite inputs, negative or NaN bbox_eps, and overflowed +/-inf determinants
 * all fail the check and route to the out-of-line EDG_COLD fallback.
 */
static inline int edg_orient2d_bbox_guard(
    double ax, double ay,
    double bx, double by,
    double cx, double cy,
    double bbox_eps,
    int *tier_out)
{
    double det = (ax - cx) * (by - cy) - (ay - cy) * (bx - cx);
    double adet = fabs(det);
    if (EDG_UNLIKELY(!(adet > bbox_eps) || !(adet < HUGE_VAL) || !(bbox_eps >= 0.0))) {
        return edg_orient2d_bbox_fallback(ax, ay, bx, by, cx, cy, tier_out);
    }
    if (tier_out != NULL) {
        *tier_out = EDG_TIER_FAST;
    }
    return (det > 0.0) ? 1 : -1;
}

static inline double edg_orient3d_bbox_eps(double l_max)
{
    if (!(l_max >= 0.0 && l_max <= 1.0e90)) {
        return HUGE_VAL;
    }
    return 6.1 * EDG_ORIENT3D_ERRBOUND_T0 * l_max * l_max * l_max + EDG_ORIENT3D_UNDERFLOW_T0;
}

static inline int edg_orient3d_bbox_guard(
    const double a[3],
    const double b[3],
    const double c[3],
    const double d[3],
    double bbox_eps,
    int *tier_out)
{
    double adx = a[0] - d[0], bdx = b[0] - d[0], cdx = c[0] - d[0];
    double ady = a[1] - d[1], bdy = b[1] - d[1], cdy = c[1] - d[1];
    double adz = a[2] - d[2], bdz = b[2] - d[2], cdz = c[2] - d[2];
    double det = adz * (bdx * cdy - cdx * bdy)
               + bdz * (cdx * ady - adx * cdy)
               + cdz * (adx * bdy - bdx * ady);
    double adet = fabs(det);
    if (EDG_UNLIKELY(!(adet > bbox_eps) || !(adet < HUGE_VAL) || !(bbox_eps >= 0.0))) {
        return edg_orient3d_bbox_fallback(a, b, c, d, tier_out);
    }
    if (tier_out != NULL) {
        *tier_out = EDG_TIER_FAST;
    }
    return (det > 0.0) ? 1 : -1;
}

/* Inline Tier 0 fast path for det2x2(a, b; c, d) = a*d - b*c */
static inline int edg_det2x2_guard(
    double a, double b,
    double c, double d,
    int *tier_out)
{
    double p1 = a * d;
    double p2 = b * c;
    double det = p1 - p2;
    double detsum = fabs(p1) + fabs(p2);
    double errbound = EDG_DET2X2_ERRBOUND_T0 * detsum + EDG_DET2X2_UNDERFLOW_T0;

    if (EDG_UNLIKELY(!(fabs(det) > errbound))) {
        return edg_det2x2_escalate(a, b, c, d, tier_out);
    }
    if (tier_out != NULL) {
        *tier_out = EDG_TIER_FAST;
    }
    return (det > 0.0) ? 1 : -1;
}

/*
 * Structural truss tangent-stiffness (K_T) adaptive stability guard.
 * Input: symmetric n x n row-major matrix A (1 <= n <= EDG_TRUSS_MAX_N).
 * Tier 0: Fast IEEE-754 LDL^T + Weyl SPD / Rayleigh buckling witness bounds.
 * Tier 2: Exact multi-word integer Bareiss symmetric congruence inertia.
 */
edg_truss_verdict_t edg_truss_spd_guard(int n, const double *A);

/* Raw unguarded IEEE-754 reference LDL^T stability classifier (for ablation) */
int edg_truss_spd_raw_fp64(int n, const double *A);

#ifdef __cplusplus
}
#endif

#endif /* EQUIVARIANT_DEKKER_GUARD_H */
