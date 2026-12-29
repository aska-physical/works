#ifndef KINEMATICS_H
#define KINEMATICS_H

#include <stddef.h>
#include <stdint.h>

enum kin_isa { KIN_AUTO, KIN_SCALAR, KIN_AVX2, KIN_AVX512F };
enum kin_status { KIN_OK = 0, KIN_ARGUMENT = -1, KIN_UNSUPPORTED = -2, KIN_DOMAIN = -3 };

#define KIN_MAX_DEPTH 13
#define KIN_MAX_BATCH (PTRDIFF_MAX / sizeof(int64_t) / 12 / KIN_MAX_DEPTH)
#define KIN_COMPONENT_LIMIT INT64_C(1000000000)

/* Includes operating system support. AUTO chooses the widest available path. */
int kin_supported(int isa);

/*
 * Evaluate n independent chains and torques. Arrays use C order with the
 * sample index last. links[depth][12][n] and pose[12][n] flatten row-major
 * 3 x 4 blocks [R|p]. Each link has scale 5, entries in [-5,5] and proper
 * rotation. pose is the ordered product with scale 5^depth (identity at 0).
 * jac[36][n] flattens a row-major 6 x 6 matrix. jac and wrench[6][n] use
 * scale 2^16 and raw magnitudes <= KIN_COMPONENT_LIMIT. tau[6][n] contains
 * J^T F with scale 2^32. No shifts discard precision.
 *
 * 1 <= n <= KIN_MAX_BATCH, 0 <= depth <= KIN_MAX_DEPTH. Only links at
 * depth zero may be NULL. Supply arrays of the stated sizes. Output buffers
 * must be disjoint from all other buffers and stay untouched on error.
 */
int kin_run(int isa, size_t n, size_t depth, const int64_t *links,
            const int64_t *jac, const int64_t *wrench,
            int64_t *pose, int64_t *tau);

#endif
