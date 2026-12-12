#ifndef HEAT_H
#define HEAT_H

#include <stddef.h>
#include <stdint.h>

enum heat_boundary { HEAT_NEUMANN = 0, HEAT_PERIODIC = 1 };
enum heat_isa { HEAT_AUTO = 0, HEAT_SCALAR = 1, HEAT_AVX2 = 2, HEAT_AVX512F = 3 };
enum heat_status { HEAT_OK = 0, HEAT_INVALID = -1, HEAT_UNAVAILABLE = -2 };

#define HEAT_LIMIT (INT64_MAX / 2)

/* Returns 1 for an available path (including AUTO), 0 otherwise. */
int heat_supported(int isa);

/*
 * Step a row-major grid in place. The two disjoint caller-owned arrays must
 * each hold width * height int64_t values. Both dimensions must be positive.
 * A single row gives 1D diffusion. HEAT_NEUMANN omits exterior fluxes.
 *
 * Exchange trunc((neighbor - center) / 2^shift) per face, shift 2 or 3.
 * Each input must be in [-HEAT_LIMIT, HEAT_LIMIT]. The same range then
 * holds at every step. Scratch contents on success are unspecified.
 * Zero steps still validate the arguments. Errors leave both arrays intact.
 */
int heat_run(int64_t *grid, int64_t *scratch, size_t width, size_t height,
             size_t steps, int shift, int boundary, int isa);

#endif
