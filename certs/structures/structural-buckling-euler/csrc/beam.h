#ifndef BEAM_H
#define BEAM_H

#include <stddef.h>
#include <stdint.h>

#define BEAM_MAX_ELEMENTS 16383
#define BEAM_MAX_INPUT INT64_C(1048576)

enum beam_isa { BEAM_SCALAR, BEAM_AVX2, BEAM_AVX512F, BEAM_AUTO };
enum beam_status { BEAM_OK, BEAM_INVALID, BEAM_RANGE, BEAM_UNAVAILABLE };

struct beam_forms {
    int64_t numerator;
    int64_t denominator;
    int64_t margin;
};

int beam_available(enum beam_isa isa);

/*
 * A uniform mesh with n elements has 2(n+1) entries in each of x, ax
 * and bx. All buffers, including forms, must be disjoint. Provide the
 * integer ticks x = S * (deflection, element_length * slope) at each
 * node. A and B are the assembled dimensionless bending and geometric
 * stiffness matrices, respectively scaled by 1 and 30 on a unit cell.
 * No support constraints are applied. Set prescribed zero DOFs in x.
 *
 * For 0 <= p, 0 < q and p/q = P * element_length^2 / (30 EI),
 * forms gives x'Ax, x'Bx and q*x'Ax - p*x'Bx. A zero denominator
 * is valid for a translation. The caller must check it before division.
 *
 * Accept 1..BEAM_MAX_ELEMENTS elements and |x| <= BEAM_MAX_INPUT.
 * Both products in the margin must fit in signed 64 bits.
 * Read results only on BEAM_OK.
 */
enum beam_status beam_apply(enum beam_isa isa, size_t n, int64_t p, int64_t q,
                            const int64_t *x, int64_t *ax, int64_t *bx,
                            struct beam_forms *forms);

#endif
