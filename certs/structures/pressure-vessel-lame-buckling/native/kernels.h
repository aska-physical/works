#ifndef LAME_KERNELS_H
#define LAME_KERNELS_H

#include <stddef.h>
#include <stdint.h>

/* Each field occupies a contiguous row. Both arrays have the same pitch in
   elements, with count <= pitch. Only the first count designs are touched.
   The caller validates the integer domains in native/README.md first. */
enum vessel_input { A, B, P_IN, P_OUT, V_YIELD, V_INPUTS };
enum vessel_output {
    D, RADIAL_A, HOOP_A, RADIAL_B, HOOP_B, AXIAL, TRESCA,
    TRESCA_MARGIN, MISES_MARGIN_SQ, V_OUTPUTS
};
enum column_input { E_DIV_10, LENGTH_RATIO, TEN_K, C_YIELD, C_INPUTS };
enum column_output { LOWER, UPPER, LIMIT, REGIME, C_OUTPUTS };

typedef void kernel(size_t count, size_t pitch,
                    const int32_t *restrict input, int32_t *restrict output);

kernel vessels_scalar, vessels_avx2, vessels_avx512f;
kernel columns_scalar, columns_avx2, columns_avx512f;

#endif
