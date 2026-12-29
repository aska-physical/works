#ifndef BVD_H
#define BVD_H

#include <stddef.h>
#include <stdint.h>

/* Field-major buffers. Row i of field f occupies f*n+i. */
enum bvd_input {
    BVD_SCALE, BVD_DETUNING, BVD_LOSS, BVD_SHUNT, BVD_LOAD, BVD_INPUTS
};

enum bvd_output {
    BVD_REAL, BVD_IMAG, BVD_Y_DEN, BVD_Z_DEN, BVD_SIGN,
    BVD_IDEAL_IMAG, BVD_IDEAL_Y_DEN, BVD_IDEAL_Z_DEN, BVD_IDEAL_SIGN,
    BVD_PULL_NUM, BVD_PULL_DEN, BVD_PULL_CMP,
    BVD_M2_NUM, BVD_M2_DEN, BVD_M2_CMP, BVD_OUTPUTS
};

/* Validate once per input buffer before dispatch. See README for scales.
   Input and output must not overlap. SIMD callers check CPU support first. */
int bvd_valid(size_t n, const int32_t *input);
typedef void bvd_kernel(size_t n, const int32_t *restrict input, int32_t *restrict output);
bvd_kernel bvd_scalar, bvd_avx2, bvd_avx512f;

/* Internal scalar remainder with the original field stride. */
void bvd_tail(size_t n, size_t start, const int32_t *restrict input, int32_t *restrict output);

#endif
