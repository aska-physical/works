#ifndef DSP_H
#define DSP_H

#include <stddef.h>
#include <stdint.h>

enum dsp_isa {
    DSP_AUTO = 0,
    DSP_SCALAR = 1,
    DSP_AVX2 = 2,
    DSP_AVX512F = 3
};

enum dsp_status {
    DSP_OK = 0,
    DSP_INVALID = -1,
    DSP_UNAVAILABLE = -2
};

#define DSP_MAX_TAPS 65536u

/* AUTO and SCALAR are always available. best returns a concrete implementation. */
int dsp_available(int isa);
int dsp_best(void);

/*
 * Both kernels use signed 16-bit samples and signed coefficients scaled by
 * 2^14. A complete dot product in signed 64 bits is rounded to nearest, ties
 * away from zero, then clamped to the signed 16-bit range. SOS applies this
 * rule after each section, before feedback.
 *
 * Supply disjoint buffers of the specified sizes, with ordinary int16_t
 * alignment. Dimensions must be positive. Invalid pointers (NULL), dimensions
 * or ISA numbers return DSP_INVALID. Forcing an unsupported ISA returns
 * DSP_UNAVAILABLE. Neither error writes to the buffers.
 */

/* y[n] uses taps[k] with x[n-k], k = 0..ntaps-1, x[n<0] = 0.
 * x and y each contain frames samples. ntaps <= DSP_MAX_TAPS. */
int dsp_fir(int isa, const int16_t *x, size_t frames, const int16_t *taps,
            size_t ntaps, int16_t *y);

/*
 * x and y are [frames][channels] in row-major order. Each coeff row has
 * [b0, b1, b2, a1, a2] with feedback terms -a1*y1 - a2*y2. Each section
 * uses the same coefficients for every channel. state is read and updated
 * as [sections][4][channels] with rows x1, x2, y1, y2 (most recent first).
 * For a fresh stream initialize state to zero. For consecutive blocks reuse it.
 */
int dsp_sos(int isa, const int16_t *x, size_t frames, size_t channels,
            const int16_t *coeff, size_t sections, int16_t *state, int16_t *y);

#endif
