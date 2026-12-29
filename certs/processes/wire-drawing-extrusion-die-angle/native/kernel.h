#ifndef DRAW_KERNEL_H
#define DRAW_KERNEL_H

#include <stddef.h>
#include <stdint.h>

#define INPUTS 9u
#define OUTPUTS 21u
#define ROWS 131071u

/* Field-major arrays. Each field starts 'stride' words after its predecessor.
   The first output is the domain predicate. See PROOFS.md for units. */
typedef void kernel(const uint32_t *input, uint32_t *out, size_t n, size_t stride);
kernel scalar;
kernel avx2;
kernel avx512;

#endif
