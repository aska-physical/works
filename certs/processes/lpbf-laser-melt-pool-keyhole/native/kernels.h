#ifndef LPBF_KERNELS_H
#define LPBF_KERNELS_H

#include <stddef.h>
#include <stdint.h>

enum column { P, A, G, ALPHA, U, S, K, H, T, W, D, L, TM, NCOL };

typedef struct {
    const uint32_t *x[NCOL];
} Batch;

/*
 * Each column holds n validated values. Upper bounds in column order are
 * 50, 10, 10, 80, 30, 10, 30, 200, 200, 200, 200, 1000 and 3000.
 * Lower bounds are 1 except for K (11) and TM (301). Output is disjoint from input.
 * No vector alignment or padding is required. Check ISA support before use.
 */
void scalar(const Batch *b, uint32_t *out, size_t n);
void avx2(const Batch *b, uint32_t *out, size_t n);
void avx512(const Batch *b, uint32_t *out, size_t n);

#endif
