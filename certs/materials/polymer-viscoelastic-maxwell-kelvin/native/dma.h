/* SPDX-License-Identifier: Apache-2.0 */
#ifndef POLYMER_DMA_H
#define POLYMER_DMA_H

#include <stddef.h>
#include <stdint.h>

enum { DMA_INPUTS = 12, DMA_OUTPUTS = 8 };

/*
 * Disjoint, column-major arrays of n rows, indexed as column * n + row.
 * Inputs    Ginf, h, G1, a1, b1, G2, a2, b2, G3, a3, b3, strain
 * Outputs   Sz, Lz, Dz, gap, S, L, D, energy
 *
 * For each branch, a/b = omega*tau and d = a*a + b*b with b > 0.
 * Use (G, a, b) = (0, 0, 1) for unused branches. Ginf and G1 must be
 * positive, with h*h = Ginf*(Ginf + G1). Sz/Dz and Lz/Dz are the storage
 * and loss moduli for branch 1 in parallel with Ginf, Dz = d1. The
 * nonnegative gap G1*Sz - 2*h*Lz vanishes at the loss-tangent peak.
 * S/D and L/D include all branches, D = d1*d2*d3. For millistrain input
 * the dissipated energy per cycle per unit volume is pi*energy/(10^6*D).
 *
 * The caller must check the domain and bounds before invoking any kernel.
 * Sufficient uint32_t bounds are (Ginf+G1+G2+G3)*D, G1*Sz, 2*h*Lz
 * and strain*strain*L. There is no division or rounding in a kernel.
 */
int dma_valid(const uint32_t row[DMA_INPUTS]);
void dma_scalar(size_t n, const uint32_t *input, uint32_t *output);
void dma_avx2(size_t n, const uint32_t *input, uint32_t *output);
void dma_avx512(size_t n, const uint32_t *input, uint32_t *output);

#endif
