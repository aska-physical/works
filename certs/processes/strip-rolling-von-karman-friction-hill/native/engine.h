#ifndef ROLL_ENGINE_H
#define ROLL_ENGINE_H

#include <stddef.h>
#include <stdint.h>

#define COLS 24

/* Each column and the disjoint output span exactly n words. */
int valid_row(const uint32_t *const in[COLS], size_t i);
void scalar(const uint32_t *const in[COLS], uint32_t *out, size_t n);
void avx2(const uint32_t *const in[COLS], uint32_t *out, size_t n);
void avx512(const uint32_t *const in[COLS], uint32_t *out, size_t n);

#endif
