#ifndef FRACTURE_KERNEL_H
#define FRACTURE_KERNEL_H

#include <stddef.h>
#include <stdint.h>

/* Each column starts on a cache line. Offset successive columns by an
   extra line to avoid mapping all simultaneous streams to the same set. */
enum { BLOCK = 4096, STRIDE = BLOCK + 16 };
enum { A, AC, T, S, D, YIELD, TOUGHNESS2, GRIFFITH, STRAIN, INPUTS };
enum {
    K_COEFF, CAPACITY, K_STATUS, G_STATUS, SSY_LEFT, SSY_RIGHT,
    LIFE_NUM, LIFE_DEN, WALL_COEFF, WALL_STATUS, SSY_PASS, OUTPUTS
};

typedef struct {
    _Alignas(64) uint32_t col[INPUTS][STRIDE];
} inspections;

typedef struct {
    _Alignas(64) uint32_t col[OUTPUTS][STRIDE];
} results;

/* Preconditions: disjoint blocks, valid inputs, count <= BLOCK. */
typedef void kernel(const inspections *, results *, size_t);
kernel scalar, avx2, avx512;
void scalar_tail(const inspections *, results *, size_t first, size_t count);

static inline int available(kernel *fn)
{
    if (fn == avx512) {
        return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx2");
    }
    return fn == scalar || (fn == avx2 && __builtin_cpu_supports("avx2"));
}

#endif
