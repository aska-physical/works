#include "engine.h"

#define NAME(name) scalar_##name
#define LANES 1
typedef int32_t word;
typedef int mask;
#define LOAD(ptr) (*(ptr))
#define SAVE(ptr, x) (*(ptr) = (x))
#define VALUE(n) (n)
#define ADD(a, b) ((a) + (b))
#define SUB(a, b) ((a) - (b))
#define MUL(a, b) ((a) * (b))
#define LT(a, b) ((a) < (b))
#define CHOOSE(m, a, b) ((m) ? (a) : (b))

#include "kernel.inc"
#ifdef TEST_MUTATIONS
#include "mutations.inc"
#endif
