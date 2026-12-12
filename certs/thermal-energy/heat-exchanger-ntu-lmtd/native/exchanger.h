#ifndef EXCHANGER_H
#define EXCHANGER_H

#include <stddef.h>
#include <stdint.h>

enum { CAPACITY = 8208, EXP_SCALE = 65536, RES_SCALE = 1024 };
enum input_field {
    CH, CC, TH_IN, TH_OUT, TC_IN, TC_OUT, PARALLEL, REQUIRED_GAP,
    UA, RESISTANCE, X, E, INPUT_FIELDS
};
enum output_field {
    CF_NUM, CF_DEN, PF_NUM, PF_DEN, UA_NUM, UA_DEN, NTU_DEN,
    HOT_DUTY, COLD_DUTY, MIN_GAP, PINCH_OK, ENTROPY_IN, ENTROPY_OUT,
    TERMINALS_OK, OUTPUT_FIELDS
};

/* The caller provides disjoint buffers and validates the bounds in README.md. */
typedef struct { int32_t value[INPUT_FIELDS][CAPACITY]; } inputs;
typedef struct { int32_t value[OUTPUT_FIELDS][CAPACITY]; } outputs;
typedef void evaluator(const inputs *, outputs *, size_t);
evaluator scalar, avx2, avx512f;

#ifdef MUTATION_TEST
struct mutation { const char *name; evaluator *evaluate; };
extern const struct mutation scalar_mutants[], avx2_mutants[], avx512f_mutants[];
#endif

#endif
