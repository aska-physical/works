#ifndef METALLURGY_ENGINE_H
#define METALLURGY_ENGINE_H

#include <stddef.h>
#include <stdint.h>

/* Each column is contiguous. The last five states require the scalar tail. */
enum { STATES = 8197, STRIDE = ((STATES + 15) / 16) * 16 };
enum input {
    LOW, HIGH, BULK, EUT, LIQUID, K, R, ROOT_P, ROOT_Q, INPUTS
};
enum output {
    ALPHA, BETA, SPAN, ADMISSIBLE,
    PRIMARY, EUTECTIC, SIDE_SPAN, FINAL_ALPHA, FINAL_BETA,
    SOLID, NEXT_LIQUID, NEXT_SCALE, ENRICHMENT, EQ_NUM, EQ_DEN, EXCESS,
    CLASSICAL, YIELD_NUM, YIELD_DEN, ABOVE_WALL, OUTPUTS
};
struct inputs  { _Alignas(64) int32_t field[INPUTS][STRIDE]; };
struct outputs { _Alignas(64) int32_t field[OUTPUTS][STRIDE]; };

/* Contract in README.md. Evaluate columns on [begin, end) for 0 <= begin
   <= end <= STATES. The caller validates the bounds on all nine inputs. */
typedef void kernel(const struct inputs *, struct outputs *, size_t, size_t);
extern kernel scalar_run, avx2_run, avx512_run;

#ifdef TEST_MUTATIONS
struct mutation {
    const char *defect;
    kernel *run;
};
extern const struct mutation scalar_mutations[], avx2_mutations[], avx512_mutations[];
#endif
#endif
