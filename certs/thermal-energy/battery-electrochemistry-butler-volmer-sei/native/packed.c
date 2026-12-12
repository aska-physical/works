#include "cell.h"
#include <immintrin.h>

/* Two separately compiled implementations of the same packed arithmetic. */
#if defined(__AVX512F__)
typedef __m512i Vec;
#define KERNEL avx512
#define LANES 16
#define load(ptr) _mm512_loadu_si512(ptr)
#define store(ptr, val) _mm512_storeu_si512(ptr, val)
#define add _mm512_add_epi32
#define sub _mm512_sub_epi32
#define mul _mm512_mullo_epi32
#define gt(a, k) _mm512_cmpgt_epi32_mask(a, _mm512_set1_epi32(k))
#define eq(a, k) _mm512_cmpeq_epi32_mask(a, _mm512_set1_epi32(k))
#define bit(mask, b) _mm512_maskz_set1_epi32(mask, b)
#elif defined(__AVX2__)
typedef __m256i Vec;
#define KERNEL avx2
#define LANES 8
#define load(ptr) _mm256_loadu_si256((const __m256i_u *)(ptr))
#define store(ptr, val) _mm256_storeu_si256((__m256i_u *)(ptr), val)
#define add _mm256_add_epi32
#define sub _mm256_sub_epi32
#define mul _mm256_mullo_epi32
#define gt(a, k) _mm256_cmpgt_epi32(a, _mm256_set1_epi32(k))
#define eq(a, k) _mm256_cmpeq_epi32(a, _mm256_set1_epi32(k))
#define bit(mask, b) _mm256_and_si256(mask, _mm256_set1_epi32(b))
#else
#error "Select the packed instruction set for this translation unit"
#endif

#define read_col(col) load(&in->x[col][i])
#define write_col(col, v) store(&out->y[col][i], v)

void KERNEL(const Inputs *in, Outputs *out, size_t first, size_t end)
{
    size_t i = first;
    for (; i + LANES <= end; i += LANES) {
        const Vec p = read_col(P_NUM), q = read_col(Q_DEN), amps = read_col(AMPS);
        const Vec l = read_col(LENGTH), l0 = read_col(INITIAL);
        const Vec balance = sub(read_col(NEG_CAP), read_col(POS_CAP));
        const Vec drop = add(mul(amps, read_col(ANODE_R)), read_col(ETA));
        const Vec margin = sub(read_col(U_EQ), drop);
        const Vec kt = mul(read_col(RATE), read_col(TIME));
        const Vec growth = sub(sub(mul(l, l), mul(l0, l0)), add(kt, kt));
        const Vec heat = mul(mul(amps, amps), read_col(CELL_R));
        const Vec thermal = sub(read_col(COOLING), heat);
        const Vec flags = add(add(bit(gt(balance, -1), 1), bit(gt(margin, 0), 2)),
                              add(bit(eq(growth, 0), 4), bit(gt(thermal, -1), 8)));

        write_col(BV_NUM, mul(read_col(J0), sub(mul(p, p), mul(q, q))));
        write_col(BV_DEN, mul(p, q));
        write_col(BALANCE, balance);
        write_col(PLATING, margin);
        write_col(GROWTH, growth);
        write_col(THERMAL, thermal);
        write_col(FLAGS, flags);
    }
    if (i != end)
        scalar(in, out, i, end);
}
