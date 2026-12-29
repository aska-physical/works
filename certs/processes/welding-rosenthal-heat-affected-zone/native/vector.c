#include <immintrin.h>
#include "kernel.h"

/* mul_epu32 widens the even lanes only. Shift each pair right to repeat
   the operation on the odd lanes. Neither path needs 64-bit multiplication. */
#if defined(__AVX512F__)
typedef __m512i vec;
#define FUNCTION avx512f
#define load(p) _mm512_loadu_si512(p)
#define store(p, v) _mm512_storeu_si512(p, v)
#define splat(n) _mm512_set1_epi32(n)
#define sub _mm512_sub_epi32
#define mul _mm512_mullo_epi32
#define wide _mm512_mul_epu32
#define odd(v) _mm512_srli_epi64(v, 32)
#define gt64(x, y) _mm512_maskz_set1_epi64(_mm512_cmpgt_epi64_mask(x, y), -1)
#define gt32(x, y) _mm512_maskz_set1_epi32(_mm512_cmpgt_epi32_mask(x, y), -1)
#define interleave(x, y) _mm512_mask_blend_epi32(0xaaaa, x, y)
#define bit_and _mm512_and_si512
#define bit_or _mm512_or_si512
#elif defined(__AVX2__)
typedef __m256i vec;
#define FUNCTION avx2
#define load(p) _mm256_loadu_si256((const void *)(p))
#define store(p, v) _mm256_storeu_si256((void *)(p), v)
#define splat(n) _mm256_set1_epi32(n)
#define sub _mm256_sub_epi32
#define mul _mm256_mullo_epi32
#define wide _mm256_mul_epu32
#define odd(v) _mm256_srli_epi64(v, 32)
#define gt64 _mm256_cmpgt_epi64
#define gt32 _mm256_cmpgt_epi32
#define interleave(x, y) _mm256_blend_epi32(x, y, 0xaa)
#define bit_and _mm256_and_si256
#define bit_or _mm256_or_si256
#else
#error "Compile for AVX2 or AVX-512F"
#endif

/* Each product fits in 63 value bits, so signed comparisons are exact. */
static inline vec product_gt(vec a, vec b, vec c, vec d)
{
    vec even_mask = gt64(wide(a, b), wide(c, d));
    vec odd_mask = gt64(wide(odd(a), odd(b)), wide(odd(c), odd(d)));
    return interleave(even_mask, odd_mask);
}

#define column(field) load(&b->x[field][i])

void FUNCTION(const batch *b, coefficient c, size_t begin, size_t end, uint32_t *out)
{
    const size_t lanes = sizeof(vec) / sizeof(uint32_t);
    const vec q = splat((int)c.q);
    const vec time_scale = splat((int)(300u * c.q));
    size_t i = begin;
    for (; end - i >= lanes; i += lanes) {
        vec net = mul(column(ETA), column(POWER));
        vec flux = mul(splat((int)c.n), mul(column(CONDUCTIVITY), column(SPEED)));
        vec preheat = column(PREHEAT);
        vec rise = sub(column(CRITICAL), preheat);
        vec time_factor = mul(sub(splat(800), preheat), sub(splat(500), preheat));
        vec fast = product_gt(flux, mul(rise, rise), net, mul(q, column(RATE_LIMIT)));
        vec short_time = product_gt(flux, mul(time_factor, column(TIME_LOW)), net, time_scale);
        vec long_time = product_gt(net, time_scale, flux, mul(time_factor, column(TIME_HIGH)));
        vec flags = bit_or(bit_and(fast, splat(FAST)), bit_and(short_time, splat(SHORT)));
        flags = bit_or(flags, bit_and(long_time, splat(LONG)));

        vec laser = column(LASER), scan = column(SCAN);
        vec hatch = column(HATCH), layer = column(LAYER);
        vec volume = mul(scan, mul(hatch, layer));
        vec low = product_gt(volume, column(ENERGY_MIN), laser, splat(1000000));
        vec narrow = gt32(hatch, column(WIDTH));
        vec shallow = gt32(layer, column(DEPTH));
        vec limit = column(ENTHALPY_LIMIT);
        vec keyhole = product_gt(laser, laser, mul(limit, limit), scan);
        flags = bit_or(flags, bit_and(low, splat(LOW_ENERGY)));
        flags = bit_or(flags, bit_and(narrow, splat(NARROW)));
        flags = bit_or(flags, bit_and(shallow, splat(SHALLOW)));
        flags = bit_or(flags, bit_and(keyhole, splat(KEYHOLE)));
        store(&out[i], flags);
    }
    scalar(b, c, i, end, out);
}
