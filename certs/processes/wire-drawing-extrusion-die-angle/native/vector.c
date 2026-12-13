#include "kernel.h"
#include <immintrin.h>

/* Both widths work on unsigned words. Use the native comparison masks of
   each ISA. The wide version needs only the foundation instructions. */
#ifdef __AVX512F__
#define BATCH avx512
#define LANES 16u
typedef __m512i vec;
typedef __mmask16 mask;
#define splat _mm512_set1_epi32
#define add _mm512_add_epi32
#define sub _mm512_sub_epi32
#define mul _mm512_mullo_epi32
#define join _mm512_or_si512
#define shr _mm512_srli_epi32
#define shl _mm512_slli_epi32
#define eq(x,y) _mm512_cmpeq_epi32_mask((x),(y))
#define lt(x,y) _mm512_cmplt_epu32_mask((x),(y))
#define le(x,y) _mm512_cmple_epu32_mask((x),(y))
#define both(x,y) ((x) & (y))
#define either(x,y) ((x) | (y))
#define pick(m,v) _mm512_maskz_mov_epi32((m),(v))
#define read_vec(p) _mm512_loadu_si512(p)
#define write_vec(p,v) _mm512_storeu_si512((p),(v))
#else
#define BATCH avx2
#define LANES 8u
typedef __m256i vec;
typedef __m256i mask;
#define splat _mm256_set1_epi32
#define add _mm256_add_epi32
#define sub _mm256_sub_epi32
#define mul _mm256_mullo_epi32
#define join _mm256_or_si256
#define shr _mm256_srli_epi32
#define shl _mm256_slli_epi32
#define eq _mm256_cmpeq_epi32
#define both _mm256_and_si256
#define either join
#define pick both
#define read_vec(p) _mm256_loadu_si256((const vec *)(p))
#define write_vec(p,v) _mm256_storeu_si256((vec *)(p),(v))

static inline mask le(vec x, vec y)
{
    return eq(_mm256_min_epu32(x, y), x);
}

static inline mask lt(vec x, vec y)
{
    return _mm256_xor_si256(le(y, x), splat(-1));
}
#endif

static inline mask positive_up_to(vec x, int limit)
{
    return lt(sub(x, splat(1)), splat(limit));
}

static inline vec flag(mask test, int index)
{
    return pick(test, splat(1 << index));
}

static inline vec root_of(vec x)
{
    vec r = splat(0);
    for (int bit = 128; bit != 0; bit >>= 1) {
        vec trial = add(r, splat(bit));
        r = add(r, pick(le(mul(trial, trial), x), splat(bit)));
    }
    return r;
}

static inline vec scale_up(vec base, vec rise, int step)
{
    mask change = le(base, shr(rise, step));
    return add(base, pick(change, sub(shl(base, step), base)));
}

static inline vec reduced_base(vec base, vec rise)
{
    vec x = scale_up(base, rise, 16);
    x = scale_up(x, rise, 8);
    x = scale_up(x, rise, 4);
    x = scale_up(x, rise, 2);
    x = scale_up(x, rise, 1);
    return add(x, pick(lt(x, rise), x));
}

void BATCH(const uint32_t *input, uint32_t *out, size_t n, size_t stride)
{
    size_t i = 0;
    for (; n - i >= LANES; i += LANES) {
        const vec d = read_vec(input + i), f = read_vec(input + stride + i);
        const vec e = read_vec(input + 2 * stride + i);
        const vec m = read_vec(input + 3 * stride + i);
        const vec a = read_vec(input + 4 * stride + i);
        const vec b = read_vec(input + 5 * stride + i);
        const vec p = read_vec(input + 6 * stride + i);
        const vec c = read_vec(input + 7 * stride + i);
        const vec l = read_vec(input + 8 * stride + i);
        mask valid = both(positive_up_to(f, 32766), both(lt(f, d), le(d, splat(32767))));
        valid = both(valid, both(positive_up_to(e, 512), positive_up_to(m, 64)));
        valid = both(valid, both(positive_up_to(a, 192), le(b, splat(255))));
        valid = both(valid, both(positive_up_to(p, 1024), le(c, splat(128))));
        valid = both(valid, le(l, splat(32767)));
        write_vec(out + i, flag(valid, 0));

        const vec friction = mul(m, e), shear = mul(a, a);
        const vec stress = add(mul(e, add(a, m)), shear);
        const vec root = root_of(friction);
        const vec flow = mul(splat(256), d);
        const vec free_exit = mul(splat(768), sub(d, f));
        const vec relief = mul(b, f), pulled = add(free_exit, relief);
        const vec base = mul(d, p), gradient = mul(splat(4), c);
        const vec direct = add(base, mul(l, gradient));

        write_vec(out + stride + i, mul(d, d));
        write_vec(out + 2 * stride + i, mul(f, f));
        write_vec(out + 3 * stride + i, sub(mul(d, d), mul(f, f)));
        write_vec(out + 4 * stride + i, mul(d, f));
        write_vec(out + 5 * stride + i, friction);
        write_vec(out + 6 * stride + i, shear);
        write_vec(out + 7 * stride + i, stress);
        write_vec(out + 8 * stride + i, root);
        write_vec(out + 9 * stride + i, free_exit);
        write_vec(out + 10 * stride + i, relief);
        write_vec(out + 11 * stride + i, pulled);
        write_vec(out + 12 * stride + i, sub(flow, pulled));
        write_vec(out + 13 * stride + i, base);
        write_vec(out + 14 * stride + i, direct);
        write_vec(out + 15 * stride + i, add(base, mul(add(l, splat(1)), gradient)));

        const mask broken = lt(mul(splat(16568), f), mul(splat(10049), d));
        const mask safe = le(mul(splat(10792), d), mul(splat(17793), f));
        const mask low = lt(mul(splat(32493), f), mul(splat(19708), d));
        const vec margin = sub(splat(256), e);
        const mask unavoidable = either(le(splat(256), e),
            le(mul(margin, margin), mul(splat(4), friction)));
        const vec price = mul(splat(256), a);
        vec bits = join(flag(broken, 0), flag(safe, 1));
        bits = join(bits, join(flag(low, 2), flag(both(broken, safe), 3)));
        bits = join(bits, join(flag(lt(shear, friction), 4), flag(lt(friction, shear), 5)));
        bits = join(bits, join(flag(le(price, stress), 6), flag(unavoidable, 7)));
        bits = join(bits, join(flag(eq(mul(root, root), friction), 8), flag(le(flow, free_exit), 9)));
        bits = join(bits, join(flag(le(flow, pulled), 10), flag(lt(free_exit, pulled), 11)));
        bits = join(bits, join(flag(lt(base, direct), 12), flag(eq(flow, pulled), 13)));
        write_vec(out + 16 * stride + i, join(bits, flag(eq(stress, price), 14)));

        const vec mid = shr(add(d, f), 1);
        const vec remainder = mul(sub(mid, f), sub(splat(768), b));
        write_vec(out + 17 * stride + i, sub(pulled, remainder));
        write_vec(out + 18 * stride + i, remainder);
        const vec rise = mul(gradient, l);
        const vec scale = reduced_base(base, rise);
        write_vec(out + 19 * stride + i, scale);
        write_vec(out + 20 * stride + i, sub(add(scale, scale), rise));
    }
    if (n != i)
        scalar(input + i, out + i, n - i, stride);
}
