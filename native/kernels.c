#include "casting.h"
#include <immintrin.h>

/* The reader checks every column before dispatch. Even the largest product
   B * Vc^2 is at most 10,000 * 450^2, so signed lane comparisons are exact. */
void scalar(const int32_t *const in[], uint32_t *out, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
        const int32_t vc = in[VC][i], ac = in[AC][i];
        const int32_t vr = in[VR][i], ar = in[AR][i];
        const int32_t p = vr * ac, q = vc * ar, y = 20 * vr - vc;
        const int32_t side = in[SIDE][i] * in[H][i];
        const int32_t ends = 2 * in[ENDS][i] * in[D][i];
        const int32_t l = in[LENGTH][i], w = in[WIDTH][i], t = in[THICK][i];
        const int32_t v = l * w * t, s = l * w + l * t + w * t;

        uint32_t mask = (5 * p >= 6 * q);
        mask |= ((y > 0) & ((p - q) * y >= 2 * vc * q)) << 1;
        mask |= (vr * in[ETA][i] >= in[BETA][i] * (vc + vr)) << 2;
        mask |= (in[V1][i] * ac < vc * in[A1][i]) << 3;
        mask |= (vc * in[AN][i] < in[VN][i] * ac) << 4;
        mask |= (in[VN][i] * ar < vr * in[AN][i]) << 5;
        mask |= (side == ends) << 6;
        mask |= (side > ends) << 7;
        mask |= (in[B][i] * vc * vc >= in[TIME][i] * ac * ac) << 8;
        mask |= (27 * v * v < s * s * s) << 9;
        mask |= (9 * t * (l + w) <= l * w) << 10;
        out[i] = mask;
    }
}

static void remainder_rows(const int32_t *const in[], uint32_t *out, size_t i, size_t n)
{
    if (i == n)
        return;
    const int32_t *suffix[FIELDS];
    for (size_t c = 0; c < FIELDS; ++c)
        suffix[c] = in[c] + i;
    scalar(suffix, out + i, n - i);
}

#define AVX2 __attribute__((target("avx2")))
#define AVX512F __attribute__((target("avx512f")))

static inline AVX2 __m256i bit8(int k, __m256i test)
{
    return _mm256_and_si256(test, _mm256_set1_epi32(1 << k));
}

/* AVX2 has signed greater-than. Reverse and complement to include ties. */
static inline AVX2 __m256i ge8(__m256i a, __m256i b)
{
    return _mm256_xor_si256(_mm256_cmpgt_epi32(b, a), _mm256_set1_epi32(-1));
}

AVX2 void avx2(const int32_t *const in[], uint32_t *out, size_t n)
{
    size_t i = 0;
    for (; n - i >= 8; i += 8) {
#define LOAD8(c) _mm256_loadu_si256((const __m256i_u *)(in[c] + i))
        const __m256i vc = LOAD8(VC), ac = LOAD8(AC), vr = LOAD8(VR), ar = LOAD8(AR);
        const __m256i p = _mm256_mullo_epi32(vr, ac);
        const __m256i q = _mm256_mullo_epi32(vc, ar);
        const __m256i five_p = _mm256_mullo_epi32(_mm256_set1_epi32(5), p);
        const __m256i six_q = _mm256_mullo_epi32(_mm256_set1_epi32(6), q);
        __m256i mask = bit8(0, ge8(five_p, six_q));

        const __m256i y = _mm256_sub_epi32(_mm256_mullo_epi32(_mm256_set1_epi32(20), vr), vc);
        const __m256i lhs = _mm256_mullo_epi32(_mm256_sub_epi32(p, q), y);
        const __m256i rhs = _mm256_slli_epi32(_mm256_mullo_epi32(vc, q), 1);
        const __m256i valid = _mm256_cmpgt_epi32(y, _mm256_setzero_si256());
        mask = _mm256_or_si256(mask, bit8(1, _mm256_and_si256(valid, ge8(lhs, rhs))));

        const __m256i feed = _mm256_mullo_epi32(vr, LOAD8(ETA));
        const __m256i need = _mm256_mullo_epi32(_mm256_add_epi32(vc, vr), LOAD8(BETA));
        mask = _mm256_or_si256(mask, bit8(2, ge8(feed, need)));

        const __m256i vn = LOAD8(VN), an = LOAD8(AN);
        const __m256i first = _mm256_mullo_epi32(LOAD8(V1), ac);
        const __m256i second = _mm256_mullo_epi32(vc, LOAD8(A1));
        const __m256i before = _mm256_mullo_epi32(vc, an);
        const __m256i neck = _mm256_mullo_epi32(vn, ac);
        const __m256i last = _mm256_mullo_epi32(vn, ar);
        const __m256i riser = _mm256_mullo_epi32(vr, an);
        mask = _mm256_or_si256(mask, bit8(3, _mm256_cmpgt_epi32(second, first)));
        mask = _mm256_or_si256(mask, bit8(4, _mm256_cmpgt_epi32(neck, before)));
        mask = _mm256_or_si256(mask, bit8(5, _mm256_cmpgt_epi32(riser, last)));

        const __m256i side = _mm256_mullo_epi32(LOAD8(SIDE), LOAD8(H));
        const __m256i ends = _mm256_slli_epi32(_mm256_mullo_epi32(LOAD8(ENDS), LOAD8(D)), 1);
        mask = _mm256_or_si256(mask, bit8(6, _mm256_cmpeq_epi32(side, ends)));
        mask = _mm256_or_si256(mask, bit8(7, _mm256_cmpgt_epi32(side, ends)));

        const __m256i elapsed = _mm256_mullo_epi32(LOAD8(B), _mm256_mullo_epi32(vc, vc));
        const __m256i target = _mm256_mullo_epi32(LOAD8(TIME), _mm256_mullo_epi32(ac, ac));
        mask = _mm256_or_si256(mask, bit8(8, ge8(elapsed, target)));

        const __m256i l = LOAD8(LENGTH), w = LOAD8(WIDTH), t = LOAD8(THICK);
        const __m256i face = _mm256_mullo_epi32(l, w);
        const __m256i edges = _mm256_mullo_epi32(t, _mm256_add_epi32(l, w));
        const __m256i v = _mm256_mullo_epi32(face, t);
        const __m256i s = _mm256_add_epi32(face, edges);
        const __m256i cube = _mm256_mullo_epi32(_mm256_set1_epi32(27), _mm256_mullo_epi32(v, v));
        const __m256i box = _mm256_mullo_epi32(s, _mm256_mullo_epi32(s, s));
        const __m256i loss = _mm256_mullo_epi32(_mm256_set1_epi32(9), edges);
        mask = _mm256_or_si256(mask, bit8(9, _mm256_cmpgt_epi32(box, cube)));
        mask = _mm256_or_si256(mask, bit8(10, ge8(face, loss)));
        _mm256_storeu_si256((__m256i_u *)(out + i), mask);
#undef LOAD8
    }
    remainder_rows(in, out, i, n);
}

static inline AVX512F __m512i bit16(int k, __mmask16 test)
{
    return _mm512_maskz_set1_epi32(test, 1 << k);
}

AVX512F void avx512f(const int32_t *const in[], uint32_t *out, size_t n)
{
    size_t i = 0;
    for (; n - i >= 16; i += 16) {
#define LOAD16(c) _mm512_loadu_si512(in[c] + i)
        const __m512i vc = LOAD16(VC), ac = LOAD16(AC), vr = LOAD16(VR), ar = LOAD16(AR);
        const __m512i p = _mm512_mullo_epi32(vr, ac);
        const __m512i q = _mm512_mullo_epi32(vc, ar);
        const __m512i five_p = _mm512_mullo_epi32(_mm512_set1_epi32(5), p);
        const __m512i six_q = _mm512_mullo_epi32(_mm512_set1_epi32(6), q);
        __m512i mask = bit16(0, _mm512_cmpge_epi32_mask(five_p, six_q));

        const __m512i y = _mm512_sub_epi32(_mm512_mullo_epi32(_mm512_set1_epi32(20), vr), vc);
        const __m512i lhs = _mm512_mullo_epi32(_mm512_sub_epi32(p, q), y);
        const __m512i rhs = _mm512_slli_epi32(_mm512_mullo_epi32(vc, q), 1);
        const __mmask16 valid = _mm512_cmpgt_epi32_mask(y, _mm512_setzero_si512());
        mask = _mm512_or_si512(mask, bit16(1, valid & _mm512_cmpge_epi32_mask(lhs, rhs)));

        const __m512i feed = _mm512_mullo_epi32(vr, LOAD16(ETA));
        const __m512i need = _mm512_mullo_epi32(_mm512_add_epi32(vc, vr), LOAD16(BETA));
        mask = _mm512_or_si512(mask, bit16(2, _mm512_cmpge_epi32_mask(feed, need)));

        const __m512i vn = LOAD16(VN), an = LOAD16(AN);
        const __m512i first = _mm512_mullo_epi32(LOAD16(V1), ac);
        const __m512i second = _mm512_mullo_epi32(vc, LOAD16(A1));
        const __m512i before = _mm512_mullo_epi32(vc, an);
        const __m512i neck = _mm512_mullo_epi32(vn, ac);
        const __m512i last = _mm512_mullo_epi32(vn, ar);
        const __m512i riser = _mm512_mullo_epi32(vr, an);
        mask = _mm512_or_si512(mask, bit16(3, _mm512_cmplt_epi32_mask(first, second)));
        mask = _mm512_or_si512(mask, bit16(4, _mm512_cmplt_epi32_mask(before, neck)));
        mask = _mm512_or_si512(mask, bit16(5, _mm512_cmplt_epi32_mask(last, riser)));

        const __m512i side = _mm512_mullo_epi32(LOAD16(SIDE), LOAD16(H));
        const __m512i ends = _mm512_slli_epi32(_mm512_mullo_epi32(LOAD16(ENDS), LOAD16(D)), 1);
        mask = _mm512_or_si512(mask, bit16(6, _mm512_cmpeq_epi32_mask(side, ends)));
        mask = _mm512_or_si512(mask, bit16(7, _mm512_cmpgt_epi32_mask(side, ends)));

        const __m512i elapsed = _mm512_mullo_epi32(LOAD16(B), _mm512_mullo_epi32(vc, vc));
        const __m512i target = _mm512_mullo_epi32(LOAD16(TIME), _mm512_mullo_epi32(ac, ac));
        mask = _mm512_or_si512(mask, bit16(8, _mm512_cmpge_epi32_mask(elapsed, target)));

        const __m512i l = LOAD16(LENGTH), w = LOAD16(WIDTH), t = LOAD16(THICK);
        const __m512i face = _mm512_mullo_epi32(l, w);
        const __m512i edges = _mm512_mullo_epi32(t, _mm512_add_epi32(l, w));
        const __m512i v = _mm512_mullo_epi32(face, t);
        const __m512i s = _mm512_add_epi32(face, edges);
        const __m512i cube = _mm512_mullo_epi32(_mm512_set1_epi32(27), _mm512_mullo_epi32(v, v));
        const __m512i box = _mm512_mullo_epi32(s, _mm512_mullo_epi32(s, s));
        const __m512i loss = _mm512_mullo_epi32(_mm512_set1_epi32(9), edges);
        mask = _mm512_or_si512(mask, bit16(9, _mm512_cmplt_epi32_mask(cube, box)));
        mask = _mm512_or_si512(mask, bit16(10, _mm512_cmpge_epi32_mask(face, loss)));
        _mm512_storeu_si512(out + i, mask);
#undef LOAD16
    }
    remainder_rows(in, out, i, n);
}
