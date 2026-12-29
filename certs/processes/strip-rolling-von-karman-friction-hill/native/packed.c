#include "engine.h"
#include <immintrin.h>

/* Both compilations use 32-bit lanes. The wider version keeps predicates
   in mask registers, and needs no DQ, BW or VL instructions. */
#ifdef WIDE
typedef __m512i word;
typedef __m512 real;
typedef __mmask16 predicate;
#define LANES 16
#define KERNEL avx512
#define READ(j) _mm512_loadu_si512(in[j] + i)
#define WRITE(x) _mm512_storeu_si512(out + i, x)
#define PLUS _mm512_add_epi32
#define MINUS _mm512_sub_epi32
#define TIMES _mm512_mullo_epi32
#define EQ _mm512_cmpeq_epi32_mask
#define GT _mm512_cmpgt_epi32_mask
#define GE(x,y) _mm512_cmp_epi32_mask(x, y, _MM_CMPINT_GE)
#define BOTH(x,y) ((x) & (y))
#define ZERO _mm512_setzero_si512
#define FLOAT _mm512_cvtepi32_ps
#define ONE _mm512_set1_ps(1.0f)
#define SUB _mm512_sub_ps
#define MUL _mm512_mul_ps
#define DIV _mm512_div_ps
#define CMP _mm512_cmp_ps_mask
#define SET(j,test) bits = _mm512_mask_add_epi32(bits, test, bits, _mm512_set1_epi32(1 << (j)))
#else
typedef __m256i word;
typedef __m256 real;
typedef __m256i predicate;
#define LANES 8
#define KERNEL avx2
#define READ(j) _mm256_loadu_si256((const __m256i *)(in[j] + i))
#define WRITE(x) _mm256_storeu_si256((__m256i *)(out + i), x)
#define PLUS _mm256_add_epi32
#define MINUS _mm256_sub_epi32
#define TIMES _mm256_mullo_epi32
#define EQ _mm256_cmpeq_epi32
#define GT _mm256_cmpgt_epi32
#define GE(x,y) _mm256_xor_si256(GT(y,x), _mm256_set1_epi32(-1))
#define BOTH _mm256_and_si256
#define ZERO _mm256_setzero_si256
#define FLOAT _mm256_cvtepi32_ps
#define ONE _mm256_set1_ps(1.0f)
#define SUB _mm256_sub_ps
#define MUL _mm256_mul_ps
#define DIV _mm256_div_ps
#define CMP(x,y,op) _mm256_castps_si256(_mm256_cmp_ps(x,y,op))
#define SET(j,test) bits = _mm256_or_si256(bits, BOTH(test, _mm256_set1_epi32(1 << (j))))
#endif

static inline word twice(word x) { return PLUS(x,x); }
static inline word four(word x) { return twice(twice(x)); }
static inline word sq(word x) { return TIMES(x,x); }

void KERNEL(const uint32_t *const in[COLS], uint32_t *out, size_t count)
{
    size_t i = 0;
    for (; count-i >= LANES; i += LANES) {
        word r = READ(0), h = READ(1), n = READ(2), t = READ(3);
        word m = READ(4), k = READ(5), l = READ(6), b = READ(7);
        word w = READ(8), y = READ(9), v = READ(10);
        word v0 = READ(11), vn = READ(12), v1 = READ(13), vd = READ(14);
        word p = READ(15), s = READ(16), c = READ(17);
        word F = READ(18), f = READ(19), Z = READ(20), z = READ(21);
        word U = READ(22), u = READ(23);
        word d = MINUS(h,t), a = MINUS(h,n), e = MINUS(n,t), left = MINUS(l,b);
        word pull = sq(TIMES(m,MINUS(twice(r),d)));
        word chord = TIMES(d,MINUS(four(r),d));
        word resist = TIMES(sq(k),chord);

        real mu = DIV(FLOAT(m),FLOAT(k));
        real cosine = SUB(ONE,DIV(FLOAT(d),FLOAT(twice(r))));
        real square = MUL(cosine,cosine);
        real traction = MUL(MUL(mu,mu),square), slope = SUB(ONE,square);
        predicate rounded = CMP(traction,slope,_CMP_GE_OQ);
        word bits = ZERO();
        SET(0, GE(pull,resist));
        SET(1, GT(TIMES(d,sq(k)),TIMES(sq(m),r)));
        SET(2, EQ(pull,resist));
        SET(3, rounded);
        SET(4, BOTH(GT(resist,pull),rounded));
        SET(5, EQ(four(sq(l)),chord));
        SET(6, EQ(four(sq(b)),TIMES(e,MINUS(four(r),e))));

        word roll = TIMES(v,vd), q0 = TIMES(h,v0), qn = TIMES(n,vn);
        word q1 = TIMES(t,v1), q = TIMES(n,roll);
        SET(7, EQ(q0,qn));
        SET(8, EQ(qn,q1));
        SET(9, EQ(vn,roll));
        SET(10, BOTH(GT(roll,v0),GT(v1,roll)));
        SET(11, EQ(q1,q));
        SET(12, EQ(q0,q));

        word drag = TIMES(m,PLUS(p,s)), ks = TIMES(k,s);
        word H0 = PLUS(h,n), H1 = PLUS(n,t), kp = TIMES(k,p);
        SET(13, GT(p,s));
        SET(14, EQ(PLUS(TIMES(kp,H0),twice(TIMES(ks,a))),
                   PLUS(TIMES(ks,H0),twice(TIMES(drag,left)))));
        SET(15, EQ(TIMES(kp,H1),PLUS(TIMES(ks,H1),
                   twice(PLUS(TIMES(ks,e),TIMES(drag,b))))));
        word area = TIMES(w,f), load = TIMES(area,y);
        word base = TIMES(load,l), gap = TIMES(k,PLUS(h,t));
        SET(16, GT(F,base));
        SET(17, EQ(TIMES(F,gap),TIMES(base,PLUS(gap,TIMES(m,l)))));
        SET(18, EQ(twice(TIMES(s,F)),TIMES(base,PLUS(p,s))));
        SET(19, EQ(TIMES(TIMES(Z,c),TIMES(area,d)),TIMES(z,F)));
        word critical = TIMES(TIMES(r,y),m), gauge = TIMES(gap,c);
        SET(20, GE(critical,gauge));
        SET(21, GT(four(TIMES(TIMES(r,d),PLUS(z,Z))),
                   TIMES(z,PLUS(four(sq(l)),sq(d)))));

        word torque = TIMES(u,drag);
        SET(22, EQ(PLUS(twice(TIMES(ks,U)),TIMES(torque,b)),TIMES(torque,left)));
        word plastic = twice(TIMES(TIMES(ks,n),d));
        SET(23, EQ(PLUS(plastic,TIMES(TIMES(drag,b),H0)),TIMES(TIMES(drag,left),H1)));
        SET(24, GT(TIMES(TIMES(m,F),u),TIMES(TIMES(k,U),load)));
        SET(25, CMP(traction,slope,_CMP_EQ_OQ));
        SET(26, EQ(gauge,critical));
        WRITE(bits);
    }
    if (i != count) {
        const uint32_t *tail[COLS];
        for (size_t j = 0; j < COLS; ++j)
            tail[j] = in[j] + i;
        scalar(tail, out + i, count - i);
    }
}
