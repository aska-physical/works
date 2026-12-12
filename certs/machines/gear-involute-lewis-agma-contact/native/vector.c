#include "gear.h"
#include <immintrin.h>

/* Compile this translation unit once for each instruction set. A predicate
   is an all-ones lane on AVX2 and a single mask bit on AVX-512F. */
#if defined(__AVX512F__)
typedef __m512i vec;
typedef __mmask16 pred;
enum { LANES = 16 };
#define RUN avx512
#define load(p) _mm512_loadu_si512(p)
#define store(p,v) _mm512_storeu_si512(p,v)
#define broadcast _mm512_set1_epi32
#define add _mm512_add_epi32
#define sub _mm512_sub_epi32
#define mul _mm512_mullo_epi32
#define shr _mm512_srli_epi32
#define eq _mm512_cmpeq_epi32_mask
#define gt _mm512_cmpgt_epi32_mask
#define flag(mask,bit) _mm512_maskz_set1_epi32((mask),(int)(UINT32_C(1) << (bit)))
static inline vec reciprocals(vec n)
{
    const vec table = _mm512_setr_epi32(0,0,32768,21846,16384,13108,10923,0,
                                         0,0,0,0,0,0,0,0);
    return _mm512_permutexvar_epi32(n,table);
}
static inline vec chord_factor(vec n)
{
    const vec table = _mm512_setr_epi32(0,0,220,165,110,76,55,0,0,0,0,0,0,0,0,0);
    return _mm512_permutexvar_epi32(n,table);
}
#elif defined(__AVX2__)
typedef __m256i vec;
typedef __m256i pred;
enum { LANES = 8 };
#define RUN avx2
#define load(p) _mm256_loadu_si256((const __m256i *)(p))
#define store(p,v) _mm256_storeu_si256((__m256i *)(p),v)
#define broadcast _mm256_set1_epi32
#define add _mm256_add_epi32
#define sub _mm256_sub_epi32
#define mul _mm256_mullo_epi32
#define shr _mm256_srli_epi32
#define eq _mm256_cmpeq_epi32
#define gt _mm256_cmpgt_epi32
#define flag(mask,bit) ((mask) & broadcast((int)(UINT32_C(1) << (bit))))
static inline vec reciprocals(vec n)
{
    const vec table = _mm256_setr_epi32(0,0,32768,21846,16384,13108,10923,0);
    return _mm256_permutevar8x32_epi32(table,n);
}
static inline vec chord_factor(vec n)
{
    const vec table = _mm256_setr_epi32(0,0,220,165,110,76,55,0);
    return _mm256_permutevar8x32_epi32(table,n);
}
#else
#error "Select AVX2 or AVX-512F"
#endif

#define get(col) load(input + (col)*stride + i)
#define scale(v,k) mul((v),broadcast(k))
#define emit(bit,test) (word |= flag((test),bit))

static inline vec square(vec a) { return mul(a,a); }
static inline pred le(vec a, vec b) { return ~gt(a,b); }

static inline pred tangent(vec z, vec t)
{
    const vec rad = scale(add(scale(square(z),25),scale(add(z,broadcast(1)),676)),4096);
    return le(square(t),rad) & gt(square(add(t,broadcast(1))),rad);
}

/* The opposite tip must stop short of the start of the generated flank. */
static inline pred flank(vec z, vec tip, vec other, vec s, vec c, vec span)
{
    const vec start = sub(scale(z,25),broadcast(338));
    const vec reach = add(scale(add(other,broadcast(1)),5),scale(start,64));
    return gt(start,broadcast(0)) & gt(mul(tip,c),scale(mul(z,s),768))
        & gt(scale(span,5),mul(reach,c));
}

void RUN(const int32_t *input, size_t stride, uint32_t *out, size_t n)
{
    size_t i = 0;
    for (; n - i >= LANES; i += LANES) {
        const vec zero = broadcast(0);
        vec word = zero;
        const vec p = get(P), q = get(Q), m = get(M), total = add(p,q);
        const vec s = get(OS), c = get(OC), d = get(OD), t = get(T1), u = get(T2);
        const pred pitch = eq(get(C2),mul(m,total));
        const pred base = eq(get(B1),scale(mul(m,p),12)) & eq(get(B2),scale(mul(m,q),12));
        const pred unit = eq(add(square(s),square(c)),square(d));
        const pred projection = le(get(B),get(A))
            & eq(scale(mul(get(A),c),13),scale(mul(get(B),d),12));
        const pred first = tangent(p,t), second = tangent(q,u);
        emit(0,pitch);
        emit(1,base);
        emit(2,unit);
        emit(3,projection);
        emit(4,eq(add(mul(get(V1),p),mul(get(V2),q)),zero));
        emit(5,eq(add(mul(get(V1),get(B1)),mul(get(V2),get(B2))),zero));
        emit(6,first);
        emit(7,second);
        const vec span = scale(mul(total,s),768);
        const vec path = sub(mul(add(t,u),c),span);
        const pred usable = pitch & base & unit & projection & first & second
            & flank(p,t,u,s,c,span) & flank(q,u,t,s,c,span);
        emit(8,usable);
        emit(9,usable & le(scale(c,4826),path));
        emit(10,usable & le(add(path,scale(c,2)),scale(c,4825)));
        emit(11,le(broadcast(2000000),scale(p,116977)));
        emit(12,le(broadcast(2000000),scale(p,62690)));
        const vec shifted = add(scale(p,25),scale(get(X),2));
        emit(13,le(broadcast(338),scale(p,25)));
        emit(14,le(broadcast(338),shifted));
        emit(15,eq(broadcast(338),shifted));

        const vec bm = mul(get(WIDTH),m), w = get(W);
        const vec strength = mul(bm,get(ALLOW));
        const vec bending = mul(strength,get(Y));
        const vec demand = mul(mul(get(E),w),total);
        const vec capacity = mul(mul(get(H),bm),mul(p,q));
        emit(16,le(scale(w,32),bending));
        emit(17,le(scale(mul(w,get(K)),2),mul(strength,get(J))));
        emit(18,le(demand,capacity));
        emit(19,le(scale(w,128),bending));
        emit(20,le(scale(demand,4),capacity));

        const vec raw = scale(get(FORM),87);
        const vec parity = shr(raw,5) & broadcast(1);
        const vec section = add(raw,add(broadcast(15),parity)) & broadcast(-32);
        const vec reference = broadcast(277327377);
        const pred exact = gt(scale(sub(raw,reference),200),broadcast(696));
        const pred rounded = gt(scale(sub(section,reference),200),
                                add(broadcast(696),shr(section,17)));
        emit(21,exact);
        emit(22,rounded);
        emit(23,rounded & ~exact);

        const vec sun = get(SUN), ring = get(RING), sum = add(sun,ring);
        const vec count = get(NP), wc = get(WC);
        /* ceil(65536/N) overestimates the quotient by < 256/65536,
           smaller than the smallest non-zero gap to the next integer. */
        const vec quotient = shr(mul(sum,reciprocals(count)),16);
        const pred coaxial = eq(ring,add(sun,scale(get(PLANET),2)));
        const pred phased = eq(mul(count,quotient),sum);
        const vec relative = add(mul(sun,sub(get(WS),wc)),mul(ring,sub(get(WR),wc)));
        const pred willis = ~eq(get(WR),wc) & eq(relative,zero);
        const pred torque = eq(add(add(get(TS),get(TR)),get(TC)),zero);
        const vec drive = add(mul(get(TS),get(WS)),mul(get(TR),get(WR)));
        const pred power = eq(add(drive,mul(get(TC),wc)),zero);
        emit(24,coaxial);
        emit(25,phased);
        emit(26,willis);
        emit(27,torque);
        emit(28,power);
        const vec chord = mul(chord_factor(count),square(add(sun,get(PLANET))));
        const vec tips = scale(square(add(get(PLANET),broadcast(2))),220);
        emit(29,coaxial & phased & willis & torque & power & ~eq(get(TS),zero) & gt(chord,tips));
        emit(30,eq(scale(w,32),bending));
        emit(31,eq(demand,capacity));
        store(out+i,word);
    }
    if (i < n)
        scalar(input+i,stride,out+i,n-i);
}
