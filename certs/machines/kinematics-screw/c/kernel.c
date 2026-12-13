/* Six-link batched rigid motion. See docs/kernel.md for the integer bounds. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <stdatomic.h>
#include <string.h>
#include <time.h>

#if defined(__x86_64__) || defined(__i386__)
#include <immintrin.h>
#define X86 1
#define AVX __attribute__((target("avx512f")))
#else
#define X86 0
#endif

enum { LINKS = 6, LANES = 16, SCALE = 25, TRIALS = 15 };
typedef struct { int32_t v[8]; } Motor;
typedef struct { Motor m[LINKS]; } Chain;
typedef struct { int32_t v[8][LANES]; } Packet;
typedef struct { Packet m[LINKS]; } Block;
typedef void (*Kernel)(size_t, const void *, void *);
typedef __int128 Wide;

static void require(int ok, const char *message) {
    if (!ok) {
        fprintf(stderr, "kernel: %s\n", message);
        exit(1);
    }
}

/* Four int32 products fit in signed 128 bits, including INT32_MIN inputs. */
static Wide dot(const int32_t *a, const int32_t *b) {
    Wide s = 0;
    for (int j = 0; j < 4; ++j)
        s += (Wide)a[j] * b[j];
    return s;
}

static int valid(const Motor *q, int32_t scale, int32_t radius) {
    const int32_t *r = q->v, *d = q->v + 4;
    Wide bound = (Wide)scale * radius;
    return dot(r, r) == (Wide)scale * scale && dot(r, d) == 0 &&
           dot(d, d) <= bound * bound;
}

static void check_domain(void) {
    Motor q = {{25, 0, 0, 0, 0, -25, 0, 0}};
    require(valid(&q, SCALE, 1), "boundary motor rejected");
    q.v[5] = -26;
    require(!valid(&q, SCALE, 1), "excessive dual norm accepted");
    q.v[5] = 0;
    q.v[4] = 1;
    require(!valid(&q, SCALE, 1), "nonorthogonal motor accepted");
    q.v[4] = 0;
    q.v[0] = INT32_MIN;
    require(!valid(&q, SCALE, 1), "invalid real norm accepted");
}

/* Independent scalar oracle. Basis indices 0,1,2,3 denote 1,i,j,k.
   i XOR j gives the unsigned product index. The cyclic order gives its sign. */
static void accumulate(Wide *out, const int32_t *a, const int32_t *b) {
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            Wide term = (Wide)a[i] * b[j];
            if (i && j && j != i % 3 + 1)
                term = -term;
            require(!__builtin_add_overflow(out[i ^ j], term, &out[i ^ j]),
                    "overflow in reference product");
        }
    }
}

static Motor reference(const Chain *chain) {
    Motor acc = chain->m[0];
    for (int link = 1; link < LINKS; ++link) {
        Wide next[8] = {0};
        const int32_t *q = chain->m[link].v;
        accumulate(next, acc.v, q);
        accumulate(next + 4, acc.v, q + 4);
        accumulate(next + 4, acc.v + 4, q);
        for (int j = 0; j < 8; ++j) {
            require(INT32_MIN <= next[j] && next[j] <= INT32_MAX, "narrowing error");
            acc.v[j] = (int32_t)next[j];
        }
    }
    require(valid(&acc, 244140625, 8), "invalid reference motor");
    return acc;
}

static inline void hamilton(int32_t *out, const int32_t *a, const int32_t *b) {
    out[0] = a[0]*b[0] - a[1]*b[1] - a[2]*b[2] - a[3]*b[3];
    out[1] = a[0]*b[1] + a[1]*b[0] + a[2]*b[3] - a[3]*b[2];
    out[2] = a[0]*b[2] - a[1]*b[3] + a[2]*b[0] + a[3]*b[1];
    out[3] = a[0]*b[3] + a[1]*b[2] - a[2]*b[1] + a[3]*b[0];
}

/* Angles are decimal digits of a permutation of the million joint tuples. */
static void generate(Chain *chain, size_t index) {
    static const int32_t cosines[10] = {25,24,24,20,20,15,15,7,7,0};
    static const int32_t sines[10] = {0,7,-7,15,-15,20,-20,24,-24,25};
    static const int axis[LINKS] = {3, 2, 2, 1, 2, 1};
    static const int shift[LINKS] = {3, 1, 1, 1, 2, 1};
    static const int radius[LINKS] = {1, 2, 2, 1, 1, 1};
    uint64_t code = (UINT64_C(104729) * index + 271828) % 1000000;
    for (int link = LINKS - 1; link >= 0; --link) {
        int digit = code % 10;
        code /= 10;
        Motor q = {{cosines[digit]}};
        q.v[axis[link]] = sines[digit];
        int32_t half[4] = {0};
        half[shift[link]] = radius[link];
        hamilton(q.v + 4, q.v, half);
        require(valid(&q, SCALE, radius[link]), "invalid input motor");
        chain->m[link] = q;
    }
}

/* Both timed paths take six prevalidated inputs and perform five products. */
static void scalar(size_t n, const void *src, void *dst) {
    const Chain *in = src;
    Motor *out = dst;
    for (size_t i = 0; i < n; ++i) {
        Motor acc = in[i].m[0];
        for (int link = 1; link < LINKS; ++link) {
            const int32_t *q = in[i].m[link].v;
            Motor next;
            int32_t dr[4];
            hamilton(next.v, acc.v, q);
            hamilton(next.v + 4, acc.v, q + 4);
            hamilton(dr, acc.v + 4, q);
            for (int j = 0; j < 4; ++j)
                next.v[4 + j] += dr[j];
            acc = next;
        }
        out[i] = acc;
    }
}

#if X86
static AVX inline void hamilton16(__m512i *out, const __m512i *a, const __m512i *b) {
#define P(i,j) _mm512_mullo_epi32(a[i], b[j])
#define ADD _mm512_add_epi32
#define SUB _mm512_sub_epi32
    out[0] = SUB(SUB(P(0,0), P(1,1)), ADD(P(2,2), P(3,3)));
    out[1] = ADD(ADD(P(0,1), P(1,0)), SUB(P(2,3), P(3,2)));
    out[2] = ADD(SUB(P(0,2), P(1,3)), ADD(P(2,0), P(3,1)));
    out[3] = ADD(ADD(P(0,3), P(1,2)), SUB(P(3,0), P(2,1)));
#undef SUB
#undef ADD
#undef P
}

static AVX void vector(size_t n, const void *src, void *dst) {
    const Block *in = src;
    Packet *out = dst;
    for (size_t i = 0; i < n / LANES; ++i) {
        __m512i acc[8];
        for (int j = 0; j < 8; ++j)
            acc[j] = _mm512_loadu_si512(in[i].m[0].v[j]);
        for (int link = 1; link < LINKS; ++link) {
            __m512i q[8], next[8], dr[4];
            for (int j = 0; j < 8; ++j)
                q[j] = _mm512_loadu_si512(in[i].m[link].v[j]);
            hamilton16(next, acc, q);
            hamilton16(next + 4, acc, q + 4);
            hamilton16(dr, acc + 4, q);
            for (int j = 0; j < 4; ++j) {
                acc[j] = next[j];
                acc[j+4] = _mm512_add_epi32(next[j+4], dr[j]);
            }
        }
        for (int j = 0; j < 8; ++j)
            _mm512_storeu_si512(out[i].v[j], acc[j]);
    }
}
#endif

static uint64_t nanos(void) {
    struct timespec t;
    require(!clock_gettime(CLOCK_MONOTONIC, &t), "clock failure");
    return (uint64_t)t.tv_sec * UINT64_C(1000000000) + t.tv_nsec;
}

static uint64_t measure(Kernel f, size_t n, const void *src, void *dst) {
    size_t iterations = 131072 / n;
    uint64_t start = nanos();
    for (size_t j = 0; j < iterations; ++j) {
        f(n, src, dst);
        atomic_signal_fence(memory_order_seq_cst);
    }
    uint64_t elapsed = nanos() - start;
    require(elapsed >= iterations, "insufficient timer resolution");
    return elapsed / iterations;
}

static uint64_t median(uint64_t *samples) {
    for (int i = 1; i < TRIALS; ++i) {
        uint64_t x = samples[i];
        int j = i;
        while (j > 0 && samples[j - 1] > x) {
            samples[j] = samples[j - 1];
            --j;
        }
        samples[j] = x;
    }
    return samples[TRIALS / 2];
}

static void compare(size_t n, const Motor *expected, const Motor *s, const Packet *v) {
    for (size_t i = 0; i < n; ++i) {
        for (int j = 0; j < 8; ++j) {
            int32_t x = expected[i].v[j];
            require(s[i].v[j] == x, "scalar mismatch");
            if (v)
                require(v[i / LANES].v[j][i % LANES] == x, "AVX-512F mismatch");
        }
    }
}

static void emit(size_t n, const Motor *s, const Packet *v) {
    for (size_t i = 0; i < n; ++i) {
        unsigned char row[32];
        for (int j = 0; j < 8; ++j) {
            uint32_t x = (uint32_t)(v ? v[i / LANES].v[j][i % LANES] : s[i].v[j]);
            for (int b = 0; b < 4; ++b)
                row[4*j+b] = (unsigned char)(x >> (8*b));
        }
        require(fwrite(row, 1, sizeof row, stdout) == sizeof row, "write failure");
    }
    require(!fflush(stdout), "flush failure");
}

int main(int argc, char **argv) {
    int forced = 0, bench = 0, avx = 0;
    size_t n = 0;
    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i], "--scalar") && !forced) forced = 1;
        else if (!strcmp(argv[i], "--bench") && !bench) bench = 1;
        else if (!n && !strcmp(argv[i], "4096")) n = 4096;
        else if (!n && !strcmp(argv[i], "16384")) n = 16384;
        else if (!n && !strcmp(argv[i], "65536")) n = 65536;
        else goto usage;
    }
    if (!n) {
usage:
        fprintf(stderr, "usage: kernel [--scalar] [--bench] 4096|16384|65536\n");
        return 2;
    }
    check_domain();
    Kernel simd = NULL;
#if X86
    avx = !!__builtin_cpu_supports("avx512f");
    if (avx && !forced)
        simd = vector;
#endif
    fprintf(stderr, "N=%zu avx512f=%d backend=%s\n", n, avx, simd ? "avx512f" : "scalar");
    Chain *in = malloc(n * sizeof *in);
    Motor *s = malloc(n * sizeof *s);
    Motor *expected = malloc(n * sizeof *expected);
    Block *blocks = simd ? malloc(n / LANES * sizeof *blocks) : NULL;
    Packet *v = simd ? malloc(n / LANES * sizeof *v) : NULL;
    require(in && s && expected && (!simd || (blocks && v)), "allocation failed");
    for (size_t i = 0; i < n; ++i) {
        generate(in + i, i);
        expected[i] = reference(in + i);
        if (simd)
            for (int k = 0; k < LINKS; ++k)
                for (int j = 0; j < 8; ++j)
                    blocks[i / LANES].m[k].v[j][i % LANES] = in[i].m[k].v[j];
    }
    scalar(n, in, s);
    if (simd)
        simd(n, blocks, v);
    compare(n, expected, s, v);

    if (bench) {
        uint64_t st[TRIALS], vt[TRIALS];
        for (int i = 0; i < TRIALS; ++i) {
            if (simd && (i & 1))
                vt[i] = measure(simd, n, blocks, v);
            st[i] = measure(scalar, n, in, s);
            if (simd && !(i & 1))
                vt[i] = measure(simd, n, blocks, v);
            compare(n, expected, s, v);
        }
        uint64_t a = median(st);
        fprintf(stderr, "scalar_ns=%" PRIu64, a);
        if (simd) {
            uint64_t b = median(vt);
            uint64_t ratio = (Wide)a * 1000 / b;
            fprintf(stderr, " avx512f_ns=%" PRIu64 " speedup=%" PRIu64 ".%03" PRIu64 "x",
                    b, ratio / 1000, ratio % 1000);
        }
        fputc('\n', stderr);
    }
    emit(n, s, v);
    free(v);
    free(blocks);
    free(expected);
    free(s);
    free(in);
    return 0;
}
