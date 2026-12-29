/* Included once per lane width. Each function has its own ISA target. */
#if EV_WIDTH == 8
#define EV_FN __attribute__((target("avx2"))) avx2
#define VEC __m256i
#define LOAD(p) _mm256_loadu_si256((const __m256i *)(p))
#define STORE(p, v) _mm256_storeu_si256((__m256i *)(p), (v))
#define OP(name) _mm256_##name##_epi32
#define EXCEEDS(v, limit) _mm256_movemask_epi8(_mm256_cmpgt_epi32((v), (limit)))
#elif EV_WIDTH == 16
#define EV_FN __attribute__((target("avx512f"))) avx512f
#define VEC __m512i
#define LOAD(p) _mm512_loadu_si512(p)
#define STORE(p, v) _mm512_storeu_si512((p), (v))
#define OP(name) _mm512_##name##_epi32
#define EXCEEDS(v, limit) _mm512_cmpgt_epi32_mask((v), (limit))
#else
#error "Unsupported lane width"
#endif

#define ADD OP(add)
#define SUB OP(sub)
#define MUL OP(mullo)
#define ABS OP(abs)
#define MAX OP(max)
/* Proven lane bounds make the low product exact. Signed shifts round down. */
#define UPDATE(p, num) ADD(LOAD(p), OP(srai)((num), 8))

static int EV_FN(const grid *g, size_t steps)
{
    const VEC a = OP(set1)(g->a);
    const VEC b = OP(set1)(g->b);
    const VEC c = OP(set1)(g->c);
    const VEC k = OP(set1)(g->k);
    const VEC vlim = OP(set1)(g->vlim);
    const VEC slim = OP(set1)(g->slim);
    const size_t nx = g->nx;
    for (size_t t = 0; t < steps; ++t) {
        int bad = 0;
        VEC peak = OP(set1)(0);
        for (size_t y = 0; y < g->ny; ++y) {
            const row r = rows(g, y);
            bad |= velocity(g, r, 0);
            size_t x = 1;
            /* Leave the periodic seam and any incomplete block to scalar code. */
            for (; x + EV_WIDTH < nx; x += EV_WIDTH) {
                const size_t i = r.base + x;
                const VEC xy = LOAD(g->xy + i);
                const VEC fx = ADD(SUB(LOAD(g->xx + i + 1), LOAD(g->xx + i)),
                                   SUB(xy, LOAD(g->xy + r.prev + x)));
                const VEC fy = ADD(SUB(xy, LOAD(g->xy + i - 1)),
                                   SUB(LOAD(g->yy + r.next + x), LOAD(g->yy + i)));
                const VEC vx = UPDATE(g->vx + i, MUL(a, fx));
                const VEC vy = UPDATE(g->vy + i, MUL(a, fy));
                STORE(g->vx + i, vx);
                STORE(g->vy + i, vy);
                peak = MAX(peak, MAX(ABS(vx), ABS(vy)));
            }
            for (; x < nx; ++x)
                bad |= velocity(g, r, x);
        }
        if (bad || EXCEEDS(peak, vlim))
            return EV_RANGE;

        peak = OP(set1)(0);
        for (size_t y = 0; y < g->ny; ++y) {
            const row r = rows(g, y);
            bad |= stress(g, r, 0);
            size_t x = 1;
            for (; x + EV_WIDTH < nx; x += EV_WIDTH) {
                const size_t i = r.base + x;
                const VEC vx = LOAD(g->vx + i);
                const VEC vy = LOAD(g->vy + i);
                const VEC dx = SUB(vx, LOAD(g->vx + i - 1));
                const VEC dy = SUB(vy, LOAD(g->vy + r.prev + x));
                const VEC shear = ADD(SUB(LOAD(g->vx + r.next + x), vx),
                                      SUB(LOAD(g->vy + i + 1), vy));
                const VEC xx = UPDATE(g->xx + i, ADD(MUL(k, dx), MUL(b, dy)));
                const VEC yy = UPDATE(g->yy + i, ADD(MUL(b, dx), MUL(k, dy)));
                const VEC xy = UPDATE(g->xy + i, MUL(c, shear));
                STORE(g->xx + i, xx);
                STORE(g->yy + i, yy);
                STORE(g->xy + i, xy);
                peak = MAX(peak, MAX(MAX(ABS(xx), ABS(yy)), ABS(xy)));
            }
            for (; x < nx; ++x)
                bad |= stress(g, r, x);
        }
        if (bad || EXCEEDS(peak, slim))
            return EV_RANGE;
    }
    return EV_OK;
}

#undef EV_FN
#undef VEC
#undef LOAD
#undef STORE
#undef OP
#undef EXCEEDS
#undef ADD
#undef SUB
#undef MUL
#undef ABS
#undef MAX
#undef UPDATE
