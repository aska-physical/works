#define _POSIX_C_SOURCE 200809L
#include "optics.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/*
 * Independent physical-ray oracle. No Python outputs enter this executable.
 * The corpus is closed: engines only see internally constructed inputs.
 */
static trains systems[BLOCKS];
static matrices reference[BLOCKS], computed[BLOCKS];
static rays beams[BLOCKS];
static results expected[BLOCKS], measured[BLOCKS];

static void require(int ok, const char *reason)
{
    if (!ok) {
        fprintf(stderr, "FAIL %s\n", reason);
        exit(EXIT_FAILURE);
    }
}

static uint32_t draw(uint32_t bound)
{
    static uint32_t state = UINT32_C(287931);
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return state % bound;
}

static int64_t gcd(int64_t x, int64_t y)
{
    while (y != 0) {
        int64_t r = x % y;
        x = y;
        y = r;
    }
    return x < 0 ? -x : x;
}

enum kind { SPACE, LENS, MIRROR, SURFACE };
typedef struct {
    enum kind type;
    int64_t x, z;             /* physical distance, focal length or radius x/z */
    int64_t in, out;
} part;

typedef struct {
    int64_t y, t, q;          /* physical height and angle over q */
} pair;

/* Trace single rays directly; no matrix multiplication or reduced angles. */
static pair trace_ray(const part *parts, int count, int64_t y, int64_t t)
{
    pair r = {y, t, 1};
    for (int j = 0; j < count; ++j) {
        int64_t x = parts[j].x, z = parts[j].z;
        int64_t n = parts[j].in, m = parts[j].out;
        switch (parts[j].type) {
        case SPACE:
            r = (pair){z*r.y + x*r.t, z*r.t, z*r.q};
            break;
        case LENS:
            r = (pair){x*r.y, x*r.t - z*r.y, x*r.q};
            break;
        case MIRROR:
            r = (pair){x*r.y, x*r.t - 2*z*r.y, x*r.q};
            break;
        case SURFACE:
            r = (pair){m*x*r.y, n*x*r.t + (n-m)*z*r.y, m*x*r.q};
            break;
        }
        int64_t g = gcd(r.q, gcd(r.y, r.t));
        if (r.q < 0)
            g = -g;
        r = (pair){r.y/g, r.t/g, r.q/g};
    }
    return r;
}

/* Convert each element to one integer shear divided by its positive scale. */
static int64_t pack(step *s, int i, part e)
{
    int64_t p, q;
    if (e.type == SPACE) {
        p = e.x;
        q = e.z*e.in;
    } else {
        int64_t slope = e.type == SURFACE ? e.in-e.out :
                        e.type == LENS ? -e.in : -2*e.in;
        p = slope*e.z;
        q = e.x;
    }
    int64_t g = gcd(p, q);
    if (q < 0)
        g = -g;
    s->a[i] = s->d[i] = q/g;
    s->b[i] = e.type == SPACE ? p/g : 0;
    s->c[i] = e.type == SPACE ? 0 : p/g;
    return q/g;
}

/*
 * Mixed trains have 1 <= n <= 3 and coprime shear p/q, |p|+q <= 3.
 * Every prefix numerator has row sum <= 3^12 = 531441. A four-step
 * cavity has row sum <= (18*7)^2. Restoring physical coordinates costs
 * at most a factor 9. Heights and angles start at magnitude <= 8, so all
 * operands of signed widening multiplies are below 39 million. Final
 * differences of products fit int64_t. Single-ray normalization above
 * reduces each prefix before the next step (coefficients <= 18).
 */
static void make_train(int k, int i)
{
    int cavity = k == BLOCKS-1;
    trains *tr = &systems[k];
    part parts[DEPTH];
    tr->count = cavity ? 4 : 2+k;
    int64_t ni = cavity ? 1 : 1+draw(3), n = ni;
    int64_t r1 = 1+i/16, r2 = 1+i%16, gap = 6;
    if (cavity) {
        parts[0] = parts[2] = (part){SPACE, gap, 1, 1, 1};
        parts[1] = (part){MIRROR, r2, 1, 1, 1};
        parts[3] = (part){MIRROR, r1, 1, 1, 1};
    } else {
        int forced = (int)draw(tr->count);
        for (int j = 0; j < tr->count; ++j) {
            enum kind kind = j == forced ? SURFACE : (enum kind)draw(4);
            int64_t q = 1+draw(2), p = 1+draw(3-q);
            if (kind != SPACE && draw(2))
                p = -p;
            int64_t m = kind == SURFACE ? 1+(n+draw(2))%3 : n;
            switch (kind) {
            case SPACE:
                parts[j] = (part){SPACE, n*p, q, n, n};
                break;
            case LENS:
                parts[j] = (part){LENS, -n*q, p, n, n};
                break;
            case MIRROR:
                parts[j] = (part){MIRROR, -2*n*q, p, n, n};
                break;
            case SURFACE:
                parts[j] = (part){SURFACE, (n-m)*q, p, n, m};
                break;
            }
            n = m;
        }
    }
    tr->ni[i] = ni;
    tr->no[i] = n;
    int64_t q = 1;
    for (int j = 0; j < tr->count; ++j)
        q *= pack(&tr->element[j], i, parts[j]);
    int64_t y1 = tr->y1[i] = 1+draw(8);
    int64_t y2 = tr->y2[i] = -1-(int64_t)draw(8);
    int64_t t1 = tr->t1[i] = 1+draw(8);
    int64_t t2 = tr->t2[i] = 1+draw(8);
    pair u = trace_ray(parts, tr->count, 1, 0);
    pair v = trace_ray(parts, tr->count, 0, 1);
    int64_t den = q*n;
    require(den%u.q == 0 && den%v.q == 0, "nonintegral matrix scale");
    column *ans = reference[k];
    ans[A][i] = u.y*(den/u.q);
    ans[C][i] = u.t*(den/u.q);
    ans[B][i] = v.y*(den/v.q);
    ans[D][i] = v.t*(den/v.q);
    ans[DEN][i] = den;
    ans[DET][i] = ni*n*q*q;
    ans[WEDGE][i] = ni*n*q*q*(y1*t2-y2*t1);
    int64_t trace = ans[TRACE][i] = ans[A][i]+ans[D][i];
    if (cavity) {
        int64_t g = (r1-gap)*(r2-gap), h = r1*r2;
        require(trace*h == (4*g-2*h)*den, "round trip trace");
        ans[IN_BAND][i] = 0 <= g && g <= h;
    } else {
        ans[IN_BAND][i] = llabs(trace) <= 2*den;
    }
}

/*
 * For incidence v <= 32 and transmission b <= 8, S1,D1 <= 1985
 * and S2,D2 <= 89. The largest intermediate Snell multiplicand is
 * <= 1985^2 * 89. The exceptional row uses 5729^2 * 5 instead.
 * Threshold products are <= 5729^2, mirror operands <= 4*1024^2.
 * Final products and their differences fit signed 64 bits.
 */
static void make_rays(int k, int i)
{
    int near = k == 0 && i == 2;
    int64_t v = near ? 55 : 2+draw(31), u = near ? 52 : 1+draw(v-1);
    int64_t b = near ? 2 : 6+draw(3), a = near ? 1 : 1+draw(5);
    int64_t s = 2*u*v, c = v*v-u*u, d = u*u+v*v;
    int64_t t = 2*a*b, e = a*a+b*b;
    column *r = beams[k].v;
    r[S1][i] = s;
    r[D1][i] = d;
    r[S2][i] = t;
    r[D2][i] = e;
    r[N1][i] = t*d;
    r[N2][i] = s*e;

    /* Above, at, below and in the nondecreasing-index regime. */
    int64_t n1 = near ? 4456 : d;
    int64_t n2 = near ? 4449 : i%4 == 3 ? d+1 : s+(i%4)-1;
    r[TI_N1][i] = n1;
    r[TI_N2][i] = n2;
    r[SIN_I][i] = r[COS_T][i] = s;
    r[COS_I][i] = r[SIN_T][i] = c;
    int64_t scale = 1+draw(9);
    r[MEDIUM1][i] = scale*c;
    r[MEDIUM2][i] = scale*s;

    int64_t f = 1+draw(1024), h = 1+draw(1024);
    if (draw(2))
        h = -h;
    r[FOCAL][i] = f;
    r[HEIGHT][i] = h;
    r[POINT][i] = h*h;     /* numerator of x over 4f */

    column *ans = expected[k];
    ans[SNELL][i] = 0;
    ans[CRITICAL][i] = (n1*s - n2*d)*(n1*s + n2*d);
    ans[TIR][i] = n1*s > n2*d;
    ans[DOT][i] = ans[REFRACT][i] = ans[RP][i] = 0;
    ans[RS][i] = scale*(c-s)*(c+s);
    ans[FOCUS][i] = 0;
    ans[VX][i] = (2*f-h)*(2*f+h);
    ans[VY][i] = -4*f*h;
    require(s*s+c*c == d*d && s != c && h*ans[VY][i] < 0, "ray domain");
}

static void critical_example(void)
{
    _Static_assert(FLT_RADIX == 2 && FLT_MANT_DIG == 24 && FLT_MAX_EXP == 128,
                   "binary32 arithmetic required");
    const rays *batch = &beams[0];
    const column *r = batch->v;
    volatile float ratio = (float)r[TI_N1][2] / (float)r[TI_N2][2];
    volatile float sine = (float)r[S1][2] / (float)r[D1][2];
    volatile float rr = ratio*ratio, ss = sine*sine;
    volatile float sin2 = rr*ss;
    volatile float cosine = sqrtf(1.0f-sin2);
    int64_t den = r[TI_N2][2]*r[D1][2];
    require(expected[0][CRITICAL][2] == -50976641 &&
            den*den == INT64_C(649654507399041), "exact critical witness");
    require(sin2 == 1.0f+FLT_EPSILON && isnan(cosine), "rounded critical witness");
    puts("binary32 sin2_t=1+2^-23 sqrtf=NaN exact cos2_t=50976641/649654507399041");
}

static int identical(column *got, column *want, int fields)
{
    return memcmp(got, want, sizeof(column)*fields) == 0;
}

static void check_columns(column *got, column *want, int fields, int block)
{
    if (identical(got, want, fields))
        return;
    for (int j = 0; j < fields; ++j) {
        for (int i = 0; i < ROWS; ++i) {
            if (got[j][i] != want[j][i]) {
                fprintf(stderr, "block=%d field=%d row=%d\n", block, j, i);
                require(0, "native output mismatch");
            }
        }
    }
}

static void run(const engine *e, int geometry)
{
    if (geometry) {
        for (int k = 0; k < BLOCKS; ++k)
            e->geometry(&beams[k], measured[k]);
    } else {
        for (int k = 0; k < BLOCKS; ++k)
            e->cascade(&systems[k], computed[k]);
    }
}

static void verify(const engine *e)
{
    /* A skipped store must not inherit the preceding engine's result. */
    memset(computed, 0xa5, sizeof(computed));
    memset(measured, 0xa5, sizeof(measured));
    run(e, 0);
    run(e, 1);
    for (int k = 0; k < BLOCKS; ++k) {
        check_columns(computed[k], reference[k], MATRIX_FIELDS, k);
        check_columns(measured[k], expected[k], RAY_FIELDS, k);
    }
}

/* Flip every bit position in every output field of a known good block. */
static int corrupt(column *got, column *want, int fields)
{
    int caught = 0;
    for (int j = 0; j < fields; ++j) {
        for (int bit = 0; bit < 64; ++bit) {
            unsigned char *bytes = (unsigned char *)&got[j][ROWS-1-bit];
            unsigned char mask = (unsigned char)(1u << (bit%CHAR_BIT));
            bytes[bit/CHAR_BIT] ^= mask;
            require(!identical(got, want, fields), "missed bit corruption");
            ++caught;
            bytes[bit/CHAR_BIT] ^= mask;
        }
    }
    return caught;
}

static int mutations(const engine *e)
{
    int caught = corrupt(computed[0], reference[0], MATRIX_FIELDS);
    caught += corrupt(measured[0], expected[0], RAY_FIELDS);
    /* Perturb every type of input, using only a two-element mixed train. */
    trains *tr = &systems[0];
    step *s = &tr->element[0];
    int64_t *inputs[] = {s->a, s->b, s->c, s->d, tr->ni, tr->no,
                         tr->y1, tr->y2, tr->t1, tr->t2};
    for (size_t j = 0; j < sizeof(inputs)/sizeof(inputs[0]); ++j) {
        ++inputs[j][0];
        e->cascade(tr, computed[0]);
        require(!identical(computed[0], reference[0], MATRIX_FIELDS), "missed train fault");
        if (inputs[j] == s->d) {
            require(computed[0][DET][0] != reference[0][DET][0] &&
                    computed[0][WEDGE][0] != reference[0][WEDGE][0], "missed area change");
        }
        --inputs[j][0];
        ++caught;
    }
    /* Check the specific response, including every normally zero residual. */
    static const int response[] = {
        SNELL, SNELL, SNELL, SNELL, SNELL, SNELL, CRITICAL, CRITICAL,
        DOT, RP, REFRACT, DOT, RP, REFRACT, VY, VY, FOCUS
    };
    _Static_assert(sizeof(response)/sizeof(response[0]) == INPUT_FIELDS,
                   "one target per ray input");
    for (int j = 0; j < INPUT_FIELDS; ++j) {
        ++beams[0].v[j][0];
        e->geometry(&beams[0], measured[0]);
        int field = response[j];
        require(measured[0][field][0] != expected[0][field][0], "missed ray fault");
        column *r = beams[0].v;
        column *out = measured[0];
        if (j == S1)
            require(out[SNELL][0] == r[N1][0]*r[D2][0], "wrong Snell residual");
        if (j == SIN_I)
            require(out[DOT][0] == r[SIN_T][0] &&
                    out[REFRACT][0] == r[MEDIUM1][0], "wrong Brewster residual");
        if (j == COS_I)
            require(out[RP][0] == r[MEDIUM2][0], "wrong Fresnel residual");
        if (j == POINT)
            require(out[FOCUS][0] == -expected[0][VY][0], "wrong focus residual");
        --beams[0].v[j][0];
        ++caught;
    }

    /* Move off each exact boundary and demand a classification change. */
    --beams[0].v[TI_N2][1];
    e->geometry(&beams[0], measured[0]);
    require(!expected[0][TIR][1] && measured[0][TIR][1], "missed TIR transition");
    ++beams[0].v[TI_N2][1];
    int k = BLOCKS-1;
    --systems[k].element[3].c[4];      /* R1=1, R2=5, g1*g2=1 */
    e->cascade(&systems[k], computed[k]);
    require(reference[k][IN_BAND][4] && !computed[k][IN_BAND][4],
            "missed resonator transition");
    ++systems[k].element[3].c[4];
    verify(e);
    return caught+2;
}

static double now(void)
{
    struct timespec t;
    require(clock_gettime(CLOCK_MONOTONIC, &t) == 0, "timer");
    return (double)t.tv_sec + (double)t.tv_nsec*1e-9;
}

static double median_ns(const engine *e, int geometry)
{
    enum { SAMPLES = 7, REPEATS = 1024 };
    double times[SAMPLES];
    run(e, geometry);
    for (int sample = 0; sample < SAMPLES; ++sample) {
        double start = now();
        for (int r = 0; r < REPEATS; ++r)
            run(e, geometry);
        double elapsed = now()-start;
        require(elapsed > 0, "invalid duration");
        int j = sample;
        while (j > 0 && times[j-1] > elapsed) {
            times[j] = times[j-1];
            --j;
        }
        times[j] = elapsed;
    }
    for (int k = 0; k < BLOCKS; ++k) {
        if (geometry)
            check_columns(measured[k], expected[k], RAY_FIELDS, k);
        else
            check_columns(computed[k], reference[k], MATRIX_FIELDS, k);
    }
    return times[SAMPLES/2]*1e9 / (REPEATS*BLOCKS*ROWS);
}

int main(int argc, char **argv)
{
    require(argc == 1 || (argc == 2 && strcmp(argv[1], "--bench") == 0),
            "usage: optics [--bench]");
    for (int k = 0; k < BLOCKS; ++k) {
        for (int i = 0; i < ROWS; ++i) {
            make_train(k, i);
            make_rays(k, i);
        }
    }
    critical_example();
    engine available[3];
    int count = engines(available);
    printf("mixed=%d cavities=%d rays=%d dispatch=%s\n",
           (BLOCKS-1)*ROWS, ROWS, BLOCKS*ROWS, available[count-1].name);
    for (int j = 0; j < count; ++j) {
        verify(&available[j]);
        int caught = mutations(&available[j]);
        printf("%s words=%d differing_bits=0 mutations_caught=%d\n",
               available[j].name, BLOCKS*ROWS*(MATRIX_FIELDS+RAY_FIELDS), caught);
    }
    if (argc == 2) {
        for (int g = 0; g < 2; ++g) {
            double baseline = 0;
            for (int j = 0; j < count; ++j) {
                double ns = median_ns(&available[j], g);
                if (j == 0)
                    baseline = ns;
                printf("%s %s %.3f ns/row %.2fx\n",
                       g ? "geometry" : "cascade", available[j].name, ns, baseline/ns);
            }
        }
    }
    return EXIT_SUCCESS;
}
