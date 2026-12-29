/* SPDX-License-Identifier: Apache-2.0
 *
 * C99 kernels for orbitschur_flight.attitude_wy.
 * Research prototype for synthetic scenarios. NOT flight-certified avionics.
 *
 * Build: gcc -std=c99 -O3 -fPIC -shared wy_attitude.c -o libwy_attitude.so -lm
 * -std=c99 turns floating-point contraction off, so each operation matches the
 * Python implementation and the two agree bit for bit. Do not add -ffast-math:
 * it would delete the compensated summation.
 */
#include <math.h>
#include <stddef.h>
#include <stdint.h>

#define OSF_OK 0
#define OSF_BAD_INPUT 1
#define OSF_BAD_MODE 2

/* 1 - exp(-gamma - i theta), without cancellation near zero. */
void osf_one_minus_q(double gamma, double theta, double out[2])
{
    double s = sin(0.5 * theta);
    double em1 = expm1(-gamma);
    out[0] = 2.0 * s * s - em1 * cos(theta);
    out[1] = (1.0 + em1) * sin(theta);
}

/* Half-angle increment: d[0] = cos(h) - 1, d[1..3] = sin(h) * axis.
 * No division by the rate, so zero and subnormal rates need no special axis. */
static void half_step(const double *w, double dt, double d[4])
{
    double hx = 0.5 * dt * w[0];
    double hy = 0.5 * dt * w[1];
    double hz = 0.5 * dt * w[2];
    double h2 = hx * hx + hy * hy + hz * hz;
    double k;
    if (h2 < 1e-8) {
        k = 1.0 - h2 / 6.0 + h2 * h2 / 120.0;
        d[0] = -0.5 * h2 + h2 * h2 / 24.0;
    } else {
        double h = sqrt(h2);
        double s = sin(0.5 * h);
        k = sin(h) / h;
        d[0] = -2.0 * s * s;
    }
    d[1] = k * hx;
    d[2] = k * hy;
    d[3] = k * hz;
}

static int bad_rates(const double *w, size_t n, double dt)
{
    size_t i;
    if (!(isfinite(dt) && dt > 0.0)) return 1;
    for (i = 0; i < 3 * n; i++)
        if (!isfinite(w[i])) return 1;
    return 0;
}

/* q <- q (x) exp(omega dt / 2), n body-rate samples, compensated update.
 * carry holds the running compensation and may be fed to the next call. */
int osf_wy_propagate(const double *w, size_t n, double dt, double *q, double *carry)
{
    size_t i;
    int j;
    if (bad_rates(w, n, dt)) return OSF_BAD_INPUT;
    for (i = 0; i < n; i++) {
        double d[4], inc[4];
        half_step(w + 3 * i, dt, d);
        inc[0] = q[0] * d[0] - q[1] * d[1] - q[2] * d[2] - q[3] * d[3];
        inc[1] = q[1] * d[0] + q[0] * d[1] + q[2] * d[3] - q[3] * d[2];
        inc[2] = q[2] * d[0] + q[0] * d[2] + q[3] * d[1] - q[1] * d[3];
        inc[3] = q[3] * d[0] + q[0] * d[3] + q[1] * d[2] - q[2] * d[1];
        for (j = 0; j < 4; j++) {
            double y = inc[j] - carry[j];
            double t = q[j] + y;
            carry[j] = (t - q[j]) - y;
            q[j] = t;
        }
    }
    return OSF_OK;
}

static int64_t clamp15(int64_t v)
{
    return v > 32767 ? 32767 : (v < -32767 ? -32767 : v);
}

/* Q1.15 quaternion propagation. Right shifts of negative values are arithmetic
 * on every compiler this targets (gcc, clang).
 * mode 0: naive, increments rounded to nearest at every stage
 * mode 1: 31-bit dithered (unbiased stochastic) rounding plus norm servo
 * mode 2: error feedback, the rounding residue is carried, plus norm servo   */
int osf_q15_propagate(const double *w, size_t n, double dt, int32_t *q,
                      int64_t *residue, uint64_t *rng, int mode)
{
    size_t i;
    int j;
    if (mode < 0 || mode > 2) return OSF_BAD_MODE;
    if (bad_rates(w, n, dt)) return OSF_BAD_INPUT;
    if (mode == 1 && *rng == 0) return OSF_BAD_INPUT;
    for (i = 0; i < n; i++)
        if (0.5 * dt * fabs(w[3 * i]) > 0.5 || 0.5 * dt * fabs(w[3 * i + 1]) > 0.5 ||
            0.5 * dt * fabs(w[3 * i + 2]) > 0.5) return OSF_BAD_INPUT;
    for (i = 0; i < n; i++) {
        double df[4];
        int64_t d[4], a[4], p[4];
        half_step(w + 3 * i, dt, df);
        for (j = 0; j < 4; j++) {
            d[j] = (int64_t)llrint(df[j] * 2147483648.0);
            p[j] = q[j];
        }
        if (mode == 0)
            for (j = 0; j < 4; j++) d[j] = (d[j] + 32768) >> 16;
        a[0] = p[0] * d[0] - p[1] * d[1] - p[2] * d[2] - p[3] * d[3];
        a[1] = p[1] * d[0] + p[0] * d[1] + p[2] * d[3] - p[3] * d[2];
        a[2] = p[2] * d[0] + p[0] * d[2] + p[3] * d[1] - p[1] * d[3];
        a[3] = p[3] * d[0] + p[0] * d[3] + p[1] * d[2] - p[2] * d[1];
        if (mode == 0) {
            for (j = 0; j < 4; j++)
                q[j] = (int32_t)clamp15(p[j] + ((a[j] + 16384) >> 15));
        } else {
            int64_t e = 1073741824 - (p[0] * p[0] + p[1] * p[1] + p[2] * p[2] + p[3] * p[3]);
            for (j = 0; j < 4; j++) {
                int64_t t = a[j] + ((p[j] * e) >> 6);
                int64_t inc, v;
                if (mode == 1) {
                    uint64_t x = *rng;
                    x ^= x >> 12;
                    x ^= x << 25;
                    x ^= x >> 27;
                    *rng = x;
                    inc = (t + (int64_t)((x * UINT64_C(0x2545F4914F6CDD1D)) >> 33)) >> 31;
                } else {
                    t += residue[j];
                    inc = (t + 1073741824) >> 31;
                    residue[j] = t - inc * INT64_C(2147483648);
                }
                v = clamp15(p[j] + inc);
                if (v != p[j] + inc) residue[j] = 0;
                q[j] = (int32_t)v;
            }
        }
    }
    return OSF_OK;
}
