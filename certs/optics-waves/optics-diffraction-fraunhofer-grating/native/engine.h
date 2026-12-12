#ifndef GRATING_ENGINE_H
#define GRATING_ENGINE_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

/* Internal fixed-capacity batches. The verifier constructs all inputs.
 * 2 <= n <= 24. For c = x/t, |x| <= t <= 64, t > 0.
 * Narrow batches: n*t^(n-1) <= INT32_MAX, output both Q and Q^2.
 * Wide batches:   n*t^(n-1) <= INT64_MAX/128, output only Q.
 * Q = t^(n-1) U_(n-1)(x/t). */
enum { CAP = 256, MAX_ENGINES = 3 };
struct wave {
    int64_t x[CAP], t[CAP];
};

struct fringe {
    int64_t q[CAP], square[CAP];
};

/* d, a, wavelength in common units, 0 < a < d, 0 < wavelength,
 * max(d, wavelength, |m|) <= 65535. Incidence sine p/h, |p| <= h
 * with 1 <= h <= 32767. inv = ceil(2^32/d). */
struct grating {
    int64_t d[CAP], a[CAP], wavelength[CAP], m[CAP], n[CAP];
    int64_t p[CAP], h[CAP], inv[CAP];
};

struct orders {
    int64_t cutoff[CAP], missing[CAP], resolution[CAP];
};

struct engine {
    const char *name;
    void (*interference)(const struct wave *, struct fringe *, size_t, int, bool);
    void (*classify)(const struct grating *, struct orders *, size_t);
};

/* Returns executable implementations in ascending order of preference. */
size_t detect_engines(struct engine out[MAX_ENGINES]);

#endif
