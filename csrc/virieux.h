#ifndef ELASTICERTS_VIRIEUX_H
#define ELASTICERTS_VIRIEUX_H

#include <stddef.h>
#include <stdint.h>

enum ev_path {
    EV_SCALAR = 1,
    EV_AVX2 = 2,
    EV_AVX512F = 4
};

enum ev_status {
    EV_OK = 0,
    EV_ARGUMENT = 1,
    EV_MATERIAL = 2,
    EV_CFL = 3,
    EV_PATH = 4,
    EV_RANGE = 5
};

/* Bit mask of compiled paths supported at runtime. */
unsigned ev_paths(void);

/*
 * Periodic P-SV leapfrog on a square mesh of spacing h.
 * Supply 5 contiguous nx by ny planes (x varies fastest) in the order
 * vx, vy, xx, yy, xy. Both dimensions must be positive. One step advances
 * velocities from t-dt/2 to t+dt/2, then stresses from t to t+dt.
 *
 * a, b, c encode dt/(rho*h), lambda*dt/h, mu*dt/h in units of 1/256.
 * Every increment rounds down once. Choose one path from ev_paths().
 * Requires a,c > 0, 3*b+2*c > 0 and 2*a*(b+2*c) < 256^2.
 * The field magnitude limits at input and after each substep are
 * INT32_MAX / (2*(b+2*c+abs(b))) for velocities and INT32_MAX / (4*a)
 * for stresses. EV_RANGE may leave a partial update. Discard this state.
 * All other errors leave fields untouched.
 */
int ev_run(int32_t *fields, size_t nx, size_t ny, size_t steps,
           int32_t a, int32_t b, int32_t c, int path);

#endif
