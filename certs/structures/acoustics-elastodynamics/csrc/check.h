#ifndef ELASTICERTS_CHECK_H
#define ELASTICERTS_CHECK_H

#include <stdint.h>

/* Return one on success, zero for a failed check or unsupported input.
 * Row-major integer C and direction, |Cij| <= 100 and |ni| <= 10.
 * Output Gamma and all leading minors of C and Gamma. Use disjoint buffers. */
int ev_minors(const int64_t *c, const int64_t *n,
              int64_t *gamma, int64_t *cm, int64_t *gm);

/* nu=p/q, q<=10^9. Endpoints in units of 2^-49, width 2^-48. */
int ev_rayleigh(int64_t p, int64_t q, int64_t lo, int64_t hi);

/* Each layer contains Z, cosine numerator, sine numerator, denominator.
 * Four amplitudes Re R, Im R, Re T, Im T share denominator d.
 * At most three layers, impedances 1..10, phase denominators 1..13,
 * amplitudes and d bounded by 10^6 in magnitude. */
int ev_scattering(int64_t z1, int64_t z2, const int64_t *layers, int count,
                  const int64_t *amplitudes, int64_t d);

#endif
