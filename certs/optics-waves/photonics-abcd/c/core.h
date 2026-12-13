#ifndef OPTICS_CORE_H
#define OPTICS_CORE_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

/* Canonical n/d with d > 0. Reserve the minimum signed value so every
 * admitted numerator has a representable absolute value. */
typedef __int128 I;
typedef struct { I n, d; } Q;

_Noreturn void fail(const char *msg);
void check(bool condition, const char *msg);
I checked_mul(I a, I b);
I checked_add(I a, I b);
Q q(I n, I d);
Q qi(I n);
I integer(Q a);
Q add(Q a, Q b);
Q sub(Q a, Q b);
Q mul(Q a, Q b);
Q divq(Q a, Q b);
Q neg(Q a);
Q sq(Q a);
int cmp(Q a, Q b);
bool eq(Q a, Q b);

void fresnel(const char *tag, const Q *v, size_t n);
void cavity(const char *tag, const Q *v, size_t n);
void polar(const char *tag, const Q *v, size_t n);
void stack(const char *tag, const Q *v, size_t n);
void cavity_point(int i, const Q *v, size_t n);
void bragg_point(int i, const Q *v, size_t n);

#endif
