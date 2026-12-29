#ifndef OPTICS_WIDE_H
#define OPTICS_WIDE_H
#include "core.h"

/* Sign and little-endian magnitude. Only the multilayer path needs
 * extended products. It never divides big integers or rounds them. */
#define LIMBS 96
typedef struct { int sign, len; uint32_t digit[LIMBS]; } Big;

Big wide(I x);
Big opposite(Big x);
Big plus(Big x, Big y);
Big times(Big x, Big y);
int compare(Big x, Big y);
#endif
