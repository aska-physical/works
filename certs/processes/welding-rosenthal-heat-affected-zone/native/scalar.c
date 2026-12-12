#include "kernel.h"

void scalar(const batch *b, coefficient c, size_t begin, size_t end, uint32_t *out)
{
    for (size_t i = begin; i < end; ++i) {
        const uint64_t net = (uint64_t)c.q * b->x[ETA][i] * b->x[POWER][i];
        const uint64_t flux = c.n * b->x[CONDUCTIVITY][i] * b->x[SPEED][i];
        const uint32_t preheat = b->x[PREHEAT][i];
        const uint32_t rise = b->x[CRITICAL][i] - preheat;
        const uint64_t time_den = flux * (800u - preheat) * (500u - preheat);
        const uint64_t laser = b->x[LASER][i];
        const uint32_t scan = b->x[SCAN][i];
        const uint32_t hatch = b->x[HATCH][i], layer = b->x[LAYER][i];
        const uint64_t volume = scan * hatch * layer;
        const uint64_t limit = b->x[ENTHALPY_LIMIT][i];

        out[i] = (flux * rise * rise > net * b->x[RATE_LIMIT][i]) * FAST
               | (300u * net < time_den * b->x[TIME_LOW][i]) * SHORT
               | (300u * net > time_den * b->x[TIME_HIGH][i]) * LONG
               | (laser * 1000000u < volume * b->x[ENERGY_MIN][i]) * LOW_ENERGY
               | (b->x[WIDTH][i] < hatch) * NARROW
               | (b->x[DEPTH][i] < layer) * SHALLOW
               | (laser * laser > limit * limit * scan) * KEYHOLE;
    }
}
