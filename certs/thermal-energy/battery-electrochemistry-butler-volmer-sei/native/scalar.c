#include "cell.h"

/* All products and sums fit int32_t under the input bounds in check.c. */
void scalar(const Inputs *in, Outputs *out, size_t first, size_t end)
{
    for (size_t i = first; i < end; ++i) {
        const int32_t p = in->x[P_NUM][i], q = in->x[Q_DEN][i];
        const int32_t amps = in->x[AMPS][i];
        const int32_t l = in->x[LENGTH][i], l0 = in->x[INITIAL][i];
        const int32_t balance = in->x[NEG_CAP][i] - in->x[POS_CAP][i];
        const int32_t margin = in->x[U_EQ][i] - amps * in->x[ANODE_R][i] - in->x[ETA][i];
        const int32_t growth = l * l - l0 * l0 - 2 * in->x[RATE][i] * in->x[TIME][i];
        const int32_t thermal = in->x[COOLING][i] - amps * amps * in->x[CELL_R][i];

        out->y[BV_NUM][i] = in->x[J0][i] * (p * p - q * q);
        out->y[BV_DEN][i] = p * q;
        out->y[BALANCE][i] = balance;
        out->y[PLATING][i] = margin;
        out->y[GROWTH][i] = growth;
        out->y[THERMAL][i] = thermal;
        out->y[FLAGS][i] = (balance >= 0 ? 1 : 0) | (margin > 0 ? 2 : 0)
                         | (growth == 0 ? 4 : 0) | (thermal >= 0 ? 8 : 0);
    }
}
