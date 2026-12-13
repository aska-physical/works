/* Validate one unsigned lane before any narrow arithmetic. */
#include "dma.h"

int dma_valid(const uint32_t row[DMA_INPUTS])
{
    const uint64_t a = row[0], h = row[1], g = row[2];
    const uint64_t ceiling = a + g + row[5] + row[8];
    if (!a || !g || ceiling > UINT32_MAX || h*h != a*(a+g)) {
        return 0;
    }

    uint64_t denominator = 1, loss = 0;
    for (size_t j = 2; j <= 8; j += 3) {
        const uint64_t weight = row[j], u = row[j+1], v = row[j+2];
        if (!v || u > UINT16_MAX || v > UINT16_MAX || (!weight && (u || v != 1))) {
            return 0;
        }
        /* A single angular frequency acts on all positive relaxation times. */
        if (weight && ((u == 0) != (row[3] == 0))) {
            return 0;
        }
        const uint64_t d = u*u + v*v;
        if (d > UINT32_MAX / denominator) {
            return 0;
        }
        const uint64_t next = d * denominator;
        /* The common bound covers every subset since d >= 1 and uv <= d. */
        if (ceiling * next > UINT32_MAX) {
            return 0;
        }
        loss = loss*d + weight*u*v*denominator;
        denominator = next;
        if (j == 2) {
            const uint64_t sz = a*d + g*u*u;
            if (g*sz > UINT32_MAX || h*loss > UINT32_MAX/2 || g*sz < 2*h*loss) {
                return 0;
            }
        }
    }
    const uint64_t strain = row[11];
    return !loss || strain*strain <= UINT32_MAX/loss;
}
