#include "reference.h"

/* A fixed non-zero seed keeps the same patches across all builds. */
static uint32_t state = UINT32_C(0x71c5a9bd);

static int sample(uint32_t bound)
{
    state ^= state << 13;
    state ^= state >> 17;
    state ^= state << 5;
    return (int)(state % bound);
}

void examples(Batch *batch, size_t n)
{
    for (size_t i = 0; i < n; ++i) {
#define X(f) batch->field[(f)][i]
        for (int j = 0; j < 9; ++j) {
            X(MASK+j) = sample(4097);
        }
        X(DOSE) = 1 + sample(4096);
        X(THRESHOLD) = sample(4097);
        for (int j = 0; j < 5; ++j) {
            X(PUPIL+j) = sample(4097);
        }
        X(SHIFT) = sample(6);
        X(WAVE) = 1 + sample(2000);
        X(NA) = 1 + sample(150);
        X(MAX_CD) = sample(2001);
        X(MIN_DOF) = sample(2001);

        /* Half the graphs are drawn across the proposed partition only.
           The rest may have chords joining vertices of the same colour. */
        int colours = sample(256);
        X(COLOURS) = colours;
        for (int u = 0; u < 8; ++u) {
            X(ROW+u) = 0;
            for (int v = 0; v < u; ++v) {
                int cross = ((colours >> u) ^ (colours >> v)) & 1;
                if ((cross || i % 2 != 0) && sample(2)) {
                    X(ROW+u) |= 1 << v;
                    X(ROW+v) |= 1 << u;
                }
            }
        }

        /* Equality and its neighbours on each inclusive boundary, and
           both extremes of the pupil support, in the first vector. */
        if (i < 6) {
            for (int j = 0; j < 9; ++j) {
                X(MASK+j) = 4096;
            }
            X(DOSE) = 4096;
            X(THRESHOLD) = 4096;
            X(MASK+4) -= i == 1;
            for (int j = 0; j < 5; ++j) {
                X(PUPIL+j) = 4096;
            }
            X(SHIFT) = (int32_t)i;
            X(WAVE) = 2000;
            X(NA) = 100;
            X(MAX_CD) = 500 - (i == 2);
            X(MIN_DOF) = 1000 + (i == 3);
        }
        if (i == 6) {
            X(WAVE) = 1;
            X(NA) = 150;
            X(MAX_CD) = 20000;
            X(MIN_DOF) = 20000;
        }
        if (i == 7) {
            for (int f = 0; f < INPUTS; ++f) {
                X(f) = 0;
            }
            X(DOSE) = X(PUPIL) = X(NA) = X(WAVE) = 1;
        }
#undef X
    }
}

/* The independent reference uses a direct stencil, all sample pairs,
   rounded bounds in integer grid units and one edge at a time. */
bool reference(const Batch *in, Results *out, size_t n)
{
    static const int weights[9] = {1, 2, 1, 2, 4, 2, 1, 2, 1};
    static const int maximum[INPUTS] = {
        4096,4096,4096,4096,4096,4096,4096,4096,4096, 4096,4096,
        4096,4096,4096,4096,4096, 5, 2000,150,20000,20000,
        255,255,255,255,255,255,255,255, 255
    };
    for (size_t i = 0; i < n; ++i) {
#define X(f) in->field[(f)][i]
        for (int f = 0; f < INPUTS; ++f) {
            if (X(f) < 0 || X(f) > maximum[f]) {
                return false;
            }
        }
        if (X(DOSE) == 0 || X(NA) == 0 || X(WAVE) == 0) {
            return false;
        }

        int64_t image = 0;
        for (int j = 0; j < 9; ++j) {
            image += (int64_t)weights[j] * X(MASK+j);
        }
        out->field[IMAGE][i] = (int32_t)image;
        out->field[PRINT][i] = image * X(DOSE) / 65536 >= X(THRESHOLD);

        int64_t overlap = 0, energy = 0;
        for (int u = 0; u < 5; ++u) {
            for (int v = 0; v < 5; ++v) {
                int64_t product = (int64_t)X(PUPIL+u) * X(PUPIL+v);
                if (v == u) {
                    energy += product;
                }
                if (v - u == X(SHIFT)) {
                    overlap += product;
                }
            }
        }
        if (energy == 0) {
            return false;
        }
        out->field[OVERLAP][i] = (int32_t)overlap;
        out->field[ENERGY][i] = (int32_t)energy;

        int64_t na = X(NA), wave = X(WAVE);
        int64_t need = (wave * 25 + na - 1) / na;
        int64_t have = wave * 5000 / (na * na);
        out->field[WINDOW][i] = need <= X(MAX_CD) && have >= X(MIN_DOF);

        int valid = 1;
        for (int u = 0; u < 8; ++u) {
            for (int v = 0; v < 8; ++v) {
                if ((X(ROW+u) & (1 << v)) &&
                    ((X(COLOURS) >> u) & 1) == ((X(COLOURS) >> v) & 1)) {
                    valid = 0;
                }
            }
        }
        out->field[LEGAL][i] = valid;
#undef X
    }
    return true;
}
