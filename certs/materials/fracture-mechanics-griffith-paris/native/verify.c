#include "kernel.h"

#include <inttypes.h>
#include <stdio.h>
#include <string.h>

/* Validate the entire stream before writing a single result. */
enum { MAX_ROWS = 1000000 };
static uint32_t rows[MAX_ROWS][INPUTS];
static inspections in;
static results reference, candidate;

static int valid(const uint32_t *r)
{
    return 1 <= r[A] && r[A] <= r[AC] && r[AC] <= 255
        && 1 <= r[T] && r[T] <= 255
        && 1 <= r[S] && r[S] <= 200
        && 1 <= r[D] && r[D] <= 16 && r[D] <= r[S]
        && 1 <= r[YIELD] && r[YIELD] <= 255
        && 1 <= r[TOUGHNESS2] && r[TOUGHNESS2] <= 38000000
        && 1 <= r[GRIFFITH] && r[GRIFFITH] <= 38000000
        && r[STRAIN] <= 1;
}

static size_t read_rows(void)
{
    const size_t bytes = fread(rows, 1, sizeof rows, stdin);
    if (bytes % sizeof rows[0] != 0 || fgetc(stdin) != EOF || ferror(stdin)) {
        return 0;
    }
    const size_t total = bytes / sizeof rows[0];
    for (size_t i = 0; i < total; ++i) {
        if (!valid(rows[i])) {
            return 0;
        }
    }
    return total;
}

static uint64_t differing_bits(kernel *fn, size_t count)
{
    memset(&candidate, 0xff, sizeof candidate);
    fn(&in, &candidate, count);
    uint64_t bits = 0;
    for (size_t j = 0; j < OUTPUTS; ++j) {
        for (size_t i = 0; i < count; ++i) {
            uint32_t delta = reference.col[j][i] ^ candidate.col[j][i];
            while (delta != 0) {
                delta &= delta - 1u;
                ++bits;
            }
        }
    }
    return bits;
}

static int write_rows(size_t count)
{
    uint32_t row[OUTPUTS];
    for (size_t i = 0; i < count; ++i) {
        for (size_t j = 0; j < OUTPUTS; ++j) {
            row[j] = reference.col[j][i];
        }
        if (fwrite(row, sizeof row, 1, stdout) != 1) {
            return 0;
        }
    }
    return 1;
}

int main(int argc, char **argv)
{
    kernel *fn = scalar;
    int compare = 0;
    if (argc == 2 && strcmp(argv[1], "compare") == 0) {
        compare = 1;
    } else if (argc == 2 && strcmp(argv[1], "avx2") == 0) {
        fn = avx2;
    } else if (argc == 2 && strcmp(argv[1], "avx512") == 0) {
        fn = avx512;
    } else if (argc != 2 || strcmp(argv[1], "scalar") != 0) {
        fputs("expected scalar, avx2, avx512 or compare\n", stderr);
        return 2;
    }
    if (!available(fn) || (compare && (!available(avx2) || !available(avx512)))) {
        fputs("requested instruction set unavailable\n", stderr);
        return 3;
    }

    const size_t total = read_rows();
    if (total == 0) {
        fputs("invalid inspection stream\n", stderr);
        return 2;
    }
    for (size_t offset = 0; offset < total; offset += BLOCK) {
        const size_t count = total - offset < BLOCK ? total - offset : BLOCK;
        for (size_t i = 0; i < count; ++i) {
            for (size_t j = 0; j < INPUTS; ++j) {
                in.col[j][i] = rows[offset + i][j];
            }
        }
        fn(&in, &reference, count);
        if (compare) {
            const uint64_t bits2 = differing_bits(avx2, count);
            const uint64_t bits512 = differing_bits(avx512, count);
            if (bits2 + bits512 != 0) {
                fprintf(stderr, "offset=%zu differing_bits=%" PRIu64 "/%" PRIu64 "\n",
                        offset, bits2, bits512);
                return 1;
            }
        }
        if (!write_rows(count)) {
            return 1;
        }
    }
    if (fflush(stdout) != 0) {
        return 1;
    }
    if (compare) {
        fprintf(stderr, "records=%zu scalar/AVX2/AVX-512F differing_bits=0\n", total);
    }
    return 0;
}
