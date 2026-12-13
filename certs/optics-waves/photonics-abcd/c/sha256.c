#include "sha256.h"
#include "core.h"

#include <limits.h>
#include <string.h>

_Static_assert(CHAR_BIT == 8, "SHA-256 expects 8-bit bytes");

void sha_init(Sha256 *s) {
    *s = (Sha256){.chain = {
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
        0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19
    }};
}

static uint32_t rotate(uint32_t x, unsigned k) {
    return (x >> k) | (x << (32 - k));
}

/* SHA-256 message schedule and compression use addition modulo 2^32. */
static void compress(Sha256 *s, const unsigned char p[64]) {
    static const uint32_t k[64] = {
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5,
        0x3956c25b, 0x59f111f1, 0x923f82a4, 0xab1c5ed5,
        0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3,
        0x72be5d74, 0x80deb1fe, 0x9bdc06a7, 0xc19bf174,
        0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc,
        0x2de92c6f, 0x4a7484aa, 0x5cb0a9dc, 0x76f988da,
        0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967,
        0x27b70a85, 0x2e1b2138, 0x4d2c6dfc, 0x53380d13,
        0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85,
        0xa2bfe8a1, 0xa81a664b, 0xc24b8b70, 0xc76c51a3,
        0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070,
        0x19a4c116, 0x1e376c08, 0x2748774c, 0x34b0bcb5,
        0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208,
        0x90befffa, 0xa4506ceb, 0xbef9a3f7, 0xc67178f2
    };
    uint32_t w[64];
    for (unsigned j = 0; j < 16; ++j) {
        const unsigned char *q = p + 4*j;
        w[j] = ((uint32_t)q[0] << 24) | ((uint32_t)q[1] << 16)
             | ((uint32_t)q[2] << 8) | q[3];
    }
    for (unsigned j = 16; j < 64; ++j) {
        uint32_t x = w[j-15], y = w[j-2];
        uint32_t lo = rotate(x, 7) ^ rotate(x, 18) ^ (x >> 3);
        uint32_t hi = rotate(y, 17) ^ rotate(y, 19) ^ (y >> 10);
        w[j] = w[j-16] + lo + w[j-7] + hi;
    }

    uint32_t a = s->chain[0], b = s->chain[1], c = s->chain[2], d = s->chain[3];
    uint32_t e = s->chain[4], f = s->chain[5], g = s->chain[6], h = s->chain[7];
    for (unsigned j = 0; j < 64; ++j) {
        uint32_t choose = (e & f) ^ (~e & g);
        uint32_t majority = (a & b) ^ (a & c) ^ (b & c);
        uint32_t sum_e = rotate(e, 6) ^ rotate(e, 11) ^ rotate(e, 25);
        uint32_t sum_a = rotate(a, 2) ^ rotate(a, 13) ^ rotate(a, 22);
        uint32_t u = h + sum_e + choose + k[j] + w[j];
        uint32_t v = sum_a + majority;
        h = g;
        g = f;
        f = e;
        e = d + u;
        d = c;
        c = b;
        b = a;
        a = u + v;
    }
    const uint32_t output[8] = {a, b, c, d, e, f, g, h};
    for (unsigned j = 0; j < 8; ++j) s->chain[j] += output[j];
}

void sha_update(Sha256 *s, const unsigned char *p, size_t n) {
    if (n > UINT64_MAX / 8 - s->bytes) fail("SHA-256 length overflow");
    size_t used = s->bytes % 64;
    s->bytes += n;
    while (n != 0) {
        size_t take = n < 64 - used ? n : 64 - used;
        memcpy(s->block + used, p, take);
        p += take;
        n -= take;
        used += take;
        if (used == 64) {
            compress(s, s->block);
            used = 0;
        }
    }
}

void sha_final(Sha256 *s, char hex[65]) {
    static const char alphabet[] = "0123456789abcdef";
    size_t used = s->bytes % 64;
    s->block[used++] = 0x80;
    if (used > 56) {
        memset(s->block + used, 0, 64 - used);
        compress(s, s->block);
        used = 0;
    }
    memset(s->block + used, 0, 56 - used);
    uint64_t bits = 8 * s->bytes;
    for (unsigned j = 0; j < 8; ++j)
        s->block[63-j] = (unsigned char)(bits >> (8*j));
    compress(s, s->block);

    for (unsigned j = 0; j < 64; ++j) {
        unsigned shift = 28 - 4*(j % 8);
        hex[j] = alphabet[(s->chain[j/8] >> shift) & 15];
    }
    hex[64] = '\0';
}
