/* SHA-256 for the verifier. All round additions are modulo 2^32. */
#include "sha.h"
#include <stdlib.h>
#include <string.h>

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

static uint32_t ror(uint32_t x, unsigned n)
{
    return (x >> n) | (x << (32 - n));
}

static void compress(Sha *s)
{
    uint32_t w[64];
    for (int i = 0; i < 16; ++i) {
        const unsigned char *p = s->block + 4*i;
        w[i] = ((uint32_t)p[0] << 24) | ((uint32_t)p[1] << 16) |
               ((uint32_t)p[2] << 8) | p[3];
    }
    for (int i = 16; i < 64; ++i) {
        uint32_t x = w[i-15], y = w[i-2];
        uint32_t s0 = ror(x, 7) ^ ror(x, 18) ^ (x >> 3);
        uint32_t s1 = ror(y, 17) ^ ror(y, 19) ^ (y >> 10);
        w[i] = w[i-16] + s0 + w[i-7] + s1;
    }
    uint32_t a = s->state[0], b = s->state[1], c = s->state[2], d = s->state[3];
    uint32_t e = s->state[4], f = s->state[5], g = s->state[6], h = s->state[7];
    for (int i = 0; i < 64; ++i) {
        uint32_t choose = (e & f) ^ (~e & g);
        uint32_t majority = (a & b) ^ (a & c) ^ (b & c);
        uint32_t t1 = h + (ror(e, 6) ^ ror(e, 11) ^ ror(e, 25)) + choose + k[i] + w[i];
        uint32_t t2 = (ror(a, 2) ^ ror(a, 13) ^ ror(a, 22)) + majority;
        h = g; g = f; f = e; e = d + t1;
        d = c; c = b; b = a; a = t1 + t2;
    }
    s->state[0] += a; s->state[1] += b;
    s->state[2] += c; s->state[3] += d;
    s->state[4] += e; s->state[5] += f;
    s->state[6] += g; s->state[7] += h;
}

void sha_init(Sha *s)
{
    *s = (Sha){.state = {
        0x6a09e667, 0xbb67ae85, 0x3c6ef372, 0xa54ff53a,
        0x510e527f, 0x9b05688c, 0x1f83d9ab, 0x5be0cd19
    }};
}

void sha_update(Sha *s, const void *data, size_t len)
{
    const unsigned char *src = data;
    if (len > UINT64_MAX / 8 - s->bytes) abort();
    while (len) {
        size_t used = s->bytes % 64;
        size_t take = len < 64 - used ? len : 64 - used;
        memcpy(s->block + used, src, take);
        src += take;
        s->bytes += take;
        len -= take;
        if (used + take == 64) compress(s);
    }
}

void sha_final(Sha *s, char hex[65])
{
    static const char digits[] = "0123456789abcdef";
    size_t n = s->bytes % 64;
    s->block[n++] = 0x80;
    if (n > 56) {
        memset(s->block + n, 0, 64 - n);
        compress(s);
        n = 0;
    }
    memset(s->block + n, 0, 56 - n);
    uint64_t bits = 8 * s->bytes;
    for (int i = 0; i < 8; ++i)
        s->block[63-i] = (unsigned char)(bits >> (8*i));
    compress(s);
    for (int i = 0; i < 64; ++i)
        hex[i] = digits[(s->state[i/8] >> (28 - 4*(i%8))) & 15];
    hex[64] = '\0';
}
