#ifndef OPTICS_SHA256_H
#define OPTICS_SHA256_H

#include <stddef.h>
#include <stdint.h>

typedef struct {
    uint32_t chain[8];
    uint64_t bytes;
    unsigned char block[64];
} Sha256;

void sha_init(Sha256 *s);
void sha_update(Sha256 *s, const unsigned char *p, size_t n);
/* Finalization consumes the state. Call sha_init before starting a new hash. */
void sha_final(Sha256 *s, char hex[65]);

#endif
