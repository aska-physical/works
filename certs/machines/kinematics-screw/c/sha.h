#ifndef SHA_H
#define SHA_H

#include <stddef.h>
#include <stdint.h>

typedef struct {
    uint32_t state[8];
    uint64_t bytes;
    unsigned char block[64];
} Sha;

void sha_init(Sha *s);
void sha_update(Sha *s, const void *data, size_t len);
void sha_final(Sha *s, char hex[65]);

#endif
