/* Streaming probe for hashcheck.py. Each line is one completed digest. */
#include "sha256.h"
#include <stdio.h>
#include <string.h>

static void digest(const unsigned char *p, size_t n, size_t step) {
    Sha256 s;
    char hex[65];
    sha_init(&s);
    sha_update(&s, NULL, 0);
    while (n) {
        size_t k = n < step ? n : step;
        sha_update(&s, p, k);
        p += k;
        n -= k;
    }
    sha_final(&s, hex);
    puts(hex);
}

int main(int argc, char **argv) {
    if (argc == 2 && strcmp(argv[1], "overflow") == 0) {
        Sha256 s;
        sha_init(&s);
        s.bytes = UINT64_MAX / 8;
        sha_update(&s, (const unsigned char *)"x", 1);
        return 0;
    }
    static unsigned char data[1000000];
    for (size_t i = 0; i < sizeof(data); ++i) data[i] = (unsigned char)i;
    const size_t steps[] = {1, 3, 7, 17, 31, 55, 56, 63, 64, 65, 127, 129, 257, 2048};
    for (size_t i = 0; i < sizeof(steps) / sizeof(*steps); ++i) {
        for (size_t n = 0; n <= 257; ++n) digest(data, n, steps[i]);
        digest(data, sizeof(data), steps[i]);
    }
    digest((const unsigned char *)"abc", 3, 3);
    memset(data, 'a', sizeof(data));
    digest(data, sizeof(data), 512);
    return 0;
}
