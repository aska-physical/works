#include "records.h"
#include "sha.h"
#include <stdio.h>

static const char expected[] = "62b70f8d2dcb006f986db0f9c0285858cb2bf1d91b9b7997a11ac4c7e3717735";

int main(int argc, char **argv) {
    check(argc == 2, "usage: verify FILE");
    FILE *input = fopen(argv[1],"rb");
    check(input != NULL, "open corpus");
    struct { const char *name; int remaining; } types[] = {
        {"group",6}, {"screw",21}, {"line",4}, {"ball",7}, {"lie",4},
        {"planar",7}, {"bennett",16}, {"broken",1}, {"arm",9}, {"platform",4}
    };
    const size_t size = sizeof types / sizeof *types;
    Q samples[16];
    int used = 0;
    char line[LINE_CAP], hex[65];
    Sha digest;
    sha_init(&digest);
    size_t n = 0;
    int ch;
    while ((ch = fgetc(input)) != EOF) {
        if (ch != '\n') {
            check(ch >= 32 && ch <= 126 && n < LINE_CAP-1, "line framing");
            line[n++] = (char)ch;
            continue;
        }
        line[n] = '\0';
        sha_update(&digest,line,n);
        sha_update(&digest,"\n",1);
        n = 0;
        Q first;
        record(line,&first);
        size_t i = 0;
        while (i<size && strcmp(types[i].name,line)) ++i;
        check(i<size && types[i].remaining-- > 0, "excess records");
        if (!strcmp(line,"bennett")) {
            for (int j=0; j<used; ++j)
                check(!eq(samples[j],first), "repeated Bennett parameter");
            samples[used++] = first;
        }
    }
    check(!n && !ferror(input) && !fclose(input), "incomplete corpus");
    for (size_t i=0; i<size; ++i) check(!types[i].remaining, "record coverage");
    identities();
    sha_final(&digest,hex);
    check(!strcmp(hex,expected), "corpus fingerprint");
    puts(hex);
    return 0;
}
