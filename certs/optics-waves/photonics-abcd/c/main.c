#include "core.h"
#include "sha256.h"
#include <stdio.h>

enum { MAX_LINE = 32768, MAX_FIELDS = 256 };

static I natural(const char **cursor) {
    const char *p = *cursor;
    check(*p >= '0' && *p <= '9', "missing decimal digit");
    I value = 0;
    do {
        value = checked_add(checked_mul(value, 10), *p-'0');
        ++p;
    } while (*p >= '0' && *p <= '9');
    check(**cursor != '0' || p == *cursor + 1, "leading zero");
    *cursor = p;
    return value;
}

static Q read_q(const char **cursor) {
    bool negative = **cursor == '-';
    if (negative) ++*cursor;
    I n = natural(cursor), d = 1;
    if (negative) {
        check(n != 0, "negative zero");
        n = -n;
    }
    if (**cursor == '/') {
        ++*cursor;
        d = natural(cursor);
        check(d > 1, "redundant or zero denominator");
    }
    Q r = q(n,d);
    check(r.d == d, "unreduced fraction");
    return r;
}

static void verify(const char *line) {
    char tag[16];
    size_t len = 0, count = 0;
    while (*line >= 'A' && *line <= 'Z') {
        check(len+1 < sizeof tag, "long tag");
        tag[len++] = *line++;
    }
    tag[len] = '\0';
    Q values[MAX_FIELDS];
    while (*line == ' ') {
        check(count < MAX_FIELDS, "too many fields");
        ++line;
        values[count++] = read_q(&line);
    }
    check(*line == '\n' && count, "invalid line");
    if (!strcmp(tag,"SWEEP")) {
        check(count == 8, "point fields");
        I j = integer(values[0]);
        check(j >= 0 && j < 10000, "point index");
        bragg_point((int)j, values+1, 4);
        cavity_point((int)j, values+5, 3);
    } else if (!strcmp(tag,"STACK") || !strcmp(tag,"AR") || !strcmp(tag,"DBR") ||
               !strcmp(tag,"DEFECT") || !strcmp(tag,"FLANK") || !strcmp(tag,"DRIFT")) {
        stack(tag,values,count);
    } else if (!strcmp(tag,"CAVITY") || !strcmp(tag,"RAY") || !strcmp(tag,"BOW")) {
        cavity(tag,values,count);
    } else if (!strcmp(tag,"FRESNEL") || !strcmp(tag,"BREWSTER") ||
               !strcmp(tag,"TIR") || !strcmp(tag,"CRITICAL")) {
        fresnel(tag,values,count);
    } else if (!strcmp(tag,"POLAR") || !strcmp(tag,"JONES") || !strcmp(tag,"REJECT")) {
        polar(tag,values,count);
    } else {
        fail("unknown tag");
    }
}

int main(int argc, char **argv) {
    check(argc >= 2, "supply certificate files");
    Sha256 hash;
    sha_init(&hash);
    size_t rows = 0;
    for (int i = 1; i < argc; ++i) {
        FILE *file = fopen(argv[i], "rb");
        check(file != NULL, "cannot open file");
        size_t initial = rows;
        char line[MAX_LINE+1];
        size_t used = 0;
        int byte;
        while ((byte = fgetc(file)) != EOF) {
            check(used < MAX_LINE && byte > 0 && byte < 128, "line framing");
            line[used++] = (char)byte;
            if (byte == '\n') {
                line[used] = '\0';
                verify(line);
                sha_update(&hash, (const unsigned char *)line, used);
                ++rows;
                used = 0;
            }
        }
        check(!ferror(file) && !used && rows != initial, "incomplete input");
        check(fclose(file) == 0, "file close error");
    }
    char hex[65];
    sha_final(&hash, hex);
    printf("%s  %zu\n", hex, rows);
    return 0;
}
