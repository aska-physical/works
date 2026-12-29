#include "records.h"

static I magnitude(const char **cursor) {
    const char *p = *cursor;
    check(*p >= '0' && *p <= '9', "number syntax");
    I a = 0;
    do {
        check(!__builtin_mul_overflow(a,(I)10,&a) &&
              !__builtin_add_overflow(a,(I)(*p-'0'),&a), "number range");
        ++p;
    } while (*p >= '0' && *p <= '9');
    check(p == *cursor + 1 || **cursor != '0', "leading zero");
    *cursor = p;
    return a;
}

static Q number(const char **cursor) {
    const char *p = *cursor;
    int negative = *p == '-';
    if (negative) ++p;
    I a = magnitude(&p), d = 1;
    check(a || !negative, "negative zero");
    if (*p == '/') {
        ++p;
        d = magnitude(&p);
        check(d > 1, "denominator range");
    }
    check(!*p || *p == ' ', "field separator");
    Q value = q(negative ? -a : a,d);
    check(value.d == d, "noncanonical number");
    *cursor = p;
    return value;
}

void record(char *line, Q *first) {
    char *end = strchr(line,' ');
    check(end != NULL, "record header");
    *end = '\0';
    const char *p = end+1;
    Q x[68];
    int n = 0;
    for (;;) {
        check(n < 68, "too many fields");
        x[n++] = number(&p);
        if (!*p) break;
        ++p;
    }
    *first = x[0];
    if (!strcmp(line,"planar") || !strcmp(line,"bennett") || !strcmp(line,"broken"))
        linkages(line,x,n);
    else if (!strcmp(line,"arm") || !strcmp(line,"platform"))
        singular(line,x,n);
    else
        motors(line,x,n);
}
