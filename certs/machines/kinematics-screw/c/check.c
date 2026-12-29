#include "exact.h"
#include <stdio.h>
#include <stdlib.h>

void check(int ok, const char *reason) {
    if (!ok) {
        fprintf(stderr, "reject: %s\n", reason);
        exit(1);
    }
}
