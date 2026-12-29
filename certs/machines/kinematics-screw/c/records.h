#ifndef RECORDS_H
#define RECORDS_H
#include "exact.h"

enum { LINE_CAP = 4096 };
/* The mutable input is NUL-terminated with no newline. Leaves tag in line. */
void record(char *line, Q *first);
#endif
