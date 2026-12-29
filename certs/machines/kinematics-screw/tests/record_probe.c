/* Link the production parser and algebra with a recoverable failure sink.
   The probe has no file digest, coverage table, or access to the original. */
#include "records.h"
#include <setjmp.h>
#include <stdio.h>
#include <stdlib.h>

static jmp_buf next;
void check(int ok, const char *why) {
    if (ok) return;
    if (strstr(why,"overflow") || strstr(why,"zero denominator") ||
        strstr(why,"syntax") || strstr(why,"range") || strstr(why,"noncanonical")) {
        fprintf(stderr,"unexpected rejection: %s\n",why);
        exit(2);
    }
    longjmp(next,1);
}
static int rejected(char *line) {
    if (setjmp(next)) return 1;
    Q first;
    record(line,&first);
    return 0;
}
int main(void) {
    size_t count = 0;
    char raw[LINE_CAP+1];
    while (fgets(raw,sizeof raw,stdin)) {
        char *end = strchr(raw,'\n');
        if (!end) return 2;
        *end = '\0';
        if (!rejected(raw)) {
            fprintf(stderr,"surviving mutant %zu (%s)\n",count+1,raw);
            return 1;
        }
        ++count;
    }
    if (ferror(stdin)) return 2;
    printf("%zu\n",count);
    return 0;
}
