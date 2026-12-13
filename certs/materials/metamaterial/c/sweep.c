/* Four exact fixed-point transfer matrices per vector.
   x = i/D, i = 0,...,4*D-1. Each site is multiplied by D.
   The product entries are bounded by 22 D^2, the trace by 10 D^2.
   Even 2 (22 D^2)^2 fits int64_t. */
#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>

typedef int32_t lanes __attribute__((vector_size(16)));
enum { D = 4096, S = D * D };

int main(void) {
    for (int i = 0; i < 4*D; i += 4) {
        lanes x = {i, i+1, i+2, i+3};
        lanes f1 = -x, f2 = -2*x;
        lanes a = (D + f2)*(D + f1) + D*f1;
        lanes b = (D + f2)*D + S;
        lanes c = f2*(D + f1) + D*f1;
        lanes d = f2*D + S;
        lanes trace = a + d;
        for (int j = 0; j < 4; j++) {
            int64_t det = (int64_t)a[j]*d[j] - (int64_t)b[j]*c[j];
            if (det != (int64_t)S*S) return EXIT_FAILURE;
            int64_t disc = (int64_t)trace[j]*trace[j] - INT64_C(4)*S*S;
            int label = (disc > 0) - (disc < 0);
            printf("%d %" PRId32 " %" PRId32 " %" PRId32 " %" PRId32
                   " %" PRId32 " %" PRId64 " %d\n",
                   i+j, a[j], b[j], c[j], d[j], trace[j], disc, label);
        }
    }
    return fflush(stdout) || ferror(stdout) ? EXIT_FAILURE : EXIT_SUCCESS;
}
