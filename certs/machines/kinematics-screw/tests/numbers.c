#include "exact.h"

/* All one-argument invocations must reject cleanly before undefined behavior. */
int main(int argc, char **argv) {
    I high = ((I)1 << 126) - 1;
    I limit = high + high + 1;
    if (argc == 1) {
        check(eq(add(z(-limit),z(limit)),z(0)), "cancellation");
        check(eq(mul(q(limit,3),q(3,limit)),z(1)), "cross cancellation");
        check(eq(q(9,-12),q(-3,4)), "normalization");
        Q entries[] = {z(0),z(1),z(1),z(0)};
        Mat m = readmat(entries,2,2);
        check(eq(det(m),z(-1)) && meq(inv(m),m), "pivot permutation");
        return 0;
    }
    if (!strcmp(argv[1],"sum")) add(z(limit),z(1));
    if (!strcmp(argv[1],"min")) z(-limit-1);
    if (!strcmp(argv[1],"denominator")) q(1,0);
    if (!strcmp(argv[1],"product")) mul(z(-limit),z(2));
    if (!strcmp(argv[1],"division")) divide(z(1),z(0));
    if (!strcmp(argv[1],"size")) mat(7,2);
    if (!strcmp(argv[1],"inverse")) inv(mat(2,2));
    return 2;
}
