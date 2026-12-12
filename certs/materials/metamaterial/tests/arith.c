#include "../c/rational.h"

/* For the named failures, successful return would mean a guard was bypassed. */
int main(int argc, char **argv) {
    require(argc == 2, "expected scenario");
    const char *test = argv[1];
    if (!strcmp(test, "valid")) {
        Q x = q(IMAX-1, IMAX);
        Q y = q(IMAX-2, IMAX-1);
        require(cmp(x, y) > 0 && cmp(neg(x), neg(y)) < 0, "large comparison");
        require(eq(mul(x, q(IMAX, IMAX-1)), qi(1)), "cross cancellation");
        require(eq(add(x, q(1, IMAX)), qi(1)), "common denominator");
        require(eq(divq(x, neg(x)), qi(-1)), "division sign");
        require(eq(sub(qi(-IMAX), qi(-IMAX)), qi(0)), "subtraction");
        for (int a = -12; a <= 12; ++a)
            for (int b = 1; b <= 12; ++b)
                for (int c = -12; c <= 12; ++c)
                    for (int d = 1; d <= 12; ++d) {
                        Q p = q(a, b), r = q(c, d);
                        int cross = a*d - c*b;
                        require(cmp(p, r) == (cross > 0) - (cross < 0), "comparison");
                        require(eq(add(p,r), q(a*d+b*c,b*d)), "sum");
                        require(eq(mul(p,r), q(a*c,b*d)), "product");
                        if (c) require(eq(divq(p,r), q(a*d,b*c)), "quotient");
                    }
    } else if (!strcmp(test, "sum")) (void)checked_add(IMAX, 1);
    else if (!strcmp(test, "product")) (void)checked_mul(IMAX, 2);
    else if (!strcmp(test, "min")) (void)checked_add(-IMAX, -1);
    else if (!strcmp(test, "minmul")) (void)checked_mul(-2, IMAX/2+1);
    else if (!strcmp(test, "denominator")) (void)mul(q(1, IMAX), q(1, 2));
    else if (!strcmp(test, "zero")) (void)q(1, 0);
    else if (!strcmp(test, "reciprocal")) (void)divq(qi(1), qi(0));
    else if (!strcmp(test, "minnum")) (void)q(-IMAX-1, 2);
    else if (!strcmp(test, "minden")) (void)q(1, -IMAX-1);
    else return 2;
    return 0;
}
