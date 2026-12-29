#include "cert.h"
#include <limits.h>
#include <stdio.h>

int main(void)
{
    const char *a[] = {"1", "3", "2"};
    const char *d[] = {"12", "-4", "0"};
    const char *unit[] = {"5", "-6", "5"};
    const char *outside[] = {"8", "-14", "3"};
    const char *bad[] = {"-0", "1"};
    const char *large[] = {
        "999999999999999999999999999999999999999999999999999999999999999999999999",
        "103", "-11", "-1", "77", "0", "-3", "509", "-2"
    };
    const char *k[] = {"-1", "0"}, *q[] = {"3", "1"};
    const char *eye[] = {"2", "0", "0", "2"};
    if (cert_reflections(d, 2, k, q) != 1 || cert_reflections(a, 2, k, q) != 0 ||
        cert_bank(eye, "2", k, k, 2) != 1 || cert_bank(eye, "3", k, k, 2) != 0 ||
        cert_response(a, a, 2, k, k, 2) != 1 || cert_response(a, d, 2, k, k, 2) != 0)
        return 1;
    if (cert_schur(large, 8) != 1 || cert_schur(d, 2) != 1 ||
        cert_schur(unit, 2) != 0 || cert_schur(outside, 2) != -1 ||
        cert_hurwitz(a, 2) != 1 || cert_hurwitz(unit, 2) != -1 ||
        cert_tustin(a, d, 2, 1, 1) != 1 || cert_tustin(a, d, 2, 1, 2) != 0 ||
        cert_tustin(large, large, 8, INT_MAX, INT_MAX) != 0 ||
        cert_schur(bad, 1) != -2 || cert_schur(NULL, 2) != -2 ||
        cert_schur(large, 9) != -2 || cert_hurwitz(a, -1) != -2 ||
        cert_tustin(a, d, 2, 0, 1) != -2)
        return 1;
    puts("Exact determinant and substitution checks passed");
    return 0;
}
