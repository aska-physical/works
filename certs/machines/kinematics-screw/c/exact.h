#ifndef EXACT_H
#define EXACT_H
#include <stdint.h>
#include <stddef.h>
#include <string.h>
typedef __int128 I;
typedef struct { I n, d; } Q;
typedef struct { int r, c; Q a[6][6]; } Mat;
typedef struct { Q x[3]; } Vec;
void check(int ok, const char *reason);
Q q(I n, I d);
Q z(I n);
Q add(Q a, Q b);
Q sub(Q a, Q b);
Q mul(Q a, Q b);
Q divide(Q a, Q b);
Q neg(Q a);
int eq(Q a, Q b);
int zero(Q a);
int cmp(Q a, Q b);
void cs(Q t, Q *cosine, Q *sine);
Vec vec(Q a, Q b, Q c);
Vec vadd(Vec a, Vec b);
Vec vsub(Vec a, Vec b);
Vec scale(Q s, Vec a);
Vec cross(Vec a, Vec b);
Q dot(Vec a, Vec b);
int veq(Vec a, Vec b);
Mat mat(int r, int c); /* zero matrix */
Mat eye(int n);
Mat mm(Mat a, Mat b);
Mat transpose(Mat a);
int meq(Mat a, Mat b);
Q det(Mat a); /* Bareiss */
int rank(Mat a);
Mat inv(Mat a);
Mat nullspace(Mat a); /* basis vectors as columns */
Mat readmat(const Q *x, int r, int c); /* row-major */
void linkages(const char *tag, const Q *x, int n);
void singular(const char *tag, const Q *x, int n);
void identities(void);
void motors(const char *tag, const Q *x, int n);
#endif
