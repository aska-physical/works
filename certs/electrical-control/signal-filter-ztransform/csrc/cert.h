#ifndef CERT_H
#define CERT_H

/*
 * Coefficients are canonical signed decimal integers (at most 72 digits)
 * after clearing a common denominator. Supply degree + 1 entries, degree
 * 1..8. Both tests return 1 on positive leading minors, 0 or -1 for the
 * first zero or negative minor, and -2 for invalid input. Analog polynomials
 * must have positive leading coefficient. Neither test counts outside roots.
 */
int cert_schur(const char *const a[], int degree);
int cert_hurwitz(const char *const a[], int degree);

/* Jointly clear the denominators of analog and digital coefficients.
 * Returns 1 on identity, 0 on mismatch, -2 on invalid input. */
int cert_tustin(const char *const analog[], const char *const digital[],
                int degree, int period_num, int period_den);

/* Identity checks return 1, 0 or -2 as above. The 72-digit limit applies.
 * Reconstruct A up to scale from k_1..k_n, each with positive denominator. */
int cert_reflections(const char *const a[], int degree,
                     const char *const num[], const char *const den[]);

/* Check A*y = B*x, zero history, 1..32 samples. Joint scales for A,B and
 * for x,y respectively. Pad the shorter polynomial to the same length. */
int cert_response(const char *const a[], const char *const b[], int degree,
                  const char *const x[], const char *const y[], int length);

/* Check M x = scale y and mutually orthogonal, nonzero rows. The matrix
 * is row-major, square, dimension 1..8. Joint scale for x,y. */
int cert_bank(const char *const matrix[], const char *scale,
              const char *const x[], const char *const y[], int dimension);

#endif
