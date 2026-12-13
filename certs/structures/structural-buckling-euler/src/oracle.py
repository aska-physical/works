"""Independent fixed-point reference using exact five-point quadrature."""

from fractions import Fraction as Q


def _gram(order, scale):
    # Derivatives of the four endpoint interpolation functions on [0,1].
    def shape(z):
        if order == 1:
            return (6*z*(z-1), (3*z-1)*(z-1), 6*z*(1-z), z*(3*z-2))
        return (12*z-6, 6*z-4, 6-12*z, 6*z-2)

    # Boole's rule is exact through degree five. The largest degree here is four.
    samples = [shape(Q(i, 4)) for i in range(5)]
    weights = (7, 32, 12, 32, 7)

    def coefficient(i, j):
        value = Q(scale, 90) * sum(w * s[i] * s[j] for w, s in zip(weights, samples))
        if value.denominator != 1:
            raise ArithmeticError("inexact tick scale")
        return value.numerator

    return [[coefficient(i, j) for j in range(4)] for i in range(4)]


BENDING = _gram(2, 1)
GEOMETRIC = _gram(1, 30)


def _scatter(matrix, x):
    result = [0] * len(x)
    for start in range(0, len(x) - 2, 2):
        cell = x[start:start + 4]
        for i, row in enumerate(matrix):
            result[start + i] += sum(c * v for c, v in zip(row, cell))
    return result


def forms(x, p, q):
    """Return integer N, D, signed margin, Ax, Bx. No machine word limit."""
    if len(x) < 4 or len(x) % 2 or any(type(t) is not int for t in x):
        raise ValueError("expected integer displacement and slope pairs")
    if type(p) is not int or type(q) is not int or p < 0 or q < 1:
        raise ValueError("invalid load ratio")
    ax, bx = _scatter(BENDING, x), _scatter(GEOMETRIC, x)
    num = sum(u * v for u, v in zip(x, ax))
    den = sum(u * v for u, v in zip(x, bx))
    if num < 0 or den < 0:
        raise ArithmeticError("negative unshifted form")
    return num, den, q * num - p * den, ax, bx


def records():
    """Small replayable fixtures. Physical units use non-unit length and EI."""
    ell, ei, scale = Q(3, 4), Q(7, 3), 1024
    for n in (1, 2, 3, 5, 8, 13, 17, 32):
        # Samples of a quadratic and a signed, nonsmooth displacement.
        smooth = [v for j in range(n + 1) for v in (j*j, 2*j)]
        rough = [(127*j*j + 17*n) % 997 - 500 for j in range(2*n+2)]
        for x, p, q in ((smooth, 1, 10*n*n), (rough, n, 7)):
            num, den, margin, ax, bx = forms(x, p, q)
            energy = ei * num / (2 * ell**3 * scale**2)
            quotient = 30 * ei * num / (ell**2 * den)
            if x is smooth and (num != 4*n or den != 40*n**3 or margin != 0):
                raise ArithmeticError("quadratic patch failed")
            yield {"kind": "kernel", "elements": n, "scale": scale, "ell": ell,
                   "ei": ei, "x": x, "p": p, "q": q, "Ax": ax, "Bx": bx,
                   "numerator": num, "denominator": den, "margin": margin,
                   "energy": energy, "rayleigh": quotient}
