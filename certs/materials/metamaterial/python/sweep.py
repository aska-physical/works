"""Exact reference for the two-site grid with masses 1,2 and unit springs."""
from fractions import Fraction

D = 4096


def sweep():
    scale = D**2
    for i in range(4*D):
        x = Fraction(i, D)
        a = 1 - 4*x + 2*x*x
        b = 2 - 2*x
        c = 2*x*x - 3*x
        d = 1 - 2*x
        if a*d - b*c != 1:
            raise ValueError("sweep determinant")
        delta = a+d
        disc = delta**2 - 4
        row = [y*scale for y in (a, b, c, d, delta)] + [disc*scale**2]
        if any(y.denominator != 1 for y in row):
            raise ValueError("nonintegral grid result")
        yield (i, *(y.numerator for y in row), (disc > 0) - (disc < 0))


if __name__ == "__main__":
    for values in sweep():
        print(*values)
