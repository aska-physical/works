"""Optional binary64 contrast. Neither verifier imports this module."""

from fractions import Fraction
import sys


def overhead_determinant(t):
    # Link lengths 3 and 4. Fix t3 = t5 = -1 so sin(theta3) = sin(theta5) = -1.
    c = (1 - t*t) / (1 + t*t)
    s = 2*t / (1 + t*t)
    return 12*(3*c + 4*s)


if __name__ == "__main__":
    if (sys.float_info.radix, sys.float_info.mant_dig, sys.float_info.max_exp) != (2, 53, 1024):
        raise SystemExit("This illustration requires binary64.")
    print("t2  exact_det  rounded_t2  binary64_det")
    for step in (0, Fraction(1, 2**60)):
        t2 = Fraction(-1, 3) + step
        print(t2, overhead_determinant(t2), float(t2), overhead_determinant(float(t2)))
