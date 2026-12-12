"""Isolated floating-point contrast. No certificate verifier imports this file."""
import sys


def forty(one):
    # m1=1, m2=3, k1=k2=1, lambda=1. Cell rows (-1,-1) and (-1,-2).
    x, y, z, t = one, 0*one, 0*one, one
    for _ in range(40):
        x, y, z, t = -x-z, -y-t, -x-2*z, -y-2*t
    return (x, y, z, t), x*t-y*z


if __name__ == "__main__":
    if sys.float_info.mant_dig != 53 or sys.float_info.max_exp != 1024:
        sys.exit("requires binary64")
    exact, unit = forty(1)
    approximate, lost = forty(1.0)
    print("integer ", exact, "det =", unit)
    print("binary64", approximate, "det =", lost)
    if unit != 1 or lost == 1.0:
        sys.exit("expected loss of unimodularity")
