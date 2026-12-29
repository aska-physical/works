"""Non-verifying illustration of binary64 rounding in the DRIFT record."""
from fractions import Fraction
from pathlib import Path


def demonstrate():
    data = Path(__file__).resolve().parents[1] / "data" / "certificates.txt"
    row = next(line for line in data.read_text("ascii").splitlines()
               if line.startswith("DRIFT "))
    n0, ns, high, low, pairs, _, co, si = map(Fraction, row.split()[1:9])
    print(f"{pairs} pairs, L={low}, H={high}, cos={co}, sin={si}")
    for scalar in (Fraction, float):
        y0, ys, cosine, sine = map(scalar, (n0, ns, co, si))
        a, b, c, d = map(scalar, (1, 0, 0, 1))
        for index in [scalar(low), scalar(high)] * int(pairs):
            u, v = sine/index, sine*index
            a, b, c, d = (a*cosine - b*v, a*u + b*cosine,
                          c*cosine + d*v, d*cosine - c*u)
        den = (y0*a + ys*d)**2 + (y0*ys*b + c)**2
        reflectance = ((y0*a - ys*d)**2 + (y0*ys*b - c)**2) / den
        transmission = 4*y0*ys / den
        print(scalar.__name__, "det-1 =", a*d+b*c-1,
              "R+T-1 =", reflectance+transmission-1)


if __name__ == "__main__":
    demonstrate()
