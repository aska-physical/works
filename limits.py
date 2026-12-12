"""Exact single-pass obstruction and a nearest-even binary32 counterexample."""

from fractions import Fraction as F
import json
import sys


def require(condition, explanation):
    if not condition:
        raise ArithmeticError(explanation)


def exp_minus_one(n):
    """Adjacent odd and even Taylor sums enclose exp(-1) strictly."""
    require(n > 0 and n % 2 == 0, "even order required")
    total = term = F(1)
    for j in range(1, n + 1):
        term = -term / j
        total += term
    return total - term / (n + 1), total


def log_bounds(x, n):
    """Bound log(x) for rational x > 1 using n odd powers per series."""
    require(x > 1, "area ratio must exceed one")
    k = x.numerator.bit_length() - x.denominator.bit_length()
    if x < 1 << k:
        k -= 1
    unit = 10 ** n

    def series(y):
        # log(y) = 2 sum z^(2j+1)/(2j+1), with 0 <= z <= 1/3.
        z = (y - 1) / (y + 1)
        require(0 <= z <= F(1, 3), "range reduction failed")
        # Work outwards on an integer grid to bound the size of the powers.
        def upper(t):
            return -(-t // 1)

        a, b = (unit * z) // 1, upper(unit * z)
        square = z * z
        lo = hi = 0
        for j in range(1, 2 * n, 2):
            lo += a // j
            hi -= -b // j
            a, b = (a * square) // 1, upper(b * square)
        # Every remaining denominator is at least 2n+1. Subsequent
        # powers shrink by at least a factor of nine.
        hi += upper(F(9 * b, 8 * (2 * n + 1)))
        return 2 * lo, 2 * hi

    a, b = series(F(2))
    c, d = series(x / (1 << k))
    return F(k * a + c, unit), F(k * b + d, unit)


def pair(lo, hi):
    require(lo < hi, "empty interval")
    return [str(lo), str(hi)]


def witness(d0, df):
    """Refine until area retention and stress independently decide the pass."""
    if not 0 < df < d0:
        raise ValueError("require 0 < Df < D0")
    retained = F(df, d0) ** 2
    n = 40
    while True:
        el, eu = exp_minus_one(n)
        sl, su = log_bounds(1 / retained, n)
        if el <= retained <= eu or sl <= 1 <= su or su - sl >= F(1, 10**32):
            n *= 2
            continue
        require(0 < el < eu < 1 and eu - el < F(1, 10**48), "exp bounds")
        require(0 <= sl < su, "strain bounds")
        require((retained < el) == (sl > 1), "area and strain disagree")
        return {
            "D0": d0,
            "Df": df,
            "retained_area": str(retained),
            "reduction": str(1 - retained),
            "terms": n,
            "exp_minus_one": pair(el, eu),
            "limit": pair(1 - eu, 1 - el),
            "strain": pair(sl, su),
            "reserve": pair(1 - su, 1 - sl),
            "verdict": "breakage" if sl > 1 else "below",
        }


def exponent(x):
    """Unbiased binary exponent for the positive normal range used here."""
    e = x.numerator.bit_length() - x.denominator.bit_length()
    if x < F(2) ** e:
        e -= 1
    require(-126 <= e <= 127, "outside normal range")
    return e


def nearest32(x):
    step = F(2) ** (exponent(x) - 23)
    y = x / step
    q, r = divmod(y.numerator, y.denominator)
    if 2 * r > y.denominator or (2 * r == y.denominator and q % 2):
        q += 1
    return q * step


def word(x):
    e = exponent(x)
    significand = x * F(2) ** (23 - e)
    require(significand.denominator == 1, "not an exact binary32")
    bits = ((e + 127) << 23) | (int(significand) - (1 << 23))
    return f"0x{bits:08x}"


def rounded_path(ratio):
    area = nearest32(ratio ** 2)
    lo, hi = log_bounds(area, 40)
    stress = nearest32(lo)
    require(stress == nearest32(hi), "ambiguous logarithm rounding")
    factor = nearest32(1 / stress)
    return {
        "ratio": word(ratio),
        "area": word(area),
        "log_before_rounding": pair(lo, hi),
        "stress": word(stress),
        "factor": word(factor),
        "factor_minus_one": str(factor - 1),
    }


def reversal():
    d0, df = 17793, 10792
    require(nearest32(F(d0)) == d0 and nearest32(F(df)) == df, "input rounding")
    ratio = nearest32(F(d0, df))
    require(word(ratio) == "0x3fd3094c", "wrong ratio")
    lo, hi = log_bounds(F(d0, df) ** 2, 40)
    require(lo > 1, "exact pass must exceed the limit")

    # The middle significand is odd. Both midpoint ties round outwards.
    ulp = F(1, 1 << 23)
    left = ratio + ulp / 2
    right = ratio + 3 * ulp / 2
    require(nearest32(left) == ratio, "left tie")
    require(nearest32(right) == ratio + 2 * ulp, "right tie")
    paths = [rounded_path(ratio + i * ulp) for i in range(3)]
    require([p["factor"] for p in paths] ==
            ["0x3f800001", "0x3f800000", "0x3f7ffffc"], "factor thresholds")
    return {
        "D0": d0,
        "Df": df,
        "exact_factor_minus_one": pair(1 / hi - 1, 1 / lo - 1),
        "rounded_factor_minus_one": paths[0]["factor_minus_one"],
        "midpoints": [str(left), str(right)],
        "paths": paths,
    }


def certificate():
    # The last two adjacent diameters straddle the limit and force refinement.
    near = 6065306597126334236037995349911804534419
    passes = [witness(d0, df) for d0, df in
              [(5, 4), (3, 2), (3, 1), (17793, 10792),
               (10**40, near), (10**40, near + 1)]]
    require([p["verdict"] for p in passes] ==
            ["below", "below", "breakage", "breakage", "breakage", "below"],
            "unexpected pass verdict")
    return {"passes": passes, "binary32": reversal()}


def main(args):
    if not args:
        result = certificate()
    elif (len(args) == 3 and args[0] == "--pass"
          and all(s.isascii() and s.isdecimal() for s in args[1:])):
        # Large diameter squares and factorials can exceed the interpreter's
        # decimal conversion limit even when the input integers fit it.
        if hasattr(sys, "set_int_max_str_digits"):
            sys.set_int_max_str_digits(0)
        result = witness(int(args[1]), int(args[2]))
    else:
        raise ValueError("usage: limits.py [--pass D0 Df]")
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except ValueError as exc:
        print(exc, file=sys.stderr)
        sys.exit(2)
