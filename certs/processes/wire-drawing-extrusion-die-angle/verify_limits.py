"""Independently derive the canonical limits certificate and check every byte."""

from fractions import Fraction as Q
import json
import sys


def check(ok, label):
    if not ok:
        raise ValueError(label)


def taylor(order):
    # Horner evaluation of the alternating exponential polynomial.
    acc = Q(1)
    for divisor in range(order, 0, -1):
        acc = 1 - acc / divisor
    return acc


def enclosure(x, power, n):
    """Verify the recorded log(x**power) interval against an unrounded sum."""
    # Reconstruct the prescribed decimal endpoints by signed integer division.
    def endpoint(y, side):
        p, q = y.numerator - y.denominator, y.numerator + y.denominator
        v = side * 10**n * p // q
        total = 0
        for i in range(n):
            total += v // (2 * i + 1)
            v = v * p * p // (q * q)
        if side < 0:
            total += 9 * v // (16 * n + 8)
        return Q(side * 2 * total, 10**n)

    y, k = x**power, 0
    while y >= 2:
        y /= 2
        k += 1
    low, high = (endpoint(y, s) + k * endpoint(Q(2), s) for s in (1, -1))

    # Use x directly without range reduction. Evaluate the odd polynomial
    # by Horner's rule and bound the entire tail by a geometric series.
    t = (x - 1) / (x + 1)
    count = 2 * n + 5
    acc = 0
    for j in reversed(range(count)):
        acc = Q(1, 2 * j + 1) + t * t * acc
    partial = 2 * power * t * acc
    tail = 2 * power * t**(2 * count + 1) / (1 - t * t)
    check(low < partial < partial + tail < high, "log enclosure")
    check(high - low < Q(1, 10**32), "log precision")
    return low, high


def draw(entry, exit_diameter, n):
    d = Q(entry, exit_diameter)
    removed = (d * d - 1) / (d * d)
    a, b = taylor(n + 1), taylor(n)
    check(0 < b - a < Q(1, 10**48), "exponential precision")
    low, high = enclosure(d, 2, n)
    if removed > 1 - a:
        check(low > 1, "failed obstruction")
        result = "breakage"
    else:
        check(removed < 1 - b and high < 1, "failed tensile reserve")
        result = "below"
    return dict(D0=entry, Df=exit_diameter, terms=n, verdict=result,
                retained_area=str(1 - removed), reduction=str(removed),
                exp_minus_one=[str(a), str(b)], limit=[str(1 - b), str(1 - a)],
                strain=[str(low), str(high)], reserve=[str(1 - high), str(1 - low)])


def decode(bits):
    exponent, mantissa = divmod(bits, 2**23)
    check(0 < exponent < 255, "positive normal word required")
    return (2**23 + mantissa) * Q(2)**(exponent - 150)


def verify_round(x, bits):
    """Each even significand owns both midpoints, each odd one neither."""
    y = decode(bits)
    left = decode(bits - 1) + y
    right = y + decode(bits + 1)
    check(left < 2 * x < right or
          (bits % 2 == 0 and 2 * x in (left, right)), "rounding cell")


def rounding():
    base = 0x3FD3094C
    d = Q(17793, 10792)
    verify_round(d, base)
    edges = [(decode(b) + decode(b + 1)) / 2 for b in (base, base + 1)]
    verify_round(edges[0], base)
    verify_round(edges[1], base + 2)
    paths = []
    for ratio, area, stress, factor in (
            (base,     0x402DF854, 0x3F7FFFFF, 0x3F800001),
            (base + 1, 0x402DF855, 0x3F800000, 0x3F800000),
            (base + 2, 0x402DF857, 0x3F800002, 0x3F7FFFFC)):
        verify_round(decode(ratio)**2, area)
        bounds = enclosure(decode(area), 1, 40)
        for bound in bounds:
            verify_round(bound, stress)
        verify_round(1 / decode(stress), factor)
        paths.append(dict(ratio=hex(ratio), area=hex(area), stress=hex(stress),
                          factor=hex(factor), factor_minus_one=str(decode(factor) - 1),
                          log_before_rounding=list(map(str, bounds))))
    low, high = enclosure(d, 2, 40)
    check(1 / low < 1 < decode(0x3F800001), "sign reversal")
    return dict(D0=17793, Df=10792, paths=paths, midpoints=list(map(str, edges)),
                exact_factor_minus_one=[str(1 / high - 1), str(1 / low - 1)],
                rounded_factor_minus_one=paths[0]["factor_minus_one"])


def verify(args):
    check(len(args) <= 1, "expected at most one certificate file")
    edge = 6065306597126334236037995349911804534419
    rows = [draw(a, b, 40) for a, b in [(5, 4), (3, 2), (3, 1), (17793, 10792)]]
    rows.extend(draw(10**40, b, 80) for b in (edge, edge + 1))
    expected = dict(passes=rows, binary32=rounding())
    canonical = json.dumps(expected, sort_keys=True, indent=2).encode() + b"\n"
    with open(args[0] if args else "certificates/limits.json", "rb") as f:
        check(f.read(len(canonical) + 1) == canonical, "limits certificate")


if __name__ == "__main__":
    try:
        verify(sys.argv[1:])
    except (ValueError, OSError) as err:
        sys.exit(f"rejected {err}")
    print("Verified six ideal passes and three binary32 rounding paths")
