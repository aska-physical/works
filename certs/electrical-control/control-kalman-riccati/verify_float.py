"""Check the two failure modes with rational arithmetic and integer rounding."""

import json
from fractions import Fraction as Q
from pathlib import Path


class Invalid(ValueError):
    """A witness violates the stated computation or sign conditions."""


def require(ok, reason):
    if not ok:
        raise Invalid(reason)


class Binary:
    """Nearest, ties to even. Reject values outside the normal-or-zero domain."""

    def __init__(self, bits):
        require(type(bits) is int and bits in (32, 64), "width")
        self.bits = bits
        self.trailing, self.bias = (23, 127) if bits == 32 else (52, 1023)

    def split(self, x):
        if not x:
            return Q(0), 0
        sign = -1 if x < 0 else 1
        a = abs(Q(x))
        e = a.numerator.bit_length() - a.denominator.bit_length()
        if a < Q(2)**e:
            e -= 1
        require(e >= 1 - self.bias, "subnormal operand")
        unit = Q(2)**(e - self.trailing)
        scaled = a / unit
        significand, remainder = divmod(scaled.numerator, scaled.denominator)
        twice = 2 * remainder
        if twice > scaled.denominator or (twice == scaled.denominator and significand % 2):
            significand += 1
        value = sign * significand * unit
        if significand == (2 << self.trailing):
            significand >>= 1
            e += 1
        require(e <= self.bias, "overflow")
        code = ((e + self.bias) << self.trailing) + significand - (1 << self.trailing)
        if sign < 0:
            code |= 1 << (self.bits - 1)
        return value, code

    def round(self, x):
        return self.split(x)[0]

    def encode(self, x):
        value, code = self.split(x)
        require(value == x, "unrounded stage")
        return f"{code:0{self.bits // 4}x}"


def det(m):
    return m[0] * m[3] - m[1] * m[2]


def positive(m):
    return m[1] == m[2] and m[0] > 0 and det(m) > 0


def posterior(p, h, r):
    # Invert the updated precision directly in the nominal rational problem.
    a, b = h
    scale = Q(1, p*p - 1)
    u = p * scale + a*a / r
    v = -scale + a*b / r
    w = p * scale + b*b / r
    denom = u*w - v*v
    require(u > 0 and denom > 0, "precision")
    return w / denom, -v / denom, -v / denom, u / denom


def verify(row):
    require(set(row) == {"case", "bits", "h", "p", "r", "stages", "det", "exact"},
            "schema")
    fp = Binary(row["bits"])
    rnd = fp.round
    p, h, r = row["p"], tuple(map(Q, row["h"])), Q(row["r"])
    require(type(p) is int and p > 1 and len(h) == 2, "prior or sensor")
    require(row["h"] == list(map(str, h)) and row["r"] == str(r), "rational encoding")
    require(r == Q(1, 10**(8 if fp.bits == 32 else 12)), "noise")
    exact = posterior(p, h, r)
    require(positive(exact) and row["exact"] == list(map(str, exact)), "posterior")
    require(rnd(p) == p and tuple(map(rnd, h)) == h, "inexact prior or sensor")
    noise = rnd(r)
    require(noise > 0 and positive(posterior(p, h, noise)), "represented inputs")

    # Evaluate each dot with two rounded products and one rounded addition.
    def dot(x, y):
        return rnd(rnd(x[0] * y[0]) + rnd(x[1] * y[1]))

    prior = ((p, 1), (1, p))
    cross = tuple(dot(pair, h) for pair in prior)
    signal = dot(h, cross)
    s = rnd(signal + noise)
    require(s == signal and s > 0, "sensor noise must disappear in the sum")
    gain = tuple(rnd(x / s) for x in cross)
    m = tuple(tuple(rnd(int(i == j) - rnd(g * t)) for j, t in enumerate(h))
              for i, g in enumerate(gain))
    naive = tuple(dot(pair, col) for pair in m for col in prior)
    left = tuple(dot(pair, col) for pair in (naive[:2], naive[2:]) for col in m)
    kr = tuple(rnd(g * noise) for g in gain)
    right = tuple(rnd(x * y) for x in kr for y in gain)
    joseph = tuple(rnd(x + y) for x, y in zip(left, right))

    stages = {
        "P": (p, 1, 1, p), "H": h, "R": [noise], "PHt": cross, "S": [s],
        "K": gain, "M": m[0] + m[1], "naive": naive, "MPMt": left,
        "KR": kr, "KRKt": right, "joseph": joseph,
    }
    require(row["stages"] == {k: list(map(fp.encode, v)) for k, v in stages.items()},
            "operation replay")
    require(row["det"] == {"naive": str(det(naive)), "joseph": str(det(joseph)),
                           "exact": str(det(exact))}, "determinant")
    require(positive(joseph) and det(naive) < 0, "covariance signs")
    if row["case"] == "symmetric":
        require(naive[1] == naive[2] and naive[0] > 0 and naive[3] > 0,
                "symmetric indefinite witness")
    else:
        require(row["case"] == "asymmetric", "unknown obstruction")
        ulp = Q(1, 1 << fp.trailing)
        require(h[1] == 0 and m[0][0] == -ulp and naive[:3] == (-p*ulp, -ulp, 0),
                "asymmetry and negative variance")


def faults(item):
    """Change one leaf at a time, including every saved floating-point word."""
    if isinstance(item, dict):
        for key, value in item.items():
            for bad in faults(value):
                yield {**item, key: bad}
    elif isinstance(item, list):
        for index, value in enumerate(item):
            for bad in faults(value):
                yield item[:index] + [bad] + item[index+1:]
    elif isinstance(item, int):
        yield 96 - item if item in (32, 64) else item + 1
    elif item in ("asymmetric", "symmetric"):
        yield "symmetric" if item == "asymmetric" else "asymmetric"
    elif len(item) in (8, 16) and "/" not in item:
        yield item[:-1] + format(int(item[-1], 16) ^ 1, "x")
    else:
        yield str(Q(item) + 1)


def main():
    for width in (32, 64):
        fp = Binary(width)
        half = Q(1, 2 << fp.trailing)
        require(fp.round(1 + half) == 1 and fp.round(1 + 3*half) == 1 + 4*half
                and fp.round(-2 + half) == -2, "ties to even or exponent carry")
    data = Path(__file__).resolve().parent / "data" / "float.jsonl"
    rows = []
    for line in data.read_text(encoding="ascii").splitlines():
        row = json.loads(line)
        require(line == json.dumps(row, sort_keys=True, separators=(",", ":")),
                "noncanonical JSON")
        rows.append(row)
    count = 0
    for row in rows:
        verify(row)
        for bad in faults(row):
            try:
                verify(bad)
            except Invalid:
                count += 1
            else:
                raise Invalid("undetected fault")
    require([(row["bits"], row["case"]) for row in rows] ==
            [(bits, case) for bits in (32, 64) for case in ("asymmetric", "symmetric")],
            "missing or reordered witness")
    print(f"float PASS witnesses={len(rows)} mutations={count}")


if __name__ == "__main__":
    main()
