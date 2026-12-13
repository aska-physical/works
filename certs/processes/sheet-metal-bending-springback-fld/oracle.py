"""Independent verifier. No imports from the producer, batch code or native code."""

from fractions import Fraction as F
import json


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def rational(value):
    require(type(value) is str, "fraction must be text")
    try:
        q = F(value)
    except ZeroDivisionError as error:
        raise ValueError("zero denominator") from error
    require(str(q) == value, "non-canonical fraction")
    return q


def keys(obj, fields):
    require(type(obj) is dict and set(obj) == set(fields.split()), "field set")


def numbers(obj, fields, extra=""):
    keys(obj, fields + " " + extra)
    return tuple(rational(obj[k]) for k in fields.split())


def cases(rows, inputs):
    require(type(rows) is list and len(rows) == len(inputs), "case count")
    return zip(rows, inputs)


def identities(polys):
    # Each side has degree at most three. Four distinct values suffice.
    degrees = {"retained": 3, "lost_derivative": 2, "swift_numerator": 2,
               "swift_denominator": 3, "major_gap_numerator": 1,
               "minor_gap_numerator": 2, "swift_above_plane_numerator": 3}
    keys(polys, " ".join(degrees))
    for name, degree in degrees.items():
        c = polys[name]
        require(type(c) is list and len(c) == degree + 1 and
                all(type(v) is int for v in c), "polynomial coefficients")
    for z in (-1, 0, 1, 2):
        p = {name: sum(a*z**i for i, a in enumerate(coeffs))
             for name, coeffs in polys.items()}
        require(p["retained"] == (1 + z)*(1 - 2*z)**2, "cubic")
        negative_slope = -sum(i*a*z**(i-1)
                              for i, a in enumerate(polys["retained"]) if i)
        require(negative_slope == p["lost_derivative"] == 3*(1-2*z)*(1+2*z),
                "monotonicity")
        # 8 times the quadratic is a square plus 15, hence strictly positive.
        q = 2*z*z - z + 2
        require(8*q == (4*z - 1)**2 + 15, "denominator sign")
        num, den = p["swift_numerator"], p["swift_denominator"]
        require(num == 2*(1 + z + z*z) and den == (1 + z)*q, "Swift")
        require(num - q == p["major_gap_numerator"] == 3*z, "major gap")
        require(z*(num - q) == p["minor_gap_numerator"] == 3*z*z, "minor gap")
        require(num - den == p["swift_above_plane_numerator"] ==
                z*(1 - z)*(1 + 2*z), "minimum")

    # After clearing denominators the fracture identity is multi-affine in
    # reduction, x and K. Check a full interpolation grid, including K = 1/2.
    for x in (0, 2):
        require(2*(2*x + 1) + 2 == 4*(x + 1), "neutral shift numerator")
        for k in (F(1, 4), F(1, 2)):
            for a in (F(1, 8), F(1, 3)):
                left = (1 - k)*(1 - a) - a*(x + k)
                right = (F(1, 2) - k) + (F(1, 2) - a*(1 + x))
                require(left == right, "fracture obstruction")


def geometry(rows):
    inputs = [(1, 16, 1), (1, 2, 12), (3, 2, 9), (4, 2, 8), (10**9, 1, 16)]
    for obj, expected in cases(rows, inputs):
        r, t, a, k, shift, arc, outer, inner = numbers(
            obj, "radius thickness angle k inward allowance outer inner")
        require((r, t, 8*a) == expected, "bend inputs")
        require(0 < k < F(1, 2) and 4*(r + t)*shift == t*t, "inward shift")
        require(arc == a*(r + t/2 - shift) and arc/a - r == k*t, "neutral arc")
        require((1 + outer)*arc == a*(r + t) and (1 + inner)*arc == a*r,
                "fibre lengths")


def cracking(rows):
    inputs = [("6061-T6", F(1, 8)), ("1100-O", F(2, 5)), ("DP980", F(1, 6)),
              ("DQSK", F(3, 8)), ("boundary", F(1, 4)), ("above-bound", F(9, 32))]
    for obj, expected in cases(rows, inputs):
        a, x, minimum, limit, outer, excess = numbers(
            obj, "reduction x minimum threshold outer excess", "grade obstruction")
        require((obj["grade"], a) == expected and x == 1, "fracture inputs")
        require((1 + limit)*(1 - a) == 1, "tensile volume")
        require(limit*(2*minimum + 1) == 1, "mid-plane bound")
        k = F(1, 2) - 1/(4 + 4*x)
        require((1 + outer)*(x + k) == 1 + x and excess == outer - limit,
                "outer surface")
        require(obj["obstruction"] is (x < minimum), "strict bound")
        if x < minimum:
            require(excess > 0, "sufficient fracture bound")
        if obj["grade"] == "boundary":
            require(x == minimum and excess > 0, "shift at equality")
        if obj["grade"] == "above-bound":
            require(x > minimum and excess > 0, "failure of converse")


def springback(rows):
    inputs = [(2, 1), (2, 2), (64, 2), (127, 2), (128, 2), (129, 2), (256, 2)]
    previous = 0
    for obj, expected in cases(rows, inputs):
        r, t, y, a, s, g, loss, final = numbers(
            obj, "radius thickness yield_ratio angle s retained lost final_angle",
            "elastic final_radius for_target_angle")
        require((r, 256*y) == expected and t == 2 and 2*a == 3, "spring inputs")
        require(s*t == r*y and g == (1 + s)*max(0, 1 - 2*s)**2, "retention")
        require(loss + g == 1 and (loss > previous or previous == loss == 1),
                "increasing springback")
        previous = loss
        require(obj["elastic"] is (g == 0) and final == a*g, "final angle")
        if g == 0:
            require(obj["final_radius"] is None and obj["for_target_angle"] is None,
                    "no permanent curvature")
        else:
            rf = rational(obj["final_radius"])
            load = rational(obj["for_target_angle"])
            require(r*a == rf*final and load*r == a*rf, "arc and compensation")


def necking(rows):
    for obj, i in cases(rows, range(-3, 5)):
        n, b, hill, swift, major, minor, gap, minor_gap = numbers(
            obj, "n beta hill swift major minor swift_minus_hill_major swift_minus_hill_minor")
        require(n*5 == 1 and 4*b == i, "limit inputs")
        require(hill + b*hill == n, "Hill")
        # Independently evaluate the plane-stress form using the stress ratio.
        alpha = (1 + 2*b)/(2 + b)
        require(swift*(4 - 3*alpha - 3*alpha**2 + 4*alpha**3) ==
                2*n*(2 - alpha)*(1 - alpha + alpha**2), "diffuse limit")
        require(major == (hill if i < 0 else swift) and minor == b*major, "branch")
        require(major >= n and (major == n) == (i in (0, 4)), "plane strain")
        require(gap == swift - hill and minor_gap == b*gap, "gap")
        if i < 0:
            require(gap < 0 < minor_gap and major + minor == n, "left branch")
        if i == -2:
            require(swift == n and hill == 2*n, "uniaxial counterexample")


def binary32(value, hexword):
    """Check the open rounding cell against both neighbours using integers."""
    require(type(hexword) is str and len(hexword) == 8, "word format")
    word = int(hexword, 16)
    require(f"{word:08x}" == hexword, "word spelling")

    def decode(bits):
        exponent = (bits >> 23) & 255
        require(0 < exponent < 255, "finite normal required")
        mantissa = (1 << 23) + (bits & 0x7fffff)
        return (-1 if bits >> 31 else 1)*mantissa*F(2)**(exponent - 150)

    v = decode(word)
    for neighbour in (word - 1, word + 1):
        require(abs(value - v) < abs(value - decode(neighbour)), "rounding cell")
    return v


def precision(rows):
    inputs = [(1610612752, -536870912, 1073741824),
              (1610612801, -536870943, 1073741887)]
    for obj, expected in cases(rows, inputs):
        x, y, n, margin, rounded = numbers(
            obj, "major minor n margin rounded_margin", "binary32 split rounded_split")
        require(tuple(v*2**32 for v in (x, y, n)) == expected, "rounding inputs")
        words = obj["binary32"]
        require(type(words) is list and len(words) == 4, "word count")
        u, v, w = map(binary32, (x, y, n), words[:3])
        require(x + y == n + margin and binary32(u + v, words[3]) == w + rounded,
                "margins")
        require(obj["split"] is (margin > 0) and obj["rounded_split"] is (rounded > 0)
                and obj["split"] != obj["rounded_split"], "misclassification")


def verify(data):
    obj = json.loads(data)
    canonical = json.dumps(obj, sort_keys=True, indent=2, allow_nan=False) + "\n"
    require(data == canonical.encode("ascii"), "canonical encoding")
    keys(obj, "bends fracture springback limits rounding polynomials")
    identities(obj["polynomials"])
    geometry(obj["bends"])
    cracking(obj["fracture"])
    springback(obj["springback"])
    necking(obj["limits"])
    precision(obj["rounding"])


if __name__ == "__main__":
    with open("certificates/bending.json", "rb") as source:
        verify(source.read())
    print("Exact identities, 26 forming cases and two binary32 reversals passed")
