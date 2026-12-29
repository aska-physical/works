"""Exact grid contours for a separable intensity blur and an inclusive dose test.

A mask contains clear (#) and dark (.) cells.  The kernel is the outer product
of two normalised binomial rows.  The finite bar includes a two-cell halo on
every side.  Line profiles are constant vertically, with x from -4 to 4 and a
period of four for the dense case.  Widths are counts of cells on this grid.
"""

from fractions import Fraction as Q
from math import comb


TAPS = (1, 4, 6, 4, 1)
LIMIT = Q(23, 32)
DOSE = Q(2192477, 2097152)
HEADINGS = (
    ("Hammerhead recovery of both line ends", "theorem"),
    ("Removal of isolated and dense width bias", "theorem"),
    ("A binary32 threshold tie moves both edges", "counterexample"),
)


def _row(flags):
    return "".join("#" if flag else "." for flag in flags)


def _bar(serifs):
    """Scatter the intensity response of each clear cell into the image."""
    clear = {(x, y) for x in (3, 4) for y in range(2, 9)}
    if serifs:
        clear.update((x, y) for x in (2, 5) for y in (2, 8))
    image = [[0] * 8 for _ in range(11)]
    for x, y in clear:
        for dy, v in enumerate(TAPS, -2):
            for dx, u in enumerate(TAPS, -2):
                image[y + dy][x + dx] += u * v
    return {
        "mask": [_row((x, y) in clear for x in range(8)) for y in range(11)],
        "numerators": image,
        "contour": [_row(2 * n >= sum(TAPS)**2 for n in line) for line in image],
    }


def _profile(width, pitch=0, dose=Q(1)):
    """Use the unit vertical mass for a line of infinite length."""
    def open_cell(x):
        if pitch:
            x = (x + pitch // 2) % pitch - pitch // 2
        return abs(x) <= width // 2

    xs = range(-4, 5)
    image = [
        sum(w for dx, w in enumerate(TAPS, -2) if open_cell(x - dx))
        for x in xs
    ]
    return {
        "mask": _row(map(open_cell, xs)),
        "numerators": image,
        "contour": _row(dose * Q(n, sum(TAPS)) >= LIMIT for n in image),
    }


def _word(x):
    """Round a rational in [0, 2] to the nearest binary32 word, ties to even."""
    if not 0 <= x <= 2:
        raise ValueError("dose outside the certificate range")
    if not x:
        return 0
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if x < Q(2)**exponent:
        exponent -= 1
    exponent = max(exponent, -126)
    scaled = x * 2**(23 - exponent)
    m, r = divmod(scaled.numerator, scaled.denominator)
    if 2 * r > scaled.denominator or (2 * r == scaled.denominator and m % 2):
        m += 1
    # Addition folds the implicit leading bit or a rounding carry into the exponent.
    return ((exponent + 126) << 23) + m


def _value(word):
    exponent, fraction = divmod(word, 1 << 23)
    if exponent == 0:
        return Q(fraction, 1 << 149)
    return ((1 << 23) + fraction) * Q(2)**(exponent - 150)


def generate():
    profile = _profile(3, dose=DOSE)
    intensities = [Q(n, sum(TAPS)) for n in profile["numerators"]]
    products = [_word(i * DOSE) for i in intensities]
    printed = _row(_value(w) >= LIMIT for w in products)
    cases = [
        {
            "threshold": "1/2", "dose": "1", "denominator": sum(TAPS)**2,
            "before": _bar(False), "after": _bar(True),
        },
        {
            "threshold": str(LIMIT), "dose": "1", "denominator": sum(TAPS),
            "isolated": _profile(3), "dense": _profile(3, pitch=4),
            "biased": _profile(5),
        },
        {
            "threshold": str(LIMIT), "dose": str(DOSE), "denominator": sum(TAPS),
            "profile": profile, "product_words": products,
            "edge": str(intensities[3] * DOSE),
            "rounded_edge": str(_value(products[3])),
            "binary32_contour": printed, "binary32_cd": printed.count("#"),
            "exact_cd": profile["contour"].count("#"),
        },
    ]
    return [
        {"name": name, "kind": kind, "data": {"taps": list(TAPS), **case}}
        for (name, kind), case in zip(HEADINGS, cases, strict=True)
    ]


def _require(condition, reason):
    if not condition:
        raise ValueError(reason)


def _verify_bar(data):
    dark, line, cap = "........", "...##...", "..####.."
    target = [dark] * 2 + [line] * 7 + [dark] * 2
    short = [dark] * 3 + [line] * 5 + [dark] * 3
    corrected = [dark] * 2 + [cap] + [line] * 5 + [cap] + [dark] * 2
    for key, mask, required in (("before", target, short), ("after", corrected, target)):
        sample = data[key]
        _require(sample["mask"] == mask, "unexpected bar geometry")
        # Gather at each output site. All sources are at least two cells
        # inside the sampled field, so outside this field the image is zero.
        image = [
            [
                sum(comb(4, 2 + x - u) * comb(4, 2 + y - v)
                    for v, row in enumerate(mask) for u, pixel in enumerate(row)
                    if pixel == "#" and abs(x - u) <= 2 and abs(y - v) <= 2)
                for x in range(8)
            ] for y in range(11)
        ]
        _require(sample["numerators"] == image, "incorrect bar convolution")
        _require(sum(map(sum, image)) == 256 * sum(r.count("#") for r in mask),
                 "bar energy lost at the boundary")
        _require(sample["contour"] == required, "incorrect line ends or stray print")
        for row, expected in zip(image, required, strict=True):
            for n, cell in zip(row, expected, strict=True):
                _require((n >= 128) == (cell == "#"), "bar threshold mismatch")


def _verify_profile(sample, mask, required, dose=Q(1), periodic=False):
    _require(sample["mask"] == mask and sample["contour"] == required,
             "line geometry or printed width mismatch")
    # Pad by two cells at each side, repeating the middle period for the array.
    padded = ".###" * 3 + "." if periodic else ".." + mask + ".."
    _require(padded[2:-2] == mask, "period mismatch")
    # Direct two-dimensional convolution, including every vertical tap.
    image = [
        Q(sum(comb(4, i) * comb(4, j) for i in range(5) for j in range(5)
              if padded[x + i] == "#"), 256)
        for x in range(9)
    ]
    for n, intensity, cell in zip(sample["numerators"], image, required, strict=True):
        _require(Q(n, 16) == intensity, "line intensity mismatch")
        _require((32 * dose * intensity >= 23) == (cell == "#"), "wrong line edge")
    return image


def _verify_rounding(data, image, dose):
    threshold = Q(23, 32)
    # All non-zero inputs are normal and have at most 24 significant bits.
    for q in [*image, dose, threshold]:
        _require(q.denominator & (q.denominator - 1) == 0 and
                 q.numerator.bit_length() <= 24 and (not q or Q(1, 16) <= q <= 2),
                 "input requires preliminary rounding")

    printed = data["binary32_contour"]
    _require(printed == "...###..." and data["exact_cd"] == 1 and data["binary32_cd"] == 3,
             "expected a one-cell displacement at each edge")
    for i, (w, intensity) in enumerate(zip(data["product_words"], image, strict=True)):
        _require(type(w) is int and 0 <= w <= 0x40000000, "invalid product word")
        x = intensity * dose
        if not x:
            _require(w == 0 and printed[i] == ".", "non-zero dark sample")
            continue
        _require(w > 0, "unexpected underflow")
        # The two adjacent midpoints bound the rounding interval of w.
        lower, q, upper = _value(w - 1), _value(w), _value(w + 1)
        lo, hi = lower + q, q + upper
        _require(lo <= 2 * x <= hi and (w % 2 == 0 or lo < 2 * x < hi),
                 "product outside the nearest-even interval")
        _require((q >= threshold) == (printed[i] == "#"), "binary32 contour mismatch")
        if i in (3, 5):
            _require(x == threshold - Q(1, 1 << 25) and 2 * x == lo and q == threshold,
                     "missing midpoint tie at line edge")
            _require(data["edge"] == str(x) and data["rounded_edge"] == str(q),
                     "incorrect edge values")


def verify(records):
    """Check geometry, support, convolution, threshold and rounding independently."""
    try:
        for index, (record, (name, kind)) in enumerate(zip(records, HEADINGS, strict=True)):
            _require((record["name"], record["kind"]) == (name, kind), "unexpected case")
            data = record["data"]
            _require(data["taps"] == [comb(4, i) for i in range(5)], "wrong blur")
            _require(data["denominator"] == (256 if index == 0 else 16), "wrong scale")
            _require(data["threshold"] == ("1/2" if index == 0 else "23/32"), "wrong threshold")
            _require(data["dose"] == ("2192477/2097152" if index == 2 else "1"), "wrong dose")
        bar, lines, rounding = (r["data"] for r in records)
        _verify_bar(bar)
        _verify_profile(lines["isolated"], "...###...", "....#....")
        _verify_profile(lines["dense"], "##.###.##", "##.###.##", periodic=True)
        _verify_profile(lines["biased"], "..#####..", "...###...")
        dose = Q(rounding["dose"])
        image = _verify_profile(rounding["profile"], "...###...", "....#....", dose)
        _verify_rounding(rounding, image, dose)
    except (KeyError, TypeError, IndexError, ArithmeticError) as exc:
        raise ValueError("malformed imaging certificate") from exc
