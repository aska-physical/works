"""Conforming raceways, with one exact round-to-nearest-even after each operation.

The ball radius is the unit of length. Only exact zero and normal results
with two normal neighbours are needed. Reject everything else explicitly.
"""

from fractions import Fraction


_SIGN = 1 << 31
_UNIT = 1 << 23
_DRIFT = "Curvature subtraction can miss the nearest effective radius"
_WALL = "A positive clearance can vanish when the radii are stored"
_GAP = "Independent relative clearance reduces radius error at three per cent"


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _bits(value):
    """Round a rational to a signed binary32 word using integer division."""
    _require(type(value) in (int, Fraction), "expected an exact input")
    if not value:
        return 0
    n, d = abs(value.numerator), value.denominator
    exponent = n.bit_length() - d.bit_length()
    if n << max(0, -exponent) < d << max(0, exponent):
        exponent -= 1
    _require(-126 <= exponent <= 127, "outside the normal range")
    shift = 23 - exponent
    divisor = d << max(0, -shift)
    significand, remainder = divmod(n << max(0, shift), divisor)
    if 2 * remainder > divisor or (2 * remainder == divisor and significand % 2):
        significand += 1
    # The implicit leading bit contributes one to the biased exponent.
    # Addition also handles a carry into the next binade.
    word = ((exponent + 126) << 23) + significand
    _require(_UNIT < word < 0x7f7fffff, "need two normal neighbours")
    return word | (_SIGN if value < 0 else 0)


def _normal(word):
    """Decode a positive normal word."""
    return (_UNIT + word % _UNIT) * Fraction(2) ** (word // _UNIT - 150)


def _store(steps, name, value):
    word = _bits(value)
    result = _normal(word % _SIGN) if word else Fraction(0)
    if word & _SIGN:
        result = -result
    steps[name] = {"word": f"{word:08x}", "value": str(result)}
    return result


def _radii(gap):
    steps = {}
    ball = _store(steps, "ball", 1)
    race = _store(steps, "race", -1 - gap)
    first = _store(steps, "ball_curvature", 1 / ball)
    second = _store(steps, "race_curvature", 1 / race)
    curvature = _store(steps, "curvature", first + second)
    target = 1 + 1 / gap
    record = {"gap": str(gap), "exact_curvature": str(1 / target),
              "exact_radius": str(target), "steps": steps}
    if curvature:
        radius = _store(steps, "radius", 1 / curvature)
        _store(steps, "nearest_radius", target)
        record["radius_error"] = str(radius - target)
        record["relative_error"] = str(radius / target - 1)
    return record


def generate():
    gap = Fraction(3, 100)
    drift = _radii(gap)
    steps = {}
    # This clearance must be available independently of the stored radii.
    clearance = _store(steps, "gap", gap)
    reciprocal = _store(steps, "reciprocal", 1 / clearance)
    radius = _store(steps, "radius", 1 + reciprocal)
    error = radius - (1 + 1 / gap)
    comparison = {"steps": steps, "radius_error": str(error),
                  "absolute_error_ratio": str(abs(Fraction(drift["radius_error"]) / error))}
    return {"theorems": {_GAP: comparison},
            "counterexamples": {_DRIFT: drift, _WALL: _radii(Fraction(1, 2**25))}}


def _check(steps, name, exact):
    """Check the two midpoints of the supplied rounding cell without _bits."""
    entry = steps[name]
    word = int(entry["word"], 16)
    _require(0 <= word < 2**32 and entry["word"] == f"{word:08x}", name)
    if exact == 0:
        _require(word == 0, name)
        result = Fraction(0)
    else:
        mag = word % _SIGN
        _require(_UNIT < mag < 0x7f7fffff and bool(word & _SIGN) == (exact < 0), name)
        centre = _normal(mag)
        low = _normal(mag - 1) + centre
        high = _normal(mag + 1) + centre
        twice = 2 * abs(exact)
        _require(low <= twice <= high, name + " outside rounding cell")
        _require(twice not in (low, high) or mag % 2 == 0, name + " lost a tie")
        result = -centre if exact < 0 else centre
    _require(entry["value"] == str(result), name + " word disagrees with value")
    return result


def _check_radii(record, gap):
    target = (1 + gap) / gap
    _require(record["gap"] == str(gap) and record["exact_radius"] == str(target)
             and record["exact_curvature"] == str(gap / (1 + gap)), "race geometry")
    steps = record["steps"]
    ball = _check(steps, "ball", 1)
    race = _check(steps, "race", -(1 + gap))
    first = _check(steps, "ball_curvature", 1 / ball)
    second = _check(steps, "race_curvature", 1 / race)
    curvature = _check(steps, "curvature", first + second)
    _require(curvature == first + second, "the subtraction itself must be exact")
    return curvature


def verify(section):
    """Validate exact geometry, nearest-neighbour cells and error witnesses."""
    try:
        _verify(section)
    except (KeyError, IndexError, TypeError, ZeroDivisionError) as exc:
        raise ValueError("malformed binary32 certificate") from exc


def _verify(section):
    # Test ties on both sides of a power of two, including an odd lower word.
    for value, expected in ((1 - Fraction(1, 2**25), 0x3f800000),
                            (1 + Fraction(1, 2**24), 0x3f800000),
                            (1 + Fraction(3, 2**24), 0x3f800002)):
        _require(_bits(value) == expected and _bits(-value) == expected + _SIGN,
                 "rounding at a midpoint")

    drift = section["counterexamples"][_DRIFT]
    gap = Fraction(3, 100)
    curvature = _check_radii(drift, gap)
    target = Fraction(103, 3)
    _require(0 < curvature < 1 / target, "expected curvature loss")
    radius = _check(drift["steps"], "radius", 1 / curvature)
    nearest = _check(drift["steps"], "nearest_radius", target)
    _require(radius > target > nearest and (radius - nearest)*2**18 == 15,
             "expected a drift of fifteen binary32 steps")
    _require(drift["radius_error"] == str(radius - target)
             and drift["relative_error"] == str((radius - target) / target), "drift")

    comparison = section["theorems"][_GAP]
    steps = comparison["steps"]
    clearance = _check(steps, "gap", gap)
    reciprocal = _check(steps, "reciprocal", 1 / clearance)
    alternative = _check(steps, "radius", 1 + reciprocal)
    error = alternative - target
    _require(0 < abs(error) < radius - target, "clearance error bound")
    _require(comparison["radius_error"] == str(error)
             and comparison["absolute_error_ratio"] == str((radius - target) / abs(error)),
             "clearance comparison")

    wall = section["counterexamples"][_WALL]
    _require(_check_radii(wall, Fraction(1, 2**25)) == 0
             and "radius" not in wall["steps"], "lost clearance must block inversion")
