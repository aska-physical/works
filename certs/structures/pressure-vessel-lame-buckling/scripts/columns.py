"""Elastic buckling and first yield of ideal columns.

All stresses use the same unit. The effective length factors are model inputs.
For eccentric loading the column is pin-ended and initially straight, with
a symmetric section and equal tensile and compressive yield strengths.
"""

from fractions import Fraction as Q
from math import ceil, factorial
from typing import NamedTuple


ENDS = (("fixed-fixed", Q(1, 2)), ("fixed-pinned", Q(7, 10)),
        ("pinned-pinned", Q(1)), ("fixed-free", Q(2)))
LENGTH_RATIOS = (40, 100, 200)
PI_SQUARED = (Q(98696, 10000), Q(98697, 10000))
GRID = 10**6


class Envelope(NamedTuple):
    coefficient: Q
    stress: tuple[Q, Q]
    critical_squared: tuple[Q, Q]
    capacity: tuple[Q, Q]
    governs: str


def envelope(modulus, strength, length_ratio, k):
    """Bound Euler stress and first failure for positive E, Y, L/r_g and K.

    The coefficient multiplies pi². Euler stress and critical slenderness
    squared lie strictly inside their intervals. The capacity interval is
    closed because yield can be attained at either endpoint.
    """
    inputs = modulus, strength, length_ratio, k
    if any(type(v) not in (int, Q) for v in inputs):
        raise TypeError("expected integers or Fractions for E, Y, L/r_g and K")
    if any(v <= 0 for v in inputs):
        raise ValueError("positive E, Y, L/r_g and K required")
    modulus, strength, length_ratio, k = map(Q, inputs)
    coefficient = modulus / (k * length_ratio)**2
    lo, hi = (coefficient*p for p in PI_SQUARED)
    # At an endpoint equality, strict bounds still decide which limit is lower.
    mode = "Euler" if hi <= strength else "yield" if strength <= lo else "unresolved"
    critical = tuple(p * modulus / strength for p in PI_SQUARED)
    return Envelope(coefficient, (lo, hi), critical,
                    (min(lo, strength), min(hi, strength)), mode)


def _require(condition, reason):
    if not condition:
        raise ValueError(reason)


def _fields(record, names):
    keys = names.split()
    _require(type(record) is dict and record.keys() == set(keys), "column fields")
    return tuple(record[key] for key in keys)


def _read(value):
    _require(type(value) is str, "expected a rational string")
    try:
        result = Q(value)
    except ZeroDivisionError as exc:
        raise ValueError("zero denominator") from exc
    _require(str(result) == value, "non-canonical fraction")
    return result


def _pair(values):
    _require(type(values) is list and len(values) == 2, "expected two endpoints")
    return tuple(map(_read, values))


def _prove_pi_squared(bounds):
    # The positive angles atan(1/2), atan(1/3) sum to less than pi/2.
    # The addition formula gives tangent 1, so their sum is pi/4.
    # Even term counts in the alternating atan series give strict lower
    # bounds and odd counts give strict upper bounds.
    def partial(n):
        return 4 * sum(Q((-1)**j, (2*j + 1) * k**(2*j + 1))
                       for k in (2, 3) for j in range(n))

    u, v = Q(1, 2), Q(1, 3)
    _require((u+v)/(1-u*v) == 1, "angle addition")
    lo, hi = bounds
    _require((10000*lo, 10000*hi) == (98696, 98697), "native pi grid")
    _require(0 < lo < partial(10)**2 < partial(11)**2 < hi, "pi enclosure")


def secant_capacity(modulus, strength, length_ratio, eccentricity):
    """Strict grid bounds on nominal stress at first yield, for pin ends.

    eccentricity is the dimensionless e*c/r_g². A trial just above the
    Euler pole always has negative residual, so a conservative upper bound
    on Euler stress suffices to initialise the search.
    """
    concentric = envelope(modulus, strength, length_ratio, 1)
    if type(eccentricity) not in (int, Q):
        raise TypeError("expected an integer or Fraction for e*c/r_g²")
    _require(eccentricity > 0, "positive eccentricity required")
    lower, upper = 0, ceil(concentric.capacity[1]*GRID)
    while upper - lower > 1:
        mid = (lower + upper) // 2
        stress = Q(mid, GRID)
        angle2 = length_ratio**2 * stress / (4 * modulus)
        # Each interior grid point is below the strict upper bound.
        # Terms decrease from z²/2 onwards, including near pi/2.
        _require(0 < angle2 < Q(5, 2), "angle outside cosine enclosure")
        term = cosine = Q(1)
        for j in range(1, 65):
            term *= -angle2 / ((2*j - 1) * (2*j))
            cosine += term
            residual = (strength - stress)*cosine - stress*eccentricity
            if j % 2 and residual > 0:
                lower = mid
                break
            if j % 2 == 0 and residual < 0:
                upper = mid
                break
        else:
            raise ValueError("cosine bounds inconclusive at grid point")
    return Q(lower, GRID), Q(upper, GRID)


def generate():
    """Build a JSON-compatible witness, retaining symbolic multiples of pi²."""
    modulus, strength = 200000, 250
    designs = []
    for x in LENGTH_RATIOS:
        for end, k in ENDS:
            result = envelope(modulus, strength, x, k)
            designs.append({
                "end": end, "K": str(k), "length_ratio": str(x),
                "slenderness_squared": str((k * x)**2),
                "coefficient": str(result.coefficient),
                "stress": list(map(str, result.stress)),
                "governs": result.governs,
                "capacity": list(map(str, result.capacity)),
            })

    # The eccentricity factor is e*c/r_g². At angle pi/3 the secant
    # equals two, allowing a second example with an exact yield stress.
    factor = Q(1, 2)
    concentric = envelope(modulus, strength, 80, 1)
    lower, upper = secant_capacity(modulus, strength, 80, factor)
    length_coefficient = Q(80, 3)
    euler = modulus / length_coefficient**2
    capacity = strength / (1 + 2 * factor)
    return {
        "pi_squared": list(map(str, PI_SQUARED)),
        "material": {"modulus": str(modulus), "yield": str(strength)},
        "transition": {"coefficient": str(Q(modulus, strength)),
                       "bounds": list(map(str, concentric.critical_squared))},
        "designs": designs,
        "euler_ratio": str((ENDS[-1][1] / ENDS[0][1])**2),
        "secant": {
            "length_ratio": "80", "eccentricity_factor": str(factor),
            "capacity": [str(lower), str(upper)],
            "loss_fraction": [str(1 - s/strength) for s in (upper, lower)],
        },
        "exact_secant": {
            "length_over_pi_rg": str(length_coefficient),
            "eccentricity_factor": str(factor), "euler": str(euler),
            "capacity": str(capacity), "angle_over_pi": "1/3", "secant": "2",
            "loss_fraction": str(1 - capacity/min(strength, euler)),
        },
    }


def _verify_secant(data, modulus, strength, pi2_lower):
    x, factor, capacity, loss = _fields(
        data, "length_ratio eccentricity_factor capacity loss_fraction")
    x, factor = _read(x), _read(factor)
    _require(x == 80 and factor == Q(1, 2), "eccentric geometry")
    _require(strength * x**2 < modulus * pi2_lower, "concentric capacity")
    lo, hi = _pair(capacity)
    _require(0 < lo < hi < strength and hi - lo == Q(1, GRID)
             and (lo * GRID).denominator == 1, "secant grid")

    # For 0 < s < min(Y, Euler) the residual (Y-s)cos(z)-s*factor
    # decreases strictly from Y to a negative value. Here z² = x²s/(4E).
    # Multiplication by cos(z)>0 preserves the sign of the yield margin.
    def residual(s, degree):
        angle2 = s * x**2 / (4 * modulus)
        _require(0 < angle2 < 2 and 4*angle2 < pi2_lower, "secant branch")
        cosine = sum((-angle2)**j / factorial(2*j) for j in range(degree + 1))
        return (strength - s)*cosine - factor*s

    # Strict alternating bounds from the terms ending in -z^10 and +z^12.
    _require(residual(lo, 5) > 0 > residual(hi, 6), "secant crossing")
    _require(_pair(loss) == (1 - hi/strength, 1 - lo/strength), "secant loss")


def _verify_exact_secant(data, modulus, strength):
    fields = _fields(data, "length_over_pi_rg eccentricity_factor euler "
                     "capacity angle_over_pi secant loss_fraction")
    length, factor, euler, s, angle, secant, loss = map(_read, fields)
    _require(length == Q(80, 3) and factor == Q(1, 2), "exact geometry")
    _require(euler * length**2 == modulus and 0 < s < strength < euler,
             "exact concentric capacity")
    _require(3*angle == 1 and 4 * euler * angle**2 == s, "secant angle")
    # cos(3z) = -1 gives (2*cos(z)-1)²*(cos(z)+1) = 0.
    # The angle lies on the positive cosine branch.
    _require(secant > 0 and 4 - 3*secant**2 + secant**3 == 0, "secant value")
    _require(s * (1 + factor*secant) == strength, "eccentric first yield")
    _require(loss == Q(1, 2) and strength * (1 - loss) == s, "exact loss")


def verify(data):
    """Check the records by force balance, interval signs and exact identities."""
    pi2, material, transition, designs, ratio, secant, exact = _fields(
        data, "pi_squared material transition designs euler_ratio secant exact_secant")
    pi2 = _pair(pi2)
    _prove_pi_squared(pi2)
    modulus, strength = map(_read, _fields(material, "modulus yield"))
    _require((modulus, strength) == (200000, 250), "column material")
    coefficient, bounds = _fields(transition, "coefficient bounds")
    _require(_read(coefficient)*strength == modulus, "transition coefficient")
    critical = _pair(bounds)
    _require(tuple(c*strength for c in critical) == tuple(p*modulus for p in pi2),
             "critical slenderness enclosure")

    _require(type(designs) is list and len(designs) == len(LENGTH_RATIOS)*len(ENDS),
             "incomplete end conditions")
    _require(_read(ratio) == 16, "Euler ratio")
    for i, expected_x in enumerate(LENGTH_RATIOS):
        coefficients = []
        for j, (expected_end, expected_k) in enumerate(ENDS):
            row = designs[i*len(ENDS) + j]
            end, k, x, lam2, coeff, stress, governs, cap = _fields(
                row, "end K length_ratio slenderness_squared coefficient stress governs capacity")
            k, x, lam2, coeff = map(_read, (k, x, lam2, coeff))
            _require((end, k, x) == (expected_end, expected_k, expected_x), "end model")
            _require(lam2 == k*k*x*x and coeff*lam2 == modulus, "Euler coefficient")
            coefficients.append(coeff)
            lo, hi = _pair(stress)
            _require((lo*lam2, hi*lam2) == tuple(modulus*p for p in pi2),
                     "Euler stress enclosure")
            if lam2 <= critical[0]:
                _require(lo >= strength and governs == "yield"
                         and _pair(cap) == (strength, strength), "short column")
            else:
                _require(lam2 >= critical[1] and hi <= strength and governs == "Euler"
                         and _pair(cap) == (lo, hi), "slender column")
        _require(coefficients[0] == 16*coefficients[-1], "support separation")

    _verify_secant(secant, modulus, strength, pi2[0])
    _verify_exact_secant(exact, modulus, strength)
