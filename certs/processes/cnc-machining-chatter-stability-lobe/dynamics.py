"""Oriented single-mode cutting law. All quantities are integers or Fractions."""

from fractions import Fraction as Q
from math import isqrt


def rational(value):
    if type(value) not in (int, Q):
        raise TypeError("use an integer or Fraction")
    return Q(value)


def positive(value):
    value = rational(value)
    if value <= 0:
        raise ValueError("expected a positive rational")
    return value


def count(value, minimum=1):
    if type(value) is not int or value < minimum:
        raise ValueError(f"expected an integer >= {minimum}")
    return value


def damping(value):
    z = rational(value)
    if not 0 <= z < 1:
        raise ValueError("damping must be in [0,1)")
    return z


def components(r, z):
    r, z = positive(r), damping(z)
    x, y = r*r - 1, 2*z*r
    return x, y, x*x + y*y


def receptance(r, z, stiffness):
    """Return (real, imaginary) in mm/N. The undamped pole has no value."""
    x, y, norm = components(r, z)
    den = positive(stiffness) * norm
    if not den:
        raise ValueError("undamped resonance")
    return -x / den, -y / den


def depth_scale(stiffness, cutting, active=1):
    return positive(stiffness) / (positive(cutting) * count(active))


def floor_depth(z, stiffness, cutting, active=1):
    z = damping(z)
    return 2*z*(1+z) * depth_scale(stiffness, cutting, active)


def limit_depth(r, z, stiffness, cutting, active=1):
    """Positive branch depth, or None if no positive Hopf depth exists."""
    x, _, norm = components(r, z)
    scale = depth_scale(stiffness, cutting, active)
    if not norm:
        raise ValueError("undamped resonance")
    return scale * norm / (2*x) if x > 0 else None


def phase(r, z):
    """Return the tangent, cosine and sine. The last two refer to the delay."""
    x, y, norm = components(r, z)
    if x <= 0:
        raise ValueError("positive Hopf branches require r > 1")
    return y/x, (y*y - x*x)/norm, -2*x*y/norm


def _series(t):
    # Alternating Taylor bounds for atan(t), using 16 terms then 17.
    if not 0 <= t <= Q(1, 2):
        raise ValueError("argument outside the reduced interval")
    term, total = t, Q(0)
    for j in range(16):
        total += term / (2*j+1)
        term *= -t*t
    return total, total + term/33


def _pi():
    a, b = _series(Q(1, 5))
    c, d = _series(Q(1, 239))
    return 16*a - 4*d, 16*b - 4*c


_PI_LO, _PI_HI = _pi()


def _angle(t):
    """Rational enclosure of atan(t)/pi for non-negative rational t."""
    if t > 1:
        lo, hi = _angle(1/t)
        return Q(1, 2)-hi, Q(1, 2)-lo
    if t > Q(1, 2):
        lo, hi = _angle((1-t)/(1+t))
        return Q(1, 4)-hi, Q(1, 4)-lo
    lo, hi = _series(t)
    return lo/_PI_HI, hi/_PI_LO


def speed_bounds(r, z, index, natural_hz, flutes):
    """Enclose rpm on one phase branch. Here r is the chatter ratio."""
    tangent, _, _ = phase(r, z)
    scale = 60*positive(natural_hz)*positive(r)/count(flutes)
    half = count(index, 0) + Q(1, 2)
    lo, hi = _angle(tangent)
    return scale/(half+hi), scale/(half+lo)


def outward(interval, units=10**6):
    """Round an interval outwards to 1/units for compact serialisation."""
    lo, hi = map(rational, interval)
    count(units)
    if lo > hi:
        raise ValueError("reversed interval")
    return Q((lo*units)//1, units), Q(-((-hi*units)//1), units)


def _sqrt(value, scale):
    root = isqrt((value.numerator * scale**2) // value.denominator)
    lo = Q(root, scale)
    return lo, lo if lo*lo == value else Q(root+1, scale)


def edge_ratios(z, gain):
    """Isolate the two r values bounding a closed forbidden band at fixed q."""
    z, q = damping(z), positive(gain)
    if not z or q < 2*z*(1+z):
        raise ValueError("requires damping and gain at or above the floor")
    centre = q - 2*z*z
    disc = centre*centre - 4*z*z
    scale = 10**20
    while True:
        a, b = _sqrt(disc, scale)
        left = (_sqrt(1+centre-b, scale)[0], _sqrt(1+centre-a, scale)[1])
        right = (_sqrt(1+centre+a, scale)[0], _sqrt(1+centre+b, scale)[1])
        if left[0] > 1 and (not disc or left[1] < right[0]):
            return left, right
        scale *= scale


def forbidden_band(z, gain, index, natural_hz, flutes):
    """Return enclosures for the low and high rpm edges of one lobe."""
    def enclose(pair):
        lo, hi = pair
        return (speed_bounds(lo, z, index, natural_hz, flutes)[0],
                speed_bounds(hi, z, index, natural_hz, flutes)[1])

    return tuple(enclose(pair) for pair in edge_ratios(z, gain))


def classify(rpm, z, gain, natural_hz, flutes):
    """Conservative fixed-speed decision for the damped delay equation."""
    z, q = damping(z), rational(gain)
    cycles = 60*positive(natural_hz)/(count(flutes)*positive(rpm))
    if not z or q < 0:
        raise ValueError("requires positive damping and non-negative gain")
    if q < 2*z*(1+z):
        return "stable"
    left, right = edge_ratios(z, q)

    # H(r) is the real-valued branch index at the requested speed.
    # Its strict increase reduces an unbounded lobe search to integer tests.
    def index_bounds(pair):
        lo, hi = pair
        low_angle = _angle(phase(hi, z)[0])[0]
        high_angle = _angle(phase(lo, z)[0])[1]
        return (cycles*lo - Q(1, 2) - high_angle,
                cycles*hi - Q(1, 2) - low_angle)

    a, b = index_bounds(left)
    c, d = index_bounds(right)
    first = max(0, b//1 + 1)
    if first < c:
        return "unstable"
    if max(0, -((-a)//1)) <= d:
        return "boundary unresolved"
    return "stable"
