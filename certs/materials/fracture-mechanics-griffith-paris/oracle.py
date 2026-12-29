"""Mode I, fixed geometry and constant amplitude. Keep pi symbolic in every result."""

from fractions import Fraction as Q
from math import isqrt


def _rational(x):
    if type(x) not in (int, Q):
        raise TypeError("supply integers or fractions")
    return Q(x)


def _positive(*values):
    result = tuple(map(_rational, values))
    if min(result) <= 0:
        raise ValueError("positive inputs required")
    return result


def _atan_pair(q, n):
    # Even partial sums for atan(1/q) end on a negative term.
    low = sum(Q((-1)**j, (2*j + 1) * q**(2*j + 1)) for j in range(n))
    return low, low + Q(1, (2*n + 1) * q**(2*n + 1))


def _pi():
    u, v = _atan_pair(5, 12)
    w, z = _atan_pair(239, 4)
    scale = 10**15
    lo, hi = (16*u - 4*z) * scale, (16*v - 4*w) * scale
    return Q(lo // 1, scale), Q(-(-hi // 1), scale)


PI_LO, PI_HI = _pi()


def compare_k2(k2_over_pi, resistance2):
    """Compare pi times a positive coefficient to a squared resistance."""
    k, r = _positive(k2_over_pi, resistance2)
    if k * PI_HI <= r:
        return "subcritical"
    if k * PI_LO >= r:
        return "critical or above"
    return "unresolved"


# Arithmetic is separate from input validation so the identities can also be
# checked in the field of rational functions in independent indeterminates.
def _elastic(E, nu, gamma, a, sigma, plane_strain):
    modulus = E / (1 - nu**2) if plane_strain else E
    return dict(E_prime=modulus, G_over_pi=sigma**2 * a / modulus,
                critical_sigma2_times_pi=2 * modulus * gamma / a,
                critical_G=2 * gamma)


def elastic(E, nu, gamma, a, sigma, plane_strain=False):
    """Griffith centre crack, Y = 1. The two surfaces cost 2 gamma."""
    nu = _rational(nu)
    if not -1 < nu < Q(1, 2) or type(plane_strain) is not bool:
        raise ValueError("check Poisson ratio and constraint")
    E, gamma, a, sigma = _positive(E, gamma, a, sigma)
    return _elastic(E, nu, gamma, a, sigma, plane_strain)


def _flaw(Y, sigma, a, toughness2, strength):
    k = (Y * sigma)**2 * a
    return dict(K2_over_pi=k, margin2_times_pi=toughness2 / k,
                fracture_sigma2_times_pi=toughness2 / (Y**2 * a),
                transition_a_times_pi=toughness2 / (Y * strength)**2)


def flaw(Y, sigma, a, toughness2, strength):
    """Tensile loading. Strength is uniaxial yield strength."""
    result = _flaw(*_positive(Y, sigma, a, toughness2, strength))
    result["state"] = compare_k2(result["K2_over_pi"], toughness2)
    return result


def _zones(Y, sigma, a, strength):
    length = (Y * sigma / strength)**2 * a
    return length / 2, length / 6


def zones(Y, sigma, a, strength, limit=Q(1, 10)):
    """Check a chosen upper bound on plastic zone radius divided by a."""
    Y, sigma, a, strength, limit = _positive(Y, sigma, a, strength, limit)
    stress, strain = _zones(Y, sigma, a, strength)
    return dict(stress_radius=stress, strain_radius=strain,
                stress_within_limit=stress <= a * limit,
                strain_within_limit=strain <= a * limit)


def _wall(Y, sigma, t, toughness2):
    return (Y * sigma)**2 * t, toughness2 / (Y * sigma)**2


def wall(Y, sigma, t, toughness2):
    """Structural screen at a = t. No leakage or detection model is implicit."""
    k, critical = _wall(*_positive(Y, sigma, t, toughness2))
    return dict(K2_over_pi=k, critical_t_times_pi=critical,
                state=compare_k2(k, toughness2))


def wall_scaled(Y, sigma, t, toughness2_over_pi):
    """Exact strict boundary when toughness squared is specified in units of pi."""
    Y, sigma, t, capacity = _positive(Y, sigma, t, toughness2_over_pi)
    k = (Y * sigma)**2 * t
    return dict(margin_over_pi=capacity - k, subcritical=k < capacity)


def fatigue(Y, minimum, maximum, a, threshold2_over_pi):
    """Zero opening stress and a hard arrest threshold, at one crack length."""
    Y, maximum, a, threshold = _positive(Y, maximum, a, threshold2_over_pi)
    minimum = _rational(minimum)
    if minimum >= maximum:
        raise ValueError("expected minimum < maximum")
    effective = maximum - max(minimum, Q(0))
    dk = (Y * effective)**2 * a
    return dict(R=minimum / maximum, effective_range=effective,
                delta_K2_over_pi=dk, arrested=dk <= threshold)


def _log_unit(x):
    # For 1 <= x <= 2 the atanh series has z <= 1/3.
    z = (x - 1) / (x + 1)
    n = 18
    low = 2 * sum(z**(2*j+1) / (2*j+1) for j in range(n))
    return low, low + 2*z**(2*n+1) / ((2*n+1) * (1-z**2))


def _log(x):
    k = x.numerator.bit_length() - x.denominator.bit_length()
    if 2**k > x:
        k -= 1
    a, b = _log_unit(Q(2))
    c, d = _log_unit(x / 2**k)
    return k*a + c, k*b + d


def _root(x):
    unit = 10**20 * (1 + isqrt(x.denominator // x.numerator))
    floor = isqrt((x * unit**2) // 1)
    return Q(floor, unit), Q(floor + 1, unit)


def _remaining(a0, ac):
    return (ac - a0) / (a0 * ac)


def paris(m, C, Y, delta, a0, ac):
    """Exact expression for N*pi^(m/2) plus outward-rounded bounds on N.

    Endpoints are prescribed. Apply only over a propagating Paris interval.
    The coefficient multiplies the indicated log or difference of square roots.
    """
    if type(m) is not int or m not in (2, 3, 4):
        raise ValueError("expected m in {2, 3, 4}")
    C, Y, delta, a0, ac = _positive(C, Y, delta, a0, ac)
    if a0 > ac:
        raise ValueError("require initial length at or below terminal length")
    scale = 1 / (C * (Y * delta)**m)
    if m == 2:
        form = dict(coefficient=scale, log_argument=ac / a0)
        left, right = _log(ac / a0)
        low, high = scale * left / PI_HI, scale * right / PI_LO
    elif m == 3:
        form = dict(coefficient=2 * scale, first_radicand=1/a0, last_radicand=1/ac)
        # Rationalise the difference to retain a positive bound for close endpoints.
        u, v = _root(1/a0)
        w, z = _root(1/ac)
        p, q = _root(PI_LO**3)[0], _root(PI_HI**3)[1]
        gap = 2 * scale * _remaining(a0, ac)
        low, high = gap / ((v+z)*q), gap / ((u+w)*p)
    else:
        value = scale * _remaining(a0, ac)
        form = dict(coefficient=value)
        low, high = value / PI_HI**2, value / PI_LO**2
    unit = 10**6
    return dict(scaled_life=form, cycles_lower=Q((low*unit) // 1, unit),
                cycles_upper=Q(-((-high*unit) // 1), unit))


def inspection(m, C, Y, minimum, maximum, a0, toughness2_over_pi, threshold2_over_pi):
    """Constant-amplitude example with squared resistance inputs scaled by pi.

    A peak already at fracture takes precedence over a small cyclic range.
    Only the propagating branch returns an integral. A caller must separately
    establish geometry, constraint, environmental and Paris-regime validity.
    """
    if type(m) is not int or m not in (2, 3, 4):
        raise ValueError("expected m in {2, 3, 4}")
    C, Y, maximum, a0, capacity = _positive(C, Y, maximum, a0, toughness2_over_pi)
    cycle = fatigue(Y, minimum, maximum, a0, threshold2_over_pi)
    ac = capacity / (Y * maximum)**2
    if a0 >= ac:
        return dict(state="critical or above", ac=ac)
    if cycle["arrested"]:
        return dict(state="arrested", ac=ac)
    return dict(state="propagating", ac=ac,
                life=paris(m, C, Y, cycle["effective_range"], a0, ac))
