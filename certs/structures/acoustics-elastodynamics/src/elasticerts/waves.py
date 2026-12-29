"""Exact Rayleigh root isolation and lossless normal-incidence pressure amplitudes."""

from fractions import Fraction as Q
from math import isqrt


def _rational(x):
    if type(x) not in (int, Q):
        raise TypeError("expected int or Fraction")
    return Q(x)


def _evaluate(poly, x):
    value = Q(0)
    for coefficient in reversed(poly):
        value = value * x + coefficient
    return value


def sturm(polynomial):
    """Return the signed polynomial remainder sequence, lowest degree first."""
    p = tuple(map(_rational, polynomial))
    if len(p) < 2 or not p[-1]:
        raise ValueError("expected a nonconstant polynomial with nonzero leading term")
    chain = [p, tuple(i * p[i] for i in range(1, len(p)))]
    while len(chain[-1]) > 1:
        remainder, divisor = list(chain[-2]), chain[-1]
        while len(remainder) >= len(divisor):
            offset = len(remainder) - len(divisor)
            scale = remainder[-1] / divisor[-1]
            for i, coefficient in enumerate(divisor):
                remainder[i + offset] -= scale * coefficient
            while remainder and not remainder[-1]:
                remainder.pop()
        if not remainder:  # The final nonzero polynomial can be a nonconstant gcd.
            break
        chain.append(tuple(-x for x in remainder))
    return tuple(chain)


def _variations(chain, x):
    previous = count = 0
    for poly in chain:
        value = _evaluate(poly, x)
        if value:
            count += previous * value < 0
            previous = value
    return count


def _speed_interval(lo, hi, bits):
    """Enclose c_R/c_S by flooring and rounding outward on a finer grid."""
    scale = 1 << (bits + 3)
    a = Q(isqrt(int(lo * scale**2)), scale)
    b = Q(isqrt(int(hi * scale**2)) + 1, scale)
    if not 0 < a**2 <= lo < hi < b**2 < 1:
        raise ArithmeticError("invalid speed enclosure")
    return a, b


def rayleigh(nu, bits=48):
    """Enclose r = (c_R/c_S)^2 by dyadics of width 2**-bits with strict signs."""
    nu = _rational(nu)
    if not -1 < nu < Q(1, 2):
        raise ValueError("Poisson ratio outside the open stability interval")
    if type(bits) is not int or bits < 40:
        raise ValueError("expected an integer precision of at least 40 bits")
    g = (1 - 2 * nu) / (2 * (1 - nu))
    p = (-16 * (1 - g), 8 * (3 - 2 * g), Q(-8), Q(1))
    chain = sturm(p)
    # This negative remainder has one sign at both endpoints for every stable
    # solid. Any further constant thus contributes equally to both variations.
    a, b = -Q(16, 9) * (g + 3), Q(16, 9) * (6 * g - 1)
    expected = (a, b) if b else (a,)
    endpoints = (a, a + b)
    if chain[2] != expected or max(endpoints) >= 0:
        raise ArithmeticError("failed Rayleigh remainder identity")
    lo, hi = Q(0), Q(1)
    v0, v1 = _variations(chain, lo), _variations(chain, hi)
    if not (0 < g < Q(3, 4) and p[0] < 0 and sum(p) == 1 and v0 - v1 == 1):
        raise ArithmeticError("failed Rayleigh existence or uniqueness check")

    for _ in range(bits):
        mid = (lo + hi) / 2
        value = _evaluate(p, mid)
        if value == 0:
            half = Q(1, 1 << (bits + 1))
            lo, hi = mid - half, mid + half
            break
        if value < 0:
            lo = mid
        else:
            hi = mid

    left, right = _evaluate(p, lo), _evaluate(p, hi)
    if not (0 < lo < hi < 1 and left < 0 < right and hi - lo == Q(1, 1 << bits)):
        raise ArithmeticError("failed Rayleigh isolation check")
    certificate = dict(gamma2=g, polynomial=p, sturm=chain, variations=(v0, v1),
                       interval=(lo, hi), values=(left, right), remainder_endpoints=endpoints,
                       speed_interval=_speed_interval(lo, hi, bits))
    if nu == Q(1, 4):
        # P = (r - 4) ((r - 2)^2 - 4/3). The smaller quadratic root
        # lies in (lo, hi) iff 2 - hi < 2/sqrt(3) < 2 - lo.
        a, b = Q(8, 3), Q(-4)
        factored = (-4 * a, a - 4 * b, b - 4, 1)
        squares = ((2 - hi)**2, (2 - lo)**2)
        if p != factored or not squares[0] < Q(4, 3) < squares[1]:
            raise ArithmeticError("failed Poisson solid algebraic identity")
        certificate["poisson_squares"] = squares
        certificate["poisson_factor"] = (a, b, Q(1))
    return certificate


# Each complex pressure or velocity is a pair of rational coordinates.
def _pair(value):
    if not isinstance(value, (tuple, list)) or len(value) != 2:
        raise ValueError("expected a real and an imaginary component")
    return tuple(map(_rational, value))


def _impedance(z):
    z = _rational(z)
    if z <= 0:
        raise ValueError("impedance must be positive")
    return z


def _stack(layers):
    stack = []
    for z, cosine, sine in layers:
        z, c, s = _impedance(z), _rational(cosine), _rational(sine)
        if c * c + s * s != 1:
            raise ValueError("phase must be on the rational unit circle")
        stack.append((z, c, s))
    return tuple(stack)


def _norm(x):
    return x[0]**2 + x[1]**2


def _divide(x, y):
    norm = _norm(y)
    return ((x[0] * y[0] + x[1] * y[1]) / norm,
            (x[1] * y[0] - x[0] * y[1]) / norm)


def _propagate(p, u, z, c, s):
    """Apply p' = c p + i z s u, u' = c u + i s p/z (time factor exp(-i wt))."""
    return ((c * p[0] - z * s * u[1], c * p[1] + z * s * u[0]),
            (c * u[0] - s * p[1] / z, c * u[1] + s * p[0] / z))


def verify_scattering(z1, z2, layers, R, T):
    """Check net flux and both exit boundary conditions by forward propagation."""
    z1, z2 = _impedance(z1), _impedance(z2)
    R, T = _pair(R), _pair(T)
    if _norm(R) + (z1 / z2) * _norm(T) != 1:
        raise ValueError("energy imbalance")
    p, u = (1 + R[0], R[1]), ((1 - R[0]) / z1, -R[1] / z1)
    for layer in _stack(layers):
        p, u = _propagate(p, u, *layer)
    if p != T or u != (T[0] / z2, T[1] / z2):
        raise ValueError("exit pressure or velocity mismatch")
    return True


def scattering(z1, z2, layers=()):
    """Unit incident pressure and outgoing load. Layers are (Z, cos phase, sin phase).

    Order the lossless layers from source to load. Use (Z, 0, 1) for a quarter
    wavelength. The empty stack is a single interface.
    """
    z1, z2, stack = _impedance(z1), _impedance(z2), _stack(layers)
    # Map unit exit pressure back to the entrance, then divide out the incident
    # component (p + Z1 u)/2 to obtain unit incident pressure.
    p, u = (Q(1), Q(0)), (1 / z2, Q(0))
    for z, c, s in reversed(stack):
        p, u = _propagate(p, u, z, c, -s)
    incident = (p[0] + z1 * u[0], p[1] + z1 * u[1])
    reflected = (p[0] - z1 * u[0], p[1] - z1 * u[1])
    R, T = _divide(reflected, incident), _divide((2, 0), incident)
    verify_scattering(z1, z2, stack, R, T)
    r, t = _norm(R), (z1 / z2) * _norm(T)
    return dict(R=R, T=T, reflected=r, transmitted=t, total=r + t)
