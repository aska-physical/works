"""Near-straight, unit-link planar 2R inverse acceleration witnesses.

Start at rest with unit joint inertia matrix and compensated loads. Then
J τ = a, so the full-rank pseudoinverse command is τ = J⁻¹ a. This is a
controller example. The direct static torque Jᵀ F has no inverse factor.
"""

from fractions import Fraction as Q
from operator import mul, sub, truediv
from struct import Struct


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _rounded_solve(jacobian, target, fmt):
    """Cramer's rule with input rounding and separate, unfused operations.

    Binary32 uses a binary64 intermediate. Check each final rounding against
    both adjacent representable values using the exact rational operation.
    The fixed examples have finite, nonzero, normal intermediates.
    """
    codec = Struct(fmt)

    def rounded(value, exact):
        raw = codec.pack(float(value))
        result = codec.unpack(raw)[0]
        bits = int.from_bytes(raw, "big")
        error = abs(Q(result) - exact)
        for neighbor in (bits - 1, bits + 1):
            other = codec.unpack(neighbor.to_bytes(codec.size, "big"))[0]
            distance = abs(Q(other) - exact)
            _require(error < distance or (error == distance and bits % 2 == 0),
                     "operation did not round to nearest, ties to even")
        return result

    def compute(operation, left, right):
        return rounded(operation(left, right), operation(Q(left), Q(right)))

    def minor(a, b, c, d):
        return compute(sub, compute(mul, a, d), compute(mul, b, c))

    a, b, c, d = (rounded(v, v) for row in jacobian for v in row)
    x, y = (rounded(v, v) for v in target)
    determinant = minor(a, b, c, d)
    _require(determinant > 0, "rounded solve lost rank")
    first = compute(truediv, minor(x, b, y, d), determinant)
    second = compute(truediv, minor(a, x, c, y), determinant)
    input_det = Q(a) * Q(d) - Q(b) * Q(c)
    return input_det, determinant, (first, second)


def _witness(bits, precision, fmt):
    # The first link points along the unit task acceleration (x, y).
    x, y = Q(3, 5), Q(4, 5)
    t = Q(25, 2 ** (precision + 4))
    cos_q, sin_q = (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)
    u, v = x*cos_q - y*sin_q, y*cos_q + x*sin_q
    jacobian = ((-y - v, -v), (x + u, u))
    (a, b), (c, d) = jacobian
    det = a*d - b*c
    _require(x*x + y*y == u*u + v*v == 1, "link length")
    _require(det == sin_q > 0, "elbow determinant")

    def residual(torque):
        first, second = torque
        return (a*first + b*second - x)**2 + (c*first + d*second - y)**2

    inverse = (cos_q / sin_q, -1 / t)
    _require(residual(inverse) == 0, "exact inverse command")
    static = (a*x + c*y, b*x + d*y)
    _require(static == (-sin_q, -sin_q), "radial static torque")

    # The larger squared singular value is at most the trace. The radial
    # unit vector gives a Rayleigh quotient bounding the smaller from above.
    trace = a*a + b*b + c*c + d*d
    lower = det**2 / trace
    upper = sum(z*z for z in static)
    damping = Q(1, 100)
    _require(0 < lower <= upper < damping**2, "singularity margin")

    # Solve (JᵀJ + λ²I) τ = Jᵀa. Positive definiteness gives uniqueness.
    h = a*a + c*c + damping**2
    k = a*b + c*d
    m = b*b + d*d + damping**2
    delta = h*m - k*k
    _require(h > 0 and delta > 0, "damped normal matrix")
    first = (m*static[0] - k*static[1]) / delta
    second = (h*static[1] - k*static[0]) / delta
    damped = (first, second)
    _require((h*first + k*second, k*first + m*second) == static,
             "damped normal equations")
    _require(Q(99, 100) < residual(damped) < 1, "damped tracking loss")

    input_det, rounded_det, command = _rounded_solve(jacobian, (x, y), fmt)
    rounded = tuple(map(Q, command))
    error = abs((rounded[1] - inverse[1]) / inverse[1])
    gain = max(map(abs, rounded)) / max(map(abs, damped))
    _require(rounded[1] == -(2**precision) and error == Q(9, 16),
             "second joint drift")
    _require(gain > 10**10 and residual(rounded) > Q(1, 4),
             "amplification and tracking error")

    return {
        "id": f"drift-binary{bits}",
        "kind": "drift",
        "tan_half_elbow": str(t),
        "radial": [str(x), str(y)],
        "jacobian": [list(map(str, row)) for row in jacobian],
        "determinant": str(det),
        "det_on_rounded_inputs": str(input_det),
        "rounded_determinant_hex": rounded_det.hex(),
        "sigma_min_sq_bounds": [str(lower), str(upper)],
        "static_torque": list(map(str, static)),
        "inverse_torque": list(map(str, inverse)),
        "rounded_torque_hex": [z.hex() for z in command],
        "joint2_relative_error": str(error),
        "rounded_tracking_error_sq": str(residual(rounded)),
        "damping": str(damping),
        "damped_torque": list(map(str, damped)),
        "damped_tracking_error_sq": str(residual(damped)),
        "rounded_to_damped_peak_ratio": str(gain),
    }


def records():
    """Return one reproducible cancellation witness for each precision."""
    return [_witness(32, 24, ">f"), _witness(64, 53, ">d")]
