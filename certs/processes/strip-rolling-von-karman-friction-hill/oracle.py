"""Construct the rolling certificates using integers and rational arithmetic."""

from fractions import Fraction
from hashlib import sha256
from math import isqrt
import json


def normal32(value):
    """Round a positive normal to nearest, ties to even, and return its bits."""
    if value <= 0:
        raise ValueError("expected a positive operand")
    exponent = value.numerator.bit_length() - value.denominator.bit_length()
    if value < Fraction(2) ** exponent:
        exponent -= 1
    scaled = value * Fraction(2) ** (23 - exponent)
    mantissa, remainder = divmod(scaled.numerator, scaled.denominator)
    twice = 2 * remainder
    if twice > scaled.denominator or (twice == scaled.denominator and mantissa % 2):
        mantissa += 1
    if mantissa == 1 << 24:
        mantissa >>= 1
        exponent += 1
    if not -126 <= exponent <= 127:
        raise ValueError("expected a finite normal result")
    bits = ((exponent + 127) << 23) | (mantissa - (1 << 23))
    return mantissa * Fraction(2) ** (exponent - 23), f"{bits:08x}"


def witness():
    radius, draft, mu = 3471, 316, Fraction(5, 16)
    exact = (mu.numerator * (2 * radius - draft)) ** 2
    exact -= mu.denominator ** 2 * draft * (4 * radius - draft)
    bits = {}

    def step(name, value):
        rounded, bits[name] = normal32(value)
        return rounded

    r = step("radius", radius)
    d = step("draft", draft)
    coefficient = step("mu", mu)
    diameter = step("diameter", 2 * r)
    ratio = step("ratio", d / diameter)
    cosine = step("cosine", 1 - ratio)
    cosine2 = step("cosine2", cosine * cosine)
    sine2 = step("sine2", 1 - cosine2)
    mu2 = step("mu2", coefficient * coefficient)
    drive = step("drive", mu2 * cosine2)
    margin = step("margin", drive - sine2)
    if (r, d, coefficient) != (radius, draft, mu) or not exact < 0 < margin:
        raise ValueError("lost the sign reversal on exactly represented inputs")
    return {
        "radius": radius, "draft": draft, "mu": str(mu),
        "cleared_margin": exact, "rounded_margin": str(margin), "bits": bits,
    }


def need(ok, message):
    if not ok:
        raise ValueError(message)


def rational(x):
    need(type(x) in (int, Fraction), "expected an integer or fraction")
    return Fraction(x)


def bite(radius, draft, mu):
    radius, draft, mu = map(rational, (radius, draft, mu))
    need(radius > 0 and 0 < draft < 2 * radius and mu >= 0, "invalid bite")
    c = 1 - draft / (2 * radius)
    tangent2 = 1 / (c * c) - 1
    small = radius * mu**2
    margin = (2 * radius - draft)**2 * mu**2 - draft * (4 * radius - draft)
    need((margin >= 0) == (tangent2 <= mu**2), "cleared sign")
    need(tangent2 - draft / radius ==
         draft**2 * (3 * radius - draft) / (radius * (2 * radius - draft)**2) > 0,
         "strict draft bound")
    need(margin < 0 or draft < small, "refusal obstruction")

    # Enclose the possibly irrational threshold by adjacent dyadic cosines.
    scale = 1 << 64
    cosine2 = 1 / (1 + mu**2)
    j = isqrt((scale * scale * cosine2.numerator) // cosine2.denominator)
    lo = Fraction(j, scale)
    hi = lo if lo**2 == cosine2 else Fraction(j + 1, scale)
    candidate = Fraction(isqrt(cosine2.numerator), isqrt(cosine2.denominator))
    if candidate**2 == cosine2:
        hi = lo = candidate
    return dict(radius=radius, draft=draft, mu=mu, cosine=c, tangent2=tangent2,
                margin=margin, self_entry=margin >= 0, small_angle_max=small,
                geometric_max=[2 * radius * (1 - hi), 2 * radius * (1 - lo)])


def slab(radius, exit_gap, angles, coefficients, strength, width, speed, compliance):
    """March inwards from both free ends using signed midpoint traction."""
    radius, exit_gap, strength, width, speed, compliance = map(
        rational, (radius, exit_gap, strength, width, speed, compliance))
    angles = list(map(rational, angles))
    coefficients = list(map(rational, coefficients))
    need(min(radius, exit_gap, strength, width, speed, compliance, *coefficients) > 0,
         "non-positive parameter")
    need(len(angles) == len(coefficients) + 1 and len(coefficients) >= 2
         and len(coefficients) % 2 == 0 and 1 > angles[0] and angles[-1] == 0
         and all(i > j for i, j in zip(angles, angles[1:])), "invalid mesh")
    n = len(coefficients) // 2
    x = [2 * radius * t / (1 + t*t) for t in angles]
    h = [exit_gap + 2 * t * distance for t, distance in zip(angles, x)]
    y = strength
    length = x[0]
    d = h[0] - h[-1]
    need(bite(radius, d, coefficients[0])["self_entry"], "no entry")
    flux = h[n] * speed
    velocities = [flux / g for g in h]
    need(velocities[0] < velocities[n] == speed < velocities[-1], "slip signs")

    def march(start, step):
        branch = [y]
        for i in range(start, n, step):
            j = i + step
            mean = (h[i] + h[j]) / 2
            drag = coefficients[min(i, j)] * abs(x[j] - x[i])
            need(mean > drag, "singular step")
            pressure = ((mean + drag) * branch[-1] + y * (h[j] - h[i])) / (mean - drag)
            need(pressure > branch[-1], "non-increasing branch")
            branch.append(pressure)
        return branch

    incoming = march(0, 1)
    outgoing = march(len(h) - 1, -1)
    need(incoming[-1] == outgoing[-1], "branches miss")
    p = incoming + outgoing[-2::-1]
    cells = []
    force = moment = plastic = heat = 0
    for i, mu in enumerate(coefficients):
        gap = (h[i] + h[i+1]) / 2
        average = (p[i] + p[i+1]) / 2
        dx = x[i] - x[i+1]
        u = flux / gap
        tau = mu * average * (1 if i < n else -1)
        loss = 2 * width * dx * tau * (speed - u)
        work = width * flux * y * (h[i] - h[i+1]) / gap
        need(min(work, loss) > 0, "negative dissipation")
        cells.append(dict(mu=mu, dx=dx, speed=u, shear=tau, work=work, heat=loss))
        force += width * average * dx
        moment += width * radius * tau * dx
        plastic += work
        heat += loss
    omega = speed / radius
    power = 2 * moment * omega
    lower = width * y * length
    need(power == plastic + heat, "power balance")
    need(0 < moment < radius * max(coefficients) * force, "torque bound")
    need(lower < force < p[n] * width * length, "force bounds")
    result = dict(radius=radius, width=width, yield_pressure=y, roll_speed=speed,
                  half_angle_tangents=angles, from_exit=x, gaps=h, pressure=p,
                  neutral=n, neutral_shear=Fraction(0), velocities=velocities, flux=flux,
                  forward_slip=(velocities[-1] - speed) / speed,
                  backward_slip=(speed - velocities[0]) / speed,
                  cells=cells, force=force, lower_force=lower, torque=moment,
                  omega=omega, power=power, plastic=plastic, heat=heat,
                  compliance=compliance,
                  flattened_radius=radius * (1 + compliance * force / (width * d)))
    if len(set(coefficients)) == 1:
        factor = 1 + coefficients[0] * length / (h[0] + h[-1])
        result.update(Qp=factor, mean_law_force=lower * factor)
    return result


def gauge(exit_gap):
    """At fixed draft, test the pressure needed for a trial contact length."""
    exit_gap = rational(exit_gap)
    need(exit_gap > 0, "invalid exit gauge")
    r, d, y, mu, c, length = map(Fraction, (197, 4, 4, '1/4', '21/788', 56))
    total = 2 * exit_gap + d
    critical = r * c * y * mu
    pressure = y * (1 + mu * length / total)
    elastic = (length**2 - d * (r - d/4)) / (r * c * length)
    effective = r * (1 + c * length * pressure / d)
    residual = ((1 - critical / total) * length**2
                - r * c * y * length - d * (r - d/4))
    need(residual == r * c * length * (elastic - pressure), "elastic residual")
    return dict(radius=r, draft=d, yield_pressure=y, mu=mu, compliance=c,
                exit_gap=exit_gap, threshold=(critical - d) / 2, length=length,
                mean_pressure=pressure, elastic_pressure=elastic, radius_update=effective,
                quadratic_residual=residual, obstructed=total <= critical)


def certificates():
    f = Fraction
    angles = [f(2, 9), f(1, 13), f(0)]
    profile = [f(2, 9), f(1, 6), f(1, 8), f(1, 13), f(1, 19), f(1, 37), f(0)]
    friction = [f(485, 572), f(18905, 21573), f(1136, 1751),
                f(129, 205), f(375553, 519129), f(12863, 14467)]
    return {
        "bite": [bite(f(r), f(d), f(m)) for r, d, m in (
            (5, 1, '3/4'), (5, 2, '3/4'), (5, '5/2', '3/4'), (5, 3, '3/4'),
            (5, '45/16', '3/4'), (5, 1, 0), (3471, 316, '5/16'))],
        "constant": [
            slab(f(2125), f(1888), angles, [f(4, 5)]*2, f(29), f(3), f(425), f(1, 10000)),
            slab(f(85), f(17), angles, [f(4, 5)]*2, f(1), f(1), f(1), f(1, 128)),
            slab(f(1573, 8), f(1213, 200), [f(1, 18), f(1, 57), 0],
                 [f(5, 33)]*2, 970, 1000, 1573, f(1, 45000))],
        "profile": slab(f(85), f(32), profile, friction, f(10), f(2), f(17), f(1, 5000)),
        "gauge": [gauge(g) for g in (f(1, 2), f(5, 8), f(5))],
        "binary32": witness(),
    }


def encode(record):
    return (json.dumps(record, default=str, indent=2, sort_keys=True) + "\n").encode()


def write():
    manifest = []
    for key, record in sorted(certificates().items()):
        path = "certificates/" + key + ".json"
        data = encode(record)
        with open(path, "wb") as file:
            file.write(data)
        manifest.append(sha256(data).hexdigest() + "  " + path + "\n")
    with open("SHA256SUMS", "wb") as file:
        file.write("".join(manifest).encode())


if __name__ == "__main__":
    write()
