"""Produce the rational fixtures using closed forms and exact phase coordinates."""

import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path


def encode(value):
    if isinstance(value, Fraction):
        return str(value)
    raise TypeError(f"Unexpected value of type {type(value).__name__}")


def write_rows(path, rows):
    with path.open("w", encoding="ascii", newline="\n") as stream:
        for row in rows:
            stream.write(json.dumps(row, default=encode, sort_keys=True, separators=(",", ":")))
            stream.write("\n")


Q = Fraction


def flux_ratio(r, cells):
    """Closed sum of both geometric tails with each endpoint counted by half."""
    if r == 1:
        return Q(1)
    return (1 + r) * (1 - r**cells) / ((1 - r) * cells * (1 + r**cells))


def interior_mean(r, cells):
    """Normalized mean over all nodes except the two faces."""
    if r == 1:
        return Q(1)
    return 2 * (r - r**cells) / ((1 - r) * (cells - 1) * (1 + r**cells))


def slabs():
    # Choose the decay root first so the characteristic equation is rational.
    # Each tuple gives r, mass, permeability, charge, spacing and applied field.
    materials = (
        ("1/2", "1", "1", "2", "1", "1"),
        ("2/3", "3/4", "5/4", "3", "1/2", "7/4"),
        ("3/4", "2", "7/5", "2", "7/3", "5/9"),
        ("4/5", "5/2", "1/3", "7/4", "2", "8"),
        ("1", "1", "1", "2", "1", "1"),
        ("1", "3/4", "5/4", "3", "1/2", "7/4"),
    )
    sizes = (*range(2, 10), 15, 16, 31, 32, 63, 64, 127, 128)
    for material in materials:
        r, m, mu, q, h, b0 = map(Q, material)
        inv = (1 - r)**2 / (r * h**2)
        ns = m * inv / (mu * q**2)
        for cells in sizes if ns else (2, 3, 8, 9, 31, 32):
            powers = [r**j for j in range(cells + 1)]
            scale = b0 / (1 + powers[cells])
            density = scale * (1 - r) / (mu * h)
            fields = [scale * (powers[j] + powers[cells - j]) for j in range(cells + 1)]
            currents = [density * (powers[j] - powers[cells - 1 - j]) for j in range(cells)]
            yield {
                "m": m, "mu": mu, "ns": ns, "q": q, "h": h, "b0": b0, "N": cells,
                "inv": inv, "r": r, "B": fields, "J": currents,
                "ratio": flux_ratio(r, cells), "next_ratio": flux_ratio(r, cells + 1),
                "interior": interior_mean(r, cells), "next_interior": interior_mean(r, cells + 1),
                "bound": (1 + r) / ((1 - r) * cells) if ns else Q(1),
            }


def gl_cases():
    materials = (("1", "1"), ("1/2", "7/9"), ("3/2", "25/4"),
                 ("9/16", "4/25"), ("16/5", "3/7"))
    half, step = Q(1, 2), Q(1, 10**9)
    regimes = (Q(1, 32), Q(1, 8), Q(1, 4), Q(49, 100), half - step, half,
               half + step, Q(51, 100), Q(1), Q(2), Q(32))
    for material, k2 in product(materials, regimes):
        lambda2, hc2 = map(Q, material)
        ratio2 = 2 * k2
        yield {
            "lambda2": lambda2, "xi2": lambda2 / k2, "hc2": hc2, "k2": k2,
            "upper2": ratio2 * hc2, "ratio2": ratio2, "gap": (1 - ratio2) * hc2,
            "tag": "I" if k2 < half else "II" if k2 > half else "boundary",
        }


def circle(t):
    """Cosine and sine from the tangent of a half angle."""
    denominator = 1 + t*t
    return (1 - t*t) / denominator, 2*t / denominator


def junctions():
    # The AC voltage probes the frequency law independently of the DC bias.
    # Each tuple gives the phase parameter, critical current, Planck constant
    # and elementary charge in a system of rational units.
    devices = (
        ("-2", "7/3", "3", "1"),
        ("-1", "3", "7/4", "2/3"),
        ("0", "1", "1", "1/2"),
        ("1/2", "9/4", "2", "3/7"),
        ("1", "1/2", "9/5", "1/2"),
    )
    epsilon = Q(1, 10**5)
    positive = (Q(4, 5), 1 - epsilon, Q(1), 1 + epsilon)
    biases = (Q(0), *positive, *(-x for x in positive))
    for device, bias, voltage in product(devices, biases, (Q(-2, 7), Q(0), Q(5, 4))):
        t, ic, hplanck, e = map(Q, device)
        c, s = circle(t)
        ib = bias * ic
        current = ic * s
        yield {
            "t": t, "c": c, "s": s, "ic": ic, "ib": ib,
            "hplanck": hplanck, "e": e, "voltage": voltage, "phi0": hplanck / (2*e),
            "ej": ic, "current": current, "u0": 2*ic*t*t / (1 + t*t), "tilt": -ib,
            "slope": current - ib, "margin": (1 - bias) * (1 + bias),
            "freq": 2*e*voltage / hplanck,
            "tag": "sub" if abs(bias) < 1 else "over" if abs(bias) > 1 else "critical",
        }


def squids():
    means = (Q(-5), Q(-1), Q(-1, 3), Q(0), Q(1, 2), Q(1), Q(2))
    offsets = (Q(-2), Q(-1), Q(-1, 3), Q(0), Q(1, 2), Q(1), Q(3))
    devices = ((Q(3, 2), Q(3, 2)), (Q(2, 3), Q(5, 4)), (Q(3), Q(5, 7)))
    for a, d, (i1, i2) in product(means, offsets, devices):
        ca, sa = circle(a)
        cd, sd = circle(d)
        # Rotate the mean phase by opposite offsets. The total current
        # is u sin(A) + v cos(A), whose squared amplitude is u^2 + v^2.
        u, v = (i1 + i2) * cd, (i1 - i2) * sd
        yield {
            "a": a, "d": d, "i1": i1, "i2": i2,
            "c1": ca*cd - sa*sd, "s1": sa*cd + ca*sd,
            "c2": ca*cd + sa*sd, "s2": sa*cd - ca*sd,
            "diff": cd**2 - sd**2, "current": u*sa + v*ca, "sym": 2*i1*sa*cd,
            "peak2": u**2 + v**2, "sym2": (2*i1*cd)**2, "min2": (i1 - i2)**2,
            "max2": (i1 + i2)**2, "span": 4*i1*i2,
        }


def rings():
    materials = (("1", "1", "2", "2", "1"), ("3/2", "7/4", "5/3", "11/4", "8/9"))
    fractions = ("-9/2", "-3", "-5/4", "-1/2", "-1/3", "0",
                 "1/4", "1/2", "1", "3/2", "9/4", "7/2")
    for material, f, n, shift in product(materials, map(Q, fractions), (-3, 0, 1), (-5, 2)):
        m, ns, q, hplanck, e0 = map(Q, material)
        phi0 = hplanck / q
        # Both endpoints are minimizers when the applied flux is a half integer.
        lo = -((Q(1, 2) - f) // 1)
        hi = (Q(1, 2) + f) // 1
        translated = f + shift
        yield {
            "m": m, "ns": ns, "q": q, "hplanck": hplanck, "e0": e0, "n": n,
            "phi0": phi0, "f": f, "flux": f * phi0,
            "circulation": (n - f) * hplanck * ns * q / m, "fluxoid": n * phi0,
            "lo": lo, "hi": hi, "energy": e0 * (lo - f)**2, "shift": shift,
            "shifted": e0 * (round(translated) - translated)**2,
        }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "data")
    output = parser.parse_args().output
    output.mkdir(parents=True, exist_ok=True)
    for name, producer in (("slab", slabs), ("gl", gl_cases), ("junction", junctions),
                           ("squid", squids), ("ring", rings)):
        write_rows(output / f"{name}.jsonl", producer())


if __name__ == "__main__":
    main()
