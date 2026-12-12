"""Fixed case catalogue and byte-canonical, independently replayable proofs."""

import json
from fractions import Fraction as Q
from pathlib import Path

if __name__ == "__main__":
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from elasticerts.elasticity import acoustic, speed_ratio, stiffness
from elasticerts.grid import courant2, pattern, rollout
from elasticerts.waves import rayleigh, scattering


CORPUS = Path(__file__).resolve().parents[2] / "data" / "certificates.jsonl"


def cases():
    crystals = (
        ("isotropic", (1, 1)), ("isotropic", (-1, 2)),
        ("cubic", (11, 2, 3)), ("hexagonal", (11, 2, 3, 17, 2)),
        ("orthotropic", (12, 13, 17, -3, 4, 1, 2, 3, 5)),
    )
    directions = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, 1, 1),
                  (Q(3,5), Q(4,5), 0), (Q(-2,7), Q(3,7), Q(6,7)), (2, -3, 4))
    for family, parameters in crystals:
        for n in directions:
            yield "elastic", (family, parameters, n, Q(3, 2))
    for family, parameters, n in (
        ("isotropic", (-2, 3), (1, 0, 0)),
        ("isotropic", (1, 0), (0, 1, 0)),
        ("cubic", (2, 3, 4), (1, 1, 0)),
        ("cubic", (6, -4, 2), (1, 1, 1)),
        ("hexagonal", (9, 1, 6, 5, 2), (1, 0, 1)),
        ("orthotropic", (4, 4, 4, -3, 3, 3, 1, 1, 1), (1, 2, 1)),
        ("orthotropic", (5, 6, 7, 1, 2, 1, 1, 1, -1), (1, 0, 0)),
    ):
        yield "elastic", (family, parameters, n, 1)

    for nu in (Q(-999999999, 10**9), Q(-15,17), Q(-3,5), Q(-1,2), Q(-5,123),
               0, Q(1,8), Q(1,4), Q(1,3), Q(2,5), Q(49,100), Q(499999999, 10**9)):
        yield "rayleigh", (nu,)

    quarter = (6, 0, 1)
    first, second = (6, Q(3,5), Q(4,5)), (8, Q(5,13), Q(-12,13))
    for args in ((4, 9, ()), (9, 4, ()), (3, 3, ()), (4, 9, (quarter,)),
                 (4, 9, ((5, 0, 1),)), (1, 4, ((2, 0, 1), (3, 0, 1))),
                 (4, 9, (first, second)), (9, 4, (second, first)),
                 (4, 9, (quarter, first, quarter))):
        yield "scattering", args

    for args in ((3, 2, 1, 47, 97, 45, 5), (18, 3, 5, 69, -21, 53, 7),
                 (23, 7, 12, 127, 128, 64, 11), (34, 5, 19, 64, 64, 64, 13)):
        yield "grid", args


def prove(kind, args, native):
    """Compute the claim and cross-check its numerical content before encoding."""
    if kind == "elastic":
        family, parameters, n, rho = args
        material = stiffness(family, parameters)
        sound = acoustic(material["matrix"], n, rho)
        if material["stable"] and not sound["positive"]:
            raise ArithmeticError("stable tensor failed acoustic check")
        native.elastic(material, n, sound)
        return dict(stiffness=material, acoustic=sound)
    if kind == "rayleigh":
        nu, = args
        ratio = speed_ratio(nu)
        root = rayleigh(nu)
        if ratio["gamma2"] != root["gamma2"]:
            raise ArithmeticError("inconsistent speed ratio")
        native.rayleigh(nu, root["interval"])
        return dict(speed=ratio, root=root)
    if kind == "scattering":
        result = scattering(*args)
        native.scattering(*args, result["R"], result["T"])
        return result
    if kind == "grid":
        nx, ny, steps, a, b, c, seed = args
        inputs = (pattern(nx, ny, seed), nx, ny, steps, a, b, c)
        fields = rollout(*inputs)
        for path in native.paths:
            if native.run(*inputs, path) != fields:
                raise ArithmeticError(f"native path {path} disagrees")
        return dict(courant2=courant2(a, b, c), fields=fields)
    raise ValueError("unknown certificate")


def _fraction(q):
    if type(q) is not Q:
        raise TypeError("unsupported record value")
    return q.numerator if q.denominator == 1 else str(q)


def encode(record):
    text = json.dumps(record, sort_keys=True, separators=(",", ":"), default=_fraction,
                      allow_nan=False)
    return (text + "\n").encode("ascii")


def replay(native):
    for kind, args in cases():
        yield encode(dict(kind=kind, inputs=args, proof=prove(kind, args, native)))


def verify(stream, expected):
    """Compare with fresh proofs. Bound reads even for unterminated input."""
    count = 0
    for count, row in enumerate(expected, 1):
        if stream.readline(len(row) + 1) != row:
            raise ValueError(f"invalid or missing certificate at line {count}")
    if stream.read(1):
        raise ValueError("trailing data")
    return count
