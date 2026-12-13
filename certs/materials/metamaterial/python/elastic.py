"""One-coordinate mechanisms and isotropic stiffness certificates."""

from fractions import Fraction as F


def _hinge(kind, c, s, h, stiffness):
    if kind not in (-1, 0, 1) or min(c, s, h, stiffness) <= 0 or c*c + s*s != 1:
        raise ValueError("invalid hinge geometry or stiffness")

    if kind == 0:
        # Counter-rotating squares. h denotes the side length in this case.
        x = y = 2 * h * (c + s)
        dx = dy = 2 * h * (c - s)
    else:
        # Unit rib, signed angle. Require clearance between opposing ribs.
        if kind < 0 and h <= 2 * s:
            raise ValueError("intersecting re-entrant ribs")
        x, y = 2 * c, 2 * (h + kind * s)
        dx, dy = -2 * kind * s, 2 * c

    if dx == 0:
        raise ValueError("stationary pitch")
    a, b = dx / x, dy / y
    scale = x * y / stiffness
    s11, s12, s22 = scale * a*a, scale * a*b, scale * b*b
    if s11 <= 0 or s22 <= 0 or s11 * s22 != s12 * s12:
        raise ValueError("expected rank-one compliance")
    nu = -s12 / s11
    valid = {-1: -2 < nu < 0, 0: nu == -1, 1: nu > 0}
    if nu != -b / a or not valid[kind]:
        raise ValueError("Poisson ratio outside the specified mechanism regime")
    return [x, y, a, b, s11, s12, s22, nu]


def _stability(d, nu):
    # For unit Young's modulus these are the two compliance eigenvalues.
    volume = 1 - (d - 1) * nu
    shear = 1 + nu
    return [volume, shear, int(volume > 0 and shear > 0)]


def _bounds(d, k1, g1, k2, g2, f1, f2):
    if min(k1, k2, g1, g2, f1, f2) <= 0 or f1 + f2 != 1:
        raise ValueError("invalid phase data")

    def shifts(k, g):
        if d == 2:
            return g, k * g / (k + 2 * g)
        return 4 * g / 3, g * (9*k + 8*g) / (6 * (k + 2*g))

    low = shifts(min(k1, k2), min(g1, g2))
    high = shifts(max(k1, k2), max(g1, g2))

    def bracket(a, b, shift_low, shift_high):
        def shifted(z):
            return 1 / (f1 / (a + z) + f2 / (b + z)) - z

        reuss, voigt = shifted(0), f1*a + f2*b
        lo, hi = shifted(shift_low), shifted(shift_high)
        if not 0 < reuss <= lo <= hi <= voigt:
            raise ValueError("inconsistent modulus bounds")
        return [reuss, lo, hi, voigt, (reuss + voigt) / 2]

    return bracket(k1, k2, low[0], high[0]), bracket(g1, g2, low[1], high[1])


def _mixture(d, k1, g1, k2, g2, f1, f2, kt, gt):
    bulk, shear = _bounds(d, k1, g1, k2, g2, f1, f2)
    witnesses = bulk + shear
    pairs = [(k1, g1), (k2, g2), *zip(bulk, shear), (kt, gt)]
    for k, g in pairs:
        a, b = d * k, 2 * g
        if min(a, b) <= 0:
            raise ValueError("nonpositive stiffness eigenvalue")
        nu = (a - b) / ((d - 1)*a + b)
        if not _stability(d, nu)[-1]:
            raise ValueError("isotropic stability failed")
        witnesses.extend([a, b, nu])

    for trial, bounds in ((kt, bulk), (gt, shear)):
        witnesses.append(int(bounds[1] <= trial <= bounds[2]))
    return witnesses


def check(tag, args):
    if any(type(value) not in (int, F) for value in args):
        raise ValueError("exact numeric arguments required")
    args = tuple(map(F, args))
    if tag == "hinge" and len(args) == 5:
        return _hinge(*args)
    if args and args[0] in (2, 3):
        if tag == "stable" and len(args) == 2:
            return _stability(*args)
        if tag == "mixture" and len(args) == 9:
            return _mixture(*args)
    raise ValueError("invalid elasticity record")


def cases():
    for c, s in ((F(3, 5), F(4, 5)), (F(5, 13), F(12, 13))):
        for kind in (-1, 0, 1):
            yield "hinge", (kind, c, s, 2, F(7, 3))

    eps = F(1, 10**7)
    for d in (2, 3):
        upper = F(1, d - 1)
        for nu in (-1 - eps, -1, -1 + eps, 0, upper - eps, upper, upper + eps):
            yield "stable", (d, nu)

        base = (d, 2, 1, 11, 6, F(2, 5), F(3, 5))
        reversed_phases = (d, 11, 6, 2, 1, F(3, 5), F(2, 5))
        crossed = (d, F(3, 2), 5, 7, F(3, 4), F(1, 3), F(2, 3))
        equal = (d, 2, 1, 2, 1, F(1, 4), F(3, 4))
        for phases in (base, reversed_phases, crossed, equal):
            k, g = _bounds(*map(F, phases))
            km, gm = (k[1] + k[2]) / 2, (g[1] + g[2]) / 2
            if phases == reversed_phases:
                yield "mixture", phases + (k[1], g[2])
            else:
                yield "mixture", phases + (km, gm)
            if phases == base:
                for trial in ((k[1] - eps, gm), (k[2] + eps, gm),
                              (km, g[1] - eps), (km, g[2] + eps)):
                    yield "mixture", phases + trial
