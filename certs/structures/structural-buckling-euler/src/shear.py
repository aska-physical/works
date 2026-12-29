"""Two-node Timoshenko elements. Unit span, EI = 1/3, unit end loads."""

from fractions import Fraction as Q


EI = Q(1, 3)


def _positive(number):
    if type(number) is not int or number < 1:
        raise ValueError("expected a positive integer")
    return number


def shear_rigidity(slenderness):
    # Rectangular section, Poisson ratio 1/4 and shear factor 5/6.
    return 4 * EI * _positive(slenderness) ** 2


def _tip(n, shear, full, load, couple):
    """Integrate rotation increments, then check every nodal force and couple."""
    a = Q(1, n)
    bending = EI + (shear * a * a / 12 if full else 0)
    w = theta = Q(0)
    forces = [Q(0)] * (2 * n + 2)
    for i in range(n):
        # The end loads determine the exact moment at each midpoint.
        moment = couple + load * (1 - (i + Q(1, 2)) * a)
        new_theta = theta + a * moment / bending
        new_w = w + a * (load / shear + (theta + new_theta) / 2)

        # Test against the original weak form. Linear shear times each
        # linear test function integrates with weights (2, 1) and (1, 2).
        left = shear * ((new_w - w) / a - theta)
        right = shear * ((new_w - w) / a - new_theta)
        mean = (left + right) / 2
        if not full:
            left = right = mean
        m = EI * (new_theta - theta) / a
        local = (-mean, -m - a * (2 * left + right) / 6,
                 mean, m - a * (left + 2 * right) / 6)
        for j, value in enumerate(local):
            forces[2 * i + j] += value
        w, theta = new_w, new_theta

    target = [-load, -load - couple] + [0] * (2 * n - 2) + [load, couple]
    if forces != target:
        raise ArithmeticError("Timoshenko weak equilibrium failed")
    return w, theta


def locking(slenderness, elements):
    """Return the full and selectively reduced compliances with exact checks."""
    n = _positive(elements)
    shear = shear_rigidity(slenderness)
    excess = shear / (12 * n * n * EI)
    continuum = 1 + 1 / shear
    thin = 1 - Q(1, 4 * n * n)
    full, _ = _tip(n, shear, True, 1, 0)
    reduced, _ = _tip(n, shear, False, 1, 0)
    moment_full = _tip(n, shear, True, 0, 1)
    moment_reduced = _tip(n, shear, False, 0, 1)
    if (continuum / full != 1 + excess
            or excess != Q(slenderness ** 2, 3 * n * n)
            or reduced != thin + 1 / shear
            or moment_reduced != (Q(3, 2), 3)
            or moment_full != tuple(x / (1 + excess) for x in moment_reduced)):
        raise ArithmeticError("inconsistent cantilever compliance")
    return {
        "kind": "locking", "slenderness": slenderness, "elements": n,
        "shear_rigidity": shear, "stiffness_ratio": continuum / full,
        "tip_force_continuum": continuum, "tip_force_full": full,
        "tip_force_reduced": reduced, "reduced_thin_limit": thin,
        "tip_moment_full": list(moment_full), "tip_moment_reduced": list(moment_reduced),
    }


def binary32(x):
    """Nearest binary32 value as a rational, ties to even. Reject overflow."""
    x = Q(x)
    if x == 0:
        return Q(0)
    if x < 0:
        return -binary32(-x)
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if x < Q(2) ** exponent:
        exponent -= 1
    step = Q(2) ** max(exponent - 23, -149)
    value = round(x / step) * step
    if value >= 2 ** 128:
        raise OverflowError("outside finite binary32")
    return value


def drift(slenderness):
    """Eliminate the tip displacement in a reduced one-element cantilever."""
    a = shear_rigidity(slenderness)
    b, c = -a / 2, EI + a / 4
    determinant = a * c - b * b
    pivot = determinant / a
    exact = c / determinant
    condition = (a - b) ** 2 / determinant
    if pivot != EI or condition != 9 * slenderness ** 2 or exact != Q(3, 4) + 1 / a:
        raise ArithmeticError("inconsistent exact Schur complement")

    rnd = binary32
    aa, bb, cc = map(rnd, (a, b, c))
    factor = rnd(bb / aa)
    dd = rnd(cc - rnd(factor * bb))
    row = {
        "kind": "binary32", "slenderness": slenderness, "condition_inf": condition,
        "entries": [a, b, c], "rounded_entries": [aa, bb, cc],
        "pivot": pivot, "rounded_pivot": dd, "tip": exact,
    }
    if dd == 0:
        row["status"] = "zero pivot"
    else:
        theta = rnd(-factor / dd)
        w = rnd(rnd(1 - rnd(bb * theta)) / aa)
        row.update(status="solved", rounded_tip=w, relative_error=abs(w / exact - 1))
    return row


def records():
    for r in (10, 100, 1000, 10000):
        for n in (1, 2, 4, 8, 16, 32, 64):
            yield locking(r, n)
    for r in (1000, 2000, 4000, 7000, 10000):
        yield drift(r)
