"""Exact elasticity in Voigt order 11, 22, 33, 23, 13, 12 with engineering shears."""

from fractions import Fraction


def _q(x):
    if type(x) not in (int, Fraction):
        raise TypeError("expected an int or Fraction")
    return Fraction(x)


def _symmetric(matrix, size=None):
    a = tuple(tuple(map(_q, row)) for row in matrix)
    n = len(a)
    if not n or (size is not None and n != size) or any(len(row) != n for row in a):
        raise ValueError("wrong matrix dimensions")
    if any(a[i][j] != a[j][i] for i in range(n) for j in range(i)):
        raise ValueError("matrix must be symmetric")
    return a


def _dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def _apply(matrix, v):
    return tuple(_dot(row, v) for row in matrix)


def ldl(matrix):
    """Factor through the first nonpositive pivot, inclusive.

    The returned unit lower triangle factors the leading block of the same
    size. If pivot k fails, solve L^T v = e_k on that block and pad with
    zeros. This exhibits v^T A v = d_k even when d_k vanishes.
    """
    a = _symmetric(matrix)
    n = len(a)
    lower = [[Fraction(i == j) for j in range(n)] for i in range(n)]
    pivots, minors = [], []
    det = Fraction(1)
    obstruction = ()
    for j in range(n):
        weights = [lower[j][k] * pivots[k] for k in range(j)]
        pivot = a[j][j] - _dot(lower[j][:j], weights)
        pivots.append(pivot)
        det *= pivot
        minors.append(det)
        if pivot <= 0:
            v = [Fraction(0)] * n
            v[j] = Fraction(1)
            for i in reversed(range(j)):
                v[i] = -sum(lower[k][i] * v[k] for k in range(i + 1, j + 1))
            obstruction = tuple(v)
            if _dot(v, _apply(a, v)) != pivot:
                raise ArithmeticError("invalid obstruction")
            break
        for i in range(j + 1, n):
            lower[i][j] = (a[i][j] - _dot(lower[i][:j], weights)) / pivot
    m = len(pivots)
    return {
        "positive": not obstruction,
        "pivots": tuple(pivots),
        "minors": tuple(minors),
        "lower": tuple(tuple(row[:m]) for row in lower[:m]),
        "obstruction": obstruction,
    }


def orthotropic(c11, c22, c33, c12, c13, c23, c44, c55, c66):
    return _symmetric((
        (c11, c12, c13, 0, 0, 0),
        (c12, c22, c23, 0, 0, 0),
        (c13, c23, c33, 0, 0, 0),
        (0, 0, 0, c44, 0, 0),
        (0, 0, 0, 0, c55, 0),
        (0, 0, 0, 0, 0, c66),
    ))


def cubic(c11, c12, c44):
    return orthotropic(c11, c11, c11, c12, c12, c12, c44, c44, c44)


def isotropic(lam, mu):
    return cubic(_q(lam) + 2 * _q(mu), lam, mu)


def hexagonal(c11, c12, c13, c33, c44):
    """Transverse isotropy about the third coordinate axis."""
    c66 = (_q(c11) - _q(c12)) / 2
    return orthotropic(c11, c11, c33, c12, c13, c13, c44, c44, c66)


def stiffness(family, parameters):
    """Cross-check strict Born inequalities against the six-dimensional LDL."""
    p = tuple(map(_q, parameters))
    if family == "isotropic":
        lam, mu = p
        matrix = isotropic(*p)
        margins = {"mu": mu, "3lambda+2mu": 3 * lam + 2 * mu}
        if mu > 0 and 3 * lam + 2 * mu > 0:
            # Here lambda + mu > mu/3, so Poisson's ratio is defined.
            nu = lam / (2 * (lam + mu))
            margins.update({"1+nu": 1 + nu, "1/2-nu": Fraction(1, 2) - nu})
            if speed_ratio(nu)["ratio"] != (lam + 2 * mu) / mu:
                raise ArithmeticError("inconsistent speed ratio")
    elif family == "cubic":
        a, b, g = p
        matrix = cubic(*p)
        margins = {"c11-|c12|": a - abs(b), "c11+2c12": a + 2 * b, "c44": g}
    elif family == "hexagonal":
        a, b, f, d, g = p
        matrix = hexagonal(*p)
        margins = {
            "c11-|c12|": a - abs(b),
            "(c11+c12)c33-2c13^2": (a + b) * d - 2 * f**2,
            "c44": g,
        }
    elif family == "orthotropic":
        a, b, c, f, g, h, c44, c55, c66 = p
        matrix = orthotropic(*p)
        margins = {
            "c11": a,
            "c11*c22-c12^2": a * b - f**2,
            "normal_det": a * b * c + 2 * f * g * h - a * h**2 - b * g**2 - c * f**2,
            "c44": c44, "c55": c55, "c66": c66,
        }
    else:
        raise ValueError("unknown crystal family")
    stable = all(value > 0 for value in margins.values())
    witness = ldl(matrix)
    if stable != witness["positive"]:
        raise ArithmeticError("Born and LDL results disagree")
    return {"matrix": matrix, "margins": margins, "ldl": witness, "stable": stable}


def speed_ratio(nu):
    """Return cP²/cS² and exact witnesses on the open stability interval.

    With N = 2-2ν and D = 1-2ν, the quotient-rule numerator N'D-ND'
    simplifies to 2. Also 3N-4D = 2(1+ν). Both are positive throughout
    the interval, D > 0 and the gap tends to zero as ν tends to -1.
    """
    nu = _q(nu)
    if not -1 < nu < Fraction(1, 2):
        raise ValueError("Poisson ratio outside (-1, 1/2)")
    # Check the identities coefficient by coefficient before evaluating at ν.
    n0, n1 = 2, -2
    d0, d1 = 1, -2
    slope = n1 * d0 - n0 * d1
    g0, g1 = 3 * n0 - 4 * d0, 3 * n1 - 4 * d1
    if (slope, g0, g1) != (2, 2, 2):
        raise ArithmeticError("invalid derivative or gap polynomial")
    denominator = d0 + d1 * nu
    ratio = (n0 + n1 * nu) / denominator
    derivative = slope / denominator**2
    gap = (g0 + g1 * nu) / (3 * denominator)
    if gap <= 0 or ratio != Fraction(4, 3) + gap:
        raise ArithmeticError("invalid speed bound")
    return {"ratio": ratio, "derivative": derivative, "gap": gap, "gamma2": 1 / ratio}


def _direction(n):
    v = tuple(map(_q, n))
    if len(v) != 3 or not any(v):
        raise ValueError("expected a nonzero direction in three dimensions")
    return v


_VOIGT = ((0, 5, 4), (5, 1, 3), (4, 3, 2))


def christoffel(matrix, n):
    """Contract C_ijkl n_j n_l without normalizing or rounding the direction."""
    c = _symmetric(matrix, 6)
    n = _direction(n)
    return tuple(tuple(
        sum(c[_VOIGT[i][j]][_VOIGT[k][l]] * n[j] * n[l]
            for j in range(3) for l in range(3))
        for k in range(3)) for i in range(3))


def _cross(u, v):
    x, y, z = u
    a, b, c = v
    return (y * c - z * b, z * a - x * c, x * b - y * a)


def _polarizations(n):
    yield "L", n
    for axis in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        t = _cross(n, axis)
        if any(t):
            yield "T", t
            yield "T", _cross(n, t)


def acoustic(matrix, n, rho=1):
    """Check directional positivity and test pure longitudinal/transverse modes.

    The candidate basis covers isotropic materials and the coordinate axes
    of all four families. General anisotropy may yield fewer pure modes.
    Positive definiteness permits repeated eigenvalues.
    """
    rho = _q(rho)
    if rho <= 0:
        raise ValueError("density must be positive")
    n = _direction(n)
    gamma = christoffel(matrix, n)
    witness = ldl(gamma)
    norm2 = _dot(n, n)
    modes = []
    for kind, v in _polarizations(n):
        if any(_dot(v, mode["vector"]) != 0 for mode in modes):
            continue
        gv = _apply(gamma, v)
        value = _dot(v, gv) / _dot(v, v)
        if gv == tuple(value * x for x in v):
            modes.append({"kind": kind, "vector": v, "eigenvalue": value,
                          "speed2": value / (rho * norm2)})
    return {"matrix": gamma, "norm2": norm2, "ldl": witness,
            "positive": witness["positive"], "modes": tuple(modes)}
