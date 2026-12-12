"""Exact planar bending. Degrees of freedom alternate w and dw/dx.

Each interval uses its left endpoint as origin. Polynomial lists start
with the constant coefficient. M = EI w'' and V = -EI w''' give V' = -q.
"""
from fractions import Fraction as Q


SUPPORTS = ("cantilever", "simply-supported", "fixed-fixed", "propped-cantilever")


def _rational(value):
    if type(value) not in (int, Q):
        raise TypeError("expected int or Fraction")
    return Q(value)


def _check(actual, expected, identity):
    if actual != expected:
        raise ArithmeticError(f"{identity} failed ({actual} != {expected})")


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def _apply(matrix, vector):
    return [_dot(row, vector) for row in matrix]


def _at(poly, x):
    return sum(c * x**i for i, c in enumerate(poly))


def _diff(poly):
    return [i * c for i, c in enumerate(poly) if i]


def _inner(a, b, length):
    """Integral of a b from 0 to length."""
    return sum(c * d * length**(i+j+1) / (i+j+1)
               for i, c in enumerate(a) for j, d in enumerate(b))


def _shapes(h):
    return [[1, 0, -3/h**2, 2/h**3],
            [0, 1, -2/h, 1/h**2],
            [0, 0, 3/h**2, -2/h**3],
            [0, 0, -1/h, 1/h**2]]


def element(length, ei, q=0):
    """Check the tabulated stiffness and uniform load by integrating cubics."""
    h, ei, q = map(_rational, (length, ei, q))
    if h <= 0 or ei <= 0:
        raise ValueError("length and rigidity must be positive")
    rows = [[12, 6*h, -12, 6*h],
            [6*h, 4*h*h, -6*h, 2*h*h],
            [-12, -6*h, 12, -6*h],
            [6*h, 2*h*h, -6*h, 4*h*h]]
    k = [[ei * c / h**3 for c in row] for row in rows]
    f = [q*h/2, q*h*h/12, q*h/2, -q*h*h/12]
    basis = _shapes(h)
    for i, shape in enumerate(basis):
        trace = [_at(p, x) for x in (0, h) for p in (shape, _diff(shape))]
        _check(trace, [int(i == j) for j in range(4)], "Hermite interpolation")
    curvature = [_diff(_diff(p)) for p in basis]
    gram = [[ei * _inner(a, b, h) for b in curvature] for a in curvature]
    _check(k, gram, "curvature stiffness")
    _check(f, [_inner(p, [q], h) for p in basis], "consistent load")
    return k, f


def _assemble(lengths, ei):
    """Unconstrained matrix and generalized forces for q = 1."""
    size = 2 * (1 + len(lengths))
    k = [[Q(0)] * size for _ in range(size)]
    g = [Q(0)] * size
    for e, h in enumerate(lengths):
        local, unit = element(h, ei, 1)
        for i in range(4):
            g[2*e+i] += unit[i]
            for j in range(4):
                k[2*e+i][2*e+j] += local[i][j]
    return k, g


def _inverse(matrix):
    """Gauss-Jordan elimination, including all unit load responses."""
    n = len(matrix)
    eye = [[Q(i == j) for j in range(n)] for i in range(n)]
    rows = [row + unit for row, unit in zip(matrix, eye, strict=True)]
    for i in range(n):
        pivot = next((j for j in range(i, n) if rows[j][i]), None)
        if pivot is None:
            raise ValueError("singular stiffness")
        rows[i], rows[pivot] = rows[pivot], rows[i]
        rows[i] = [x / rows[i][i] for x in rows[i]]
        for j, row in enumerate(rows):
            if i != j and row[i]:
                rows[j] = [a - row[i] * b for a, b in zip(row, rows[i], strict=True)]
    inv = [row[n:] for row in rows]
    for j, col in enumerate(zip(*inv)):
        _check(_apply(matrix, col), eye[j], "unit load response")
    return inv


def _field(h, ei, q, local):
    # The quartic term q x^2 (h-x)^2 / (24 EI) has zero end values and slopes.
    bubble = [0, 0, h*h, -2*h, 1]
    w = [_dot(coefs, local) for coefs in zip(*_shapes(h))] + [0]
    w = [c + q * b / (24*ei) for c, b in zip(w, bubble, strict=True)]
    m = [ei * c for c in _diff(_diff(w))]
    v = [-c for c in _diff(m)]
    _check(_diff(v), [-q], "distributed equilibrium")
    _check([_at(a, x) for x in (0, h) for a in (w, _diff(w))], local, "end traces")
    return {"w": w, "M": m, "V": v}


def solve_beam(nodes, ei, support, point_node, p=0, q=0):
    """Certify the superposed response to a nodal force p and uniform load q."""
    nodes = list(map(_rational, nodes))
    ei, p, q = map(_rational, (ei, p, q))
    lengths = [b - a for a, b in zip(nodes, nodes[1:])]
    if len(nodes) < 2 or any(h <= 0 for h in lengths):
        raise ValueError("expected at least two strictly increasing nodes")
    if type(point_node) is not int or not 0 <= point_node < len(nodes):
        raise ValueError("invalid point node")
    tip = 2 * (len(nodes)-1)
    constraints = {"cantilever": [0, 1], "simply-supported": [0, tip],
                   "fixed-fixed": [0, 1, tip, tip+1], "propped-cantilever": [0, 1, tip]}
    if support not in constraints:
        raise ValueError("unknown support")
    fixed = constraints[support]
    k, g = _assemble(lengths, ei)
    free = [i for i in range(len(k)) if i not in fixed]
    reduced = [[k[i][j] for j in free] for i in free]
    compliance = _inverse(reduced)

    def response(load):
        result = [Q(0)] * len(k)
        values = _apply(compliance, [load[i] for i in free])
        for i, value in zip(free, values, strict=True):
            result[i] = value
        return result

    f = [q * c for c in g]
    f[2*point_node] += p
    u, du_dq = response(f), response(g)
    ku = _apply(k, u)
    reactions = [ku[i] - f[i] if i in fixed else Q(0) for i in range(len(k))]
    residual = [ku[i] - f[i] - reactions[i] for i in range(len(k))]
    _check(residual, [0]*len(k), "global equilibrium")
    _check(sum(reactions[::2]) + p + q*sum(lengths), 0, "force balance")
    torque = _dot(nodes, reactions[::2]) + sum(reactions[1::2])
    _check(torque + p*nodes[point_node] + q*(nodes[-1]**2-nodes[0]**2)/2, 0,
           "moment balance")

    energy = _dot(u, ku) / 2
    _check(energy, _dot(f, u)/2, "nodal energy")
    # Differentiate the quadratic in each load direction using both factors.
    gradient = []
    for j, direction in enumerate(zip(*compliance)):
        deriv = (_dot(direction, [ku[i] for i in free])
                 + _dot([u[i] for i in free], _apply(reduced, direction))) / 2
        _check(deriv, u[free[j]], "Castigliano nodal derivative")
        gradient.append(deriv)

    fields = []
    flux = [Q(0)] * len(k)
    continuum = integral = derivative = Q(0)
    for e, h in enumerate(lengths):
        i = 2*e
        part = _field(h, ei, q, u[i:i+4])
        unit = _field(h, ei, Q(1), du_dq[i:i+4])
        fields.append(part)
        m, v = part["M"], part["V"]
        ends = [-v[0], -m[0], _at(v, h), _at(m, h)]
        for j, value in enumerate(ends):
            flux[i+j] += value
        integral += _inner(part["w"], [1], h)
        continuum += _inner(m, m, h) / (2*ei)
        derivative += _inner(m, unit["M"], h) / ei
    _check(flux, [r + (p if i == 2*point_node else 0) for i, r in enumerate(reactions)],
           "shear and moment jumps")
    _check(continuum, (p*u[2*point_node]+q*integral)/2, "continuum work")
    _check(continuum, energy + q*q*sum(h**5 for h in lengths)/(1440*ei), "bubble energy")
    _check(derivative, integral, "Castigliano uniform derivative")
    return {"kind": "beam", "nodes": nodes, "ei": ei, "support": support,
            "point_node": point_node, "p": p, "q": q, "fixed": fixed, "free": free,
            "f": f, "u": u, "reactions": reactions, "residual": residual, "fields": fields,
            "U_fem": energy, "U_continuum": continuum, "dU_df_free": gradient,
            "dU_dq": derivative, "integral_w": integral}


def _betti(point, uniform):
    forward = _dot(point["f"], uniform["u"])
    reverse = _dot(uniform["f"], point["u"])
    _check(forward, reverse, "Betti reciprocity")
    _check(reverse, uniform["q"] * point["integral_w"], "distributed reciprocal work")
    return {"kind": "betti", "support": point["support"], "nodes": point["nodes"],
            "ei": point["ei"], "point_node": point["point_node"],
            "p": point["p"], "q": uniform["q"], "forward": forward, "reverse": reverse}


def _obstructions():
    nodes = [Q(0), Q(1, 3), Q(1)]
    k, _ = _assemble([Q(1, 3), Q(2, 3)], Q(1))
    for name, fixed, v in [("translation", [], [1, 0]*3),
                           ("rotation", [0], [a for x in nodes for a in (x, 1)])]:
        kv = _apply(k, v)
        _check(any(v) and all(v[i] == 0 for i in fixed), True, "admissible mechanism")
        _check(kv, [0]*len(k), "rigid nullspace")
        yield {"kind": "mechanism", "mode": name, "nodes": nodes, "ei": 1,
               "fixed": fixed, "v": v, "Kv": kv}

    k, _ = element(1, 1)
    forged = [row[2:] for row in k[2:]]
    forged[0][1] += 1
    inverse = _inverse(forged)
    f1, f2 = [1, 0], [0, 1]
    u1, u2 = _apply(inverse, f1), _apply(inverse, f2)
    forward, reverse = _dot(f1, u2), _dot(f2, u1)
    _check(forward != reverse, True, "reciprocity obstruction")
    yield {"kind": "asymmetry", "forged": forged, "f1": f1, "f2": f2, "u1": u1,
           "u2": u2, "forward": forward, "reverse": reverse}


def records():
    """Produce exact witnesses for two meshes, including a signed load case."""
    meshes = [([Q(i, 4) for i in range(5)], Q(1), Q(1), Q(1), 4),
              ([Q(i, 3) for i in (0, 1, 3, 5, 7)], Q(5, 2), Q(-3, 5), Q(11, 7), 2)]
    for nodes, ei, p, q, cantilever_node in meshes:
        for length in sorted({b - a for a, b in zip(nodes, nodes[1:])}):
            k, f = element(length, ei, q)
            yield {"kind": "element", "length": length, "ei": ei, "q": q, "K": k, "f": f}
        for support in SUPPORTS:
            point_node = cantilever_node if support == "cantilever" else 2
            args = (nodes, ei, support, point_node)
            point = solve_beam(*args, p=p)
            uniform = solve_beam(*args, q=q)
            combined = solve_beam(*args, p=p, q=q)
            for name in ("u", "f", "reactions"):
                pairs = zip(point[name], uniform[name], strict=True)
                _check(combined[name], [a+b for a, b in pairs], "superposition")
            yield point
            yield uniform
            yield combined
            yield _betti(point, uniform)
    yield from _obstructions()
