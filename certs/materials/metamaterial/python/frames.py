"""Rational bar frameworks, periodic Guest motion and Kagome winding."""
from fractions import Fraction as F
from itertools import chain, combinations, product
from typing import NamedTuple


class Cell(NamedTuple):
    metric: tuple                  # diagonal in the chosen coordinate chart
    points: tuple
    lattice: tuple
    edges: tuple                   # (source, target, *cell_shift)
    pins: tuple = ()               # fixed scalar displacement indices


def cases():
    for index in range(1, 12):
        yield 'frame', (index,)


def fixture(index):
    square = ((0, 0), (1, 0), (1, 1), (0, 1))
    cycle = ((0, 1), (1, 2), (2, 3), (3, 0))
    if index in (1, 2, 3):
        braces = ((0, 2), (1, 3))[:index - 1]
        return Cell((1, 1), square, (), cycle + braces, (0, 1, 3))
    if index == 4:
        opposite = tuple((i, j, *(a - b for a, b in zip(square[i], square[j])))
                         for i, j in cycle)
        return Cell((1, 1), square, ((2, 0), (0, 2)),
                    tuple((*bar, 0, 0) for bar in cycle) + opposite)
    if index in (5, 6, 10, 11):
        bars = ((0, 1, 0, 0), (0, 2, 0, 0), (1, 2, 0, 0),
                (0, 1, -1, 0), (0, 2, 0, -1), (1, 2, 1, -1))
        if index in (5, 6):
            c, s = (1, 0) if index == 5 else (F(11, 13), F(4, 13))
            points = ((0, 0), (2*c, 2*s), (c - 3*s, c + s))
            lattice = ((4*c, 0), (2*c, 2*c))
        else:
            sign = -1 if index == 10 else 1
            points = ((0, 0), (8, sign), (4, 4 - sign))
            lattice = ((16, 0), (8, 8))
        return Cell((1, 3), points, lattice, bars)
    if index == 7:
        return Cell((1, 1), ((0, 0), (0, 2)),
                    ((F(3, 5), F(-6, 5)), (F(-3, 5), F(-6, 5))),
                    ((0, 1, 0, 0), (0, 1, 1, 0), (0, 1, 0, 1)))
    if index == 8:
        vertices = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1))
        return Cell((1, 1, 1), vertices, (), tuple(combinations(range(4), 2)),
                    (0, 1, 2, 4, 5, 8))
    if index == 9:
        points = ((0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 1, 0))
        bars = []
        for i, j in combinations(range(4), 2):
            options = [(0,) if a == b else (0, a - b)
                       for a, b in zip(points[i], points[j])]
            bars.extend((i, j, *shift) for shift in product(*options))
        return Cell((1, 1, 1), points, ((2, 0, 0), (0, 2, 0), (0, 0, 2)),
                    tuple(bars))
    raise ValueError("unknown frame")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def compatibility(cell):
    """Return fixed-lattice C, and the extra column for isotropic cell strain."""
    d = len(cell.metric)
    rows, dilation = [], []
    for i, j, *shift in cell.edges:
        t = [dot(shift, [a[k] for a in cell.lattice]) for k in range(d)]
        covector = [g * (cell.points[j][k] + t[k] - cell.points[i][k])
                    for k, g in enumerate(cell.metric)]
        if not any(covector):
            raise ValueError("zero-length bar")
        row = [0] * (d * len(cell.points))
        for k, value in enumerate(covector):
            row[d*i+k] -= value
            row[d*j+k] += value
        rows.append([F(x) for n, x in enumerate(row) if n not in cell.pins])
        dilation.append(dot(covector, t))
    return rows, dilation


def kernel(rows):
    """Gauss–Jordan reduction, free columns ordered by increasing index."""
    a = [list(map(F, row)) for row in rows]
    m, n = len(a), len(a[0])
    pivots = []
    for col in range(n):
        r = len(pivots)
        p = next((i for i in range(r, m) if a[i][col]), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        a[r] = [x / a[r][col] for x in a[r]]
        for i in range(m):
            if i != r and a[i][col]:
                a[i] = [x - a[i][col]*y for x, y in zip(a[i], a[r])]
        pivots.append(col)

    basis = []
    for free in sorted(set(range(n)).difference(pivots)):
        v = [0] * n
        v[free] = 1
        for i, col in enumerate(pivots):
            v[col] = -a[i][free]
        if any(dot(row, v) for row in rows):
            raise ValueError("kernel residual")
        basis.append(v)
    return len(pivots), basis


def guest(index, rows, dilation):
    c, s = (1, 0) if index == 5 else (F(11, 13), F(4, 13))
    strain = F(-3*s, c)
    tangent = [0, 0, -6*s, 2*c, -3*(c+s), c-3*s]
    if any(dot(row, tangent) + strain*x for row, x in zip(rows, dilation)):
        raise ValueError("Guest strain residual")
    if any(sum(row[k]**2 + row[k+1]**2 / 3 for k in (0, 2, 4)) != 8
           for row in rows):
        raise ValueError("Kagome bar length changed")
    # Each straight filament carries equal force density on its two bars.
    filaments = sum(all(x + y == 0 for x, y in zip(rows[i], rows[i+3]))
                    for i in range(3))
    rank, _ = kernel([row + [x] for row, x in zip(rows, dilation)])
    if filaments != (3 if index == 5 else 0) or rank != 4:
        raise ValueError("Kagome filament or Guest rank")
    return [filaments, rank, strain, *tangent]


def bloch_coefficients(cell, rows):
    """Expand z2 det C(z1,z2) by sparse signed permutations."""
    terms = {}

    def visit(cols, x, y, value):
        r = len(cols)
        if r == 6:
            terms[x, y] = terms.get((x, y), 0) + value
            return
        _, end, a, b = cell.edges[r]
        for j, factor in enumerate(rows[r]):
            if factor and j not in cols:
                dx, dy = (a, b) if j // 2 == end else (0, 0)
                sign = (-1)**sum(k > j for k in cols)
                visit((*cols, j), x + dx, y + dy, value * factor * sign)

    visit((), 0, 1, 1)
    powers = ((0, 0), (1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1))
    if terms.keys() - set(powers):
        raise ValueError("unexpected Laurent support")
    return [terms.get(p, 0) for p in powers]


def polarization(index, cell, rows):
    coeff = bloch_coefficients(cell, rows)
    _, b, c, d, e, f, g = coeff
    h = f - g
    if sum(coeff) or b - c != -h or d - e != h:
        raise ValueError("translation sum rules")
    x, y, z = b + c, d + e, f + g
    if index == 5:
        if x or y or z or not h:
            raise ValueError("regular Kagome determinant")
        return coeff
    if not h or not (x+y)*(x+z)*(y+z):
        raise ValueError("Bloch determinant may vanish away from the origin")

    # Real-axis intercepts have opposite signs iff the ellipse encloses zero.
    def winding(left, right, sine):
        return 0 if left*right > 0 else (1 if right*sine > 0 else -1)

    n1 = winding(-2*(x+y), -2*(y+z), -2*h)
    n2 = winding(-2*(x+y), -2*(x+z), 2*h)
    if (n1, n2) != (0, {6: 0, 10: -1, 11: 1}[index]):
        raise ValueError("Kagome polarization")
    return [*coeff, n1, n2]


def check(tag, args):
    if (tag != 'frame' or len(args) != 1 or type(args[0]) not in (int, F)
            or args[0] not in range(1, 12)):
        raise ValueError("invalid frame identifier")
    index = int(args[0])
    cell = fixture(index)
    rows, dilation = compatibility(cell)
    rank, modes = kernel(rows)
    dual_rank, stresses = kernel(list(zip(*rows)))
    n0, ns = len(modes), len(stresses)
    d, v, p, e, pins = map(len, cell)
    dof = d*v - pins
    if (rank != dual_rank or rank + n0 != dof or rank + ns != e
            or n0 - ns != dof - e):
        raise ValueError("Maxwell–Calladine index")
    if index in (5, 6) and (ns, n0) != ((3, 3) if index == 5 else (2, 2)):
        raise ValueError("Kagome stress transition")
    flatten = chain.from_iterable
    result = [d, v, p, e, pins, *cell.metric, *flatten(cell.points),
              *flatten(cell.lattice), *cell.pins, *flatten(cell.edges),
              rank, n0, ns, n0 - ns, *flatten(modes), *flatten(stresses)]
    if index in (5, 6):
        result.extend(guest(index, rows, dilation))
    if index in (5, 6, 10, 11):
        result.extend(polarization(index, cell, rows))
    return result
