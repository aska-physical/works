"""Exact Euler column bounds for the continuum and conforming Hermite meshes.

The load parameter in records is P L² / EI. Polynomial coefficients are in
ascending order. All normalizations of Sturm polynomials preserve their signs.
"""

from fractions import Fraction as Q
from math import factorial, gcd, lcm


ENDS = ("fixed-free", "pinned-pinned", "fixed-pinned", "fixed-fixed")


def _require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def _positive(value):
    if type(value) not in (int, Q) or value <= 0:
        raise ValueError("expected a positive integer or fraction")
    return Q(value)


def element(h, ei=1):
    """Integrate curvature and slope products in the coordinate t=x/h."""
    h, ei = _positive(h), _positive(ei)
    # Coefficients of dN/dt for [w0, theta0, w1, theta1].
    slopes = [[0, -6, 6], [h, -4*h, 3*h], [0, 6, -6], [0, -2*h, 3*h]]
    curvatures = [[b, 2*c] for _, b, c in slopes]

    def gram(basis, scale):
        def entry(u, v):
            return scale * sum(Q(a*b, i+j+1) for i, a in enumerate(u)
                               for j, b in enumerate(v))
        return [[entry(u, v) for v in basis] for u in basis]

    k = gram(curvatures, ei / h**3)
    g = gram(slopes, 1 / h)
    expected = [[36, 3*h, -36, 3*h],
                [3*h, 4*h*h, -3*h, -h*h],
                [-36, -3*h, 36, -3*h],
                [3*h, -h*h, -3*h, 4*h*h]]
    _require([[30*h*x for x in row] for row in g] == expected,
             "geometric stiffness disagrees with the closed form")
    return k, g


def _free(ends, elements):
    if ends not in ENDS or type(elements) is not int or elements < 1:
        raise ValueError("invalid support pair or element count")
    fixed = {0}
    if ends.startswith("fixed"):
        fixed.add(1)
    if ends.endswith("pinned") or ends.endswith("fixed"):
        fixed.add(2*elements)
    if ends.endswith("fixed"):
        fixed.add(2*elements+1)
    free = [i for i in range(2*elements+2) if i not in fixed]
    if not free:
        raise ValueError("no active degrees of freedom")
    return free


def assemble(ends, elements, length=1, ei=1):
    """Return K and unit-load G restricted to unconstrained degrees of freedom."""
    free = _free(ends, elements)
    k, g = element(_positive(length) / elements, ei)

    def scatter(local):
        n = 2*elements+2
        matrix = [[Q(0)] * n for _ in range(n)]
        for offset in range(0, 2*elements, 2):
            for i, row in enumerate(local):
                for j, x in enumerate(row):
                    matrix[offset+i][offset+j] += x
        return [[matrix[i][j] for j in free] for i in free]

    return scatter(k), scatter(g)


def ldl(matrix):
    """Exact unpivoted LDLᵀ. A zero leading pivot is outside this routine."""
    n = len(matrix)
    if not n or any(len(row) != n for row in matrix):
        raise ValueError("expected a nonempty square matrix")
    if any(type(x) not in (int, Q) or x != matrix[j][i]
           for i, row in enumerate(matrix) for j, x in enumerate(row)):
        raise ValueError("expected a symmetric rational matrix")
    lower = [[Q(i == j) for j in range(n)] for i in range(n)]
    pivots = []
    for j in range(n):
        weighted = [pivots[k] * lower[j][k] for k in range(j)]
        for i in range(j, n):
            value = matrix[i][j] - sum(w * lower[i][k] for k, w in enumerate(weighted))
            if i == j:
                _require(value != 0, "zero pivot in unpivoted LDL")
                pivots.append(Q(value))
            else:
                lower[i][j] = value / pivots[j]
    return lower, pivots


def _pencil(k, g, load):
    return [[a-load*b for a, b in zip(kr, gr)] for kr, gr in zip(k, g)]


def _quadratic(matrix, vector):
    return sum(u * sum(a*v for a, v in zip(row, vector))
               for u, row in zip(vector, matrix))


def _det_positive(matrix):
    """Bareiss elimination at a nonpositive load needs no pivot exchanges."""
    previous = 1
    for i in range(len(matrix)-1):
        pivot = matrix[i][i]
        _require(pivot > 0, "nonpositive leading minor at a nonpositive load")
        for j in range(i+1, len(matrix)):
            for k in range(i+1, len(matrix)):
                numerator = pivot * matrix[j][k] - matrix[j][i] * matrix[i][k]
                matrix[j][k], remainder = divmod(numerator, previous)
                _require(remainder == 0, "inexact Bareiss division")
        previous = pivot
    return matrix[-1][-1]


def _primitive(poly):
    scale = lcm(*(x.denominator for x in poly))
    integers = [int(x*scale) for x in poly]
    divisor = gcd(*integers)
    return [x // divisor for x in integers]


def characteristic(k, g):
    """Interpolate det(K − λG) up to a positive factor at 0, −1, ..., −n."""
    n = len(k)
    scale = lcm(*(x.denominator for m in (k, g) for row in m for x in row))
    a, b = ([[int(scale*x) for x in row] for row in m] for m in (k, g))
    differences = [_det_positive(_pencil(a, b, -j)) for j in range(n+1)]
    result, basis = [Q(0)] * (n+1), [1]
    for j in range(n+1):
        coeff = Q((-1)**j * differences[0], factorial(j))
        for i, x in enumerate(basis):
            result[i] += coeff*x
        # Multiply the Newton basis by (λ+j).
        basis = [j*x+y for x, y in zip(basis+[0], [0]+basis)]
        differences = [v-u for u, v in zip(differences, differences[1:])]
    _require(result[-1] != 0, "singular geometric matrix")
    return _primitive(result)


def sturm(poly):
    """Signed Euclidean remainder chain, with content removed at every step."""
    if len(poly) < 2 or not poly[-1]:
        raise ValueError("expected a nonconstant polynomial with nonzero leading term")
    chain = [_primitive(poly), _primitive([i*x for i, x in enumerate(poly) if i])]
    while len(chain[-1]) > 1:
        a, b = chain[-2].copy(), chain[-1]
        while len(a) >= len(b):
            factor = Q(a[-1], b[-1])
            offset = len(a) - len(b)
            for i, coeff in enumerate(b):
                a[offset+i] -= factor * coeff
            while a and a[-1] == 0:
                a.pop()
        if not a:
            break
        chain.append(_primitive([-x for x in a]))
    return chain


def _sign(poly, value):
    # Homogenized Horner evaluation avoids intermediate fraction reductions.
    total, power = poly[-1], 1
    for coeff in reversed(poly[:-1]):
        power *= value.denominator
        total = total * value.numerator + coeff * power
    return (total > 0) - (total < 0)


def variations(chain, value):
    nonzero = [s for poly in chain if (s := _sign(poly, value))]
    return sum(a != b for a, b in zip(nonzero, nonzero[1:]))


def _isolate(poly, limit, scale):
    """Find rational endpoints off all roots bracketing the first positive root."""
    chain = sturm(poly)
    start = variations(chain, 0)
    left, right = 0, scale * limit
    while right-left > 1:
        mid = (left+right) // 2
        if variations(chain, Q(mid, scale)) == start:
            left = mid
        else:
            right = mid
    # Move the upper endpoint one step past a possible exact grid root.
    lo, hi = Q(left, scale), Q(right+1, scale)
    counts = [start, variations(chain, lo), variations(chain, hi)]
    _require(_sign(poly, lo) and _sign(poly, hi)
             and counts == [start, start, start-1], "first root not isolated")
    return lo, hi, counts


def _continuum_root(fixed_pin):
    """Bracket the first root in y=z² by enclosing the characteristic function.

    The two functions are sin(z)/z and (sin(z)−z cos(z))/z³. Taylor terms
    from degree 13 onward decrease for 0 ≤ y ≤ 25. Successive absolute
    ratios are y/((2m+2)(2m+3)) and y/((2m+2)(2m+5)), respectively.
    """
    def coeff(m):
        if fixed_pin:
            return Q((-1)**m * 2*(m+1), factorial(2*m+3))
        return Q((-1)**m, factorial(2*m+1))

    upper = [coeff(m) for m in range(15)]
    lower = _primitive(upper[:-1])
    lo, hi, counts = _isolate(lower, 25, 10**9)
    # The degree-13 lower polynomial is positive from zero through lo
    # by Sturm's theorem. At hi even the degree-14 upper bound is negative.
    _require(0 < lo < hi <= 25 and lower[0] > 0 and _sign(_primitive(upper), hi) < 0,
             "Taylor bounds fail to isolate the first continuum root")
    return {"bounds": [lo, hi], "lower_polynomial": lower, "variations": counts}


def effective_lengths():
    """Separate prescribed length factors from the actual ideal end constraints."""
    pin = _continuum_root(False)
    prop = _continuum_root(True)
    # Fixed-fixed characteristic 2 sin(z/2) [2 sin(z/2) − z cos(z/2)]
    # first vanishes at z=2π, since the second factor vanishes later.
    _require(2*pin["bounds"][1] < prop["bounds"][0],
             "the fixed-pinned load must strictly exceed 2π²")
    actual = {"fixed-free": [y/4 for y in pin["bounds"]],
              "pinned-pinned": pin["bounds"],
              "fixed-pinned": prop["bounds"],
              "fixed-fixed": [4*y for y in pin["bounds"]]}
    factors = [Q(4), Q(1), Q(1, 2), Q(1, 4)]
    ratios = [factors[0] / x for x in factors]
    _require(ratios == [1, 4, 8, 16], "inconsistent nominal Euler ratios")
    return {"kind": "effective_lengths", "ends": list(ENDS),
            "nominal_k_squared": factors, "nominal_ratios": ratios,
            "continuum": actual, "sine": pin, "fixed_pin": prop}


def certificate(ends, elements):
    """Certify the first discrete root and exhibit a direction of negative energy."""
    k, g = assemble(ends, elements)
    for matrix in (k, g):
        _require(min(ldl(matrix)[1]) > 0, "unshifted form must be positive definite")
    poly = characteristic(k, g)
    lo, hi, counts = _isolate(poly, 100, 10**6)
    _, before = ldl(_pencil(k, g, lo))
    lower, after = ldl(_pencil(k, g, hi))
    _require(min(before) > 0 and sum(d < 0 for d in after) == 1,
             "unexpected inertia across the first root")

    # Lᵀv = e_j gives vᵀ(K−hi G)v = D_j, even for an interior negative pivot.
    j = next(i for i, pivot in enumerate(after) if pivot < 0)
    v = [Q(0)] * len(k)
    v[j] = Q(1)
    for i in reversed(range(j)):
        v[i] = -sum(lower[r][i]*v[r] for r in range(i+1, j+1))
    a, b = _quadratic(k, v), _quadratic(g, v)
    _require(b > 0 and a-hi*b == after[j] and lo < a/b < hi,
             "invalid Rayleigh witness")
    return {"kind": "buckling", "ends": ends, "elements": elements,
            "free": _free(ends, elements), "geometric_element": element(Q(1, elements))[1],
            "characteristic": poly, "variations": counts, "loads": [lo, hi],
            "pivots_below": before, "pivots_above": after, "negative_index": j,
            "trial": v, "numerator": a, "denominator": b, "rayleigh": a/b}


def records():
    lengths = effective_lengths()
    yield lengths
    for ends in ENDS:
        previous = None
        for elements in (2, 4, 8):
            row = certificate(ends, elements)
            lo, hi = row["loads"]
            _require(lengths["continuum"][ends][1] < lo,
                     "mesh bound overlaps the continuum enclosure")
            _require(previous is None or hi < previous, "nondecreasing refinement")
            previous = lo
            yield row
