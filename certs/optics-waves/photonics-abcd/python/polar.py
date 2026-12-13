"""Polarization certificates over the Gaussian rationals."""

from core import Q, check


def _z(a=0, b=0):
    return Q(a), Q(b)


def _conj(z):
    return z[0], -z[1]


def _mul(z, w):
    a, b = z
    c, d = w
    return a * c - b * d, a * d + b * c


def _scale(z, r):
    return z[0] * r, z[1] * r


def _sum(terms):
    a = b = Q(0)
    for x, y in terms:
        a += x
        b += y
    return a, b


def _real(z):
    check(z[1] == 0, "expected real value")
    return z[0]


def _dagger(m):
    return tuple(tuple(_conj(z) for z in col) for col in zip(*m))


def _product(m, n):
    return tuple(tuple(_sum(_mul(a, b) for a, b in zip(row, col))
                       for col in zip(*n)) for row in m)


def _flat(m):
    return tuple(z for row in m for z in row)


def _parts(zs):
    return tuple(x for z in zs for x in z)


def _pairs(xs):
    return tuple(zip(xs[::2], xs[1::2]))


def _rows(xs, width):
    return tuple(tuple(xs[i:i + width]) for i in range(0, len(xs), width))


ZERO, ONE, IM, MINUS = _z(), _z(1), _z(0, 1), _z(-1)
ID = ((ONE, ZERO), (ZERO, ONE))
SIGMA = (ID, ((ONE, ZERO), (ZERO, MINUS)),
         ((ZERO, ONE), (ONE, ZERO)), ((ZERO, _conj(IM)), (IM, ZERO)))
LOWER = tuple((i, j) for i in range(4) for j in range(i))


def _mueller(train):
    j = ID
    for element in train:
        j = _product(element, j)
    # Pauli expansion of each image J sigma_b J* via its trace pairing.
    images = [_product(_product(j, s), _dagger(j)) for s in SIGMA]

    def component(s, image):
        matrix = _product(s, image)
        return _real(_sum((matrix[0][0], matrix[1][1]))) / 2

    return tuple(tuple(component(s, image) for image in images) for s in SIGMA)


def _coherency(m):
    def entry(i, j):
        u, v = divmod(i, 2)
        x, y = divmod(j, 2)
        return _sum(_scale(_mul(a[u][x], _conj(b[v][y])), m[r][s] * Q(1, 4))
                    for r, a in enumerate(SIGMA) for s, b in enumerate(SIGMA))

    h = tuple(tuple(entry(i, j) for j in range(4)) for i in range(4))
    check(h == _dagger(h), "non-Hermitian coherency")
    return h


def _factor(h):
    """Eliminate each active Schur column, including singular PSD blocks."""
    residual = [list(row) for row in h]
    lower = [[ZERO] * 4 for _ in range(4)]
    pivots = []
    for k in range(4):
        d = _real(residual[k][k])
        check(d >= 0, "negative Cloude pivot")
        pivots.append(d)
        if not d:
            check(all(residual[i][k] == ZERO for i in range(k + 1, 4)),
                  "zero pivot with nonzero coupling")
            continue
        for i in range(k + 1, 4):
            lower[i][k] = _scale(residual[i][k], Q(1) / d)
        for i in range(k + 1, 4):
            for j in range(k + 1, 4):
                correction = _mul(lower[i][k], _conj(residual[j][k]))
                residual[i][j] = _sum((residual[i][j], _scale(correction, -1)))
    rank = sum(d > 0 for d in pivots)
    return (rank, *pivots, *_parts(lower[i][j] for i, j in LOWER))


def _axis_tests(m):
    for col in (1, 2, 3):
        for sign in (1, -1):
            out = [row[0] + sign * row[col] for row in m]
            check(out[0] >= 0 and out[0] ** 2 >= sum(t * t for t in out[1:]),
                  "Stokes axis leaves the forward cone")


def _negative(h, eigenvalue, vector):
    image = tuple(_sum(_mul(a, b) for a, b in zip(row, vector)) for row in h)
    check(image == tuple(_scale(z, eigenvalue) for z in vector),
          "incorrect Cloude eigenpair")
    rayleigh = _sum(_mul(_conj(a), b) for a, b in zip(vector, image))
    check(_real(rayleigh) < 0, "no negative Cloude direction")


def verify(tag, v):
    check(tag in ("JONES", "POLAR", "REJECT"), "unknown polarization type")
    if tag == "JONES":
        check(v and v[0].denominator == 1 and 1 <= v[0] <= 27, "Jones train length")
        end = 1 + 8 * int(v[0])
        check(len(v) == end + 33, "Jones fields")
        train = [_rows(_pairs(v[i:i + 8]), 2) for i in range(1, end, 8)]
        v = v[end:]
        check(_flat(_mueller(train)) == tuple(v[:16]), "Jones train mismatch")
    check(len(v) == (25 if tag == "REJECT" else 33), "polarization fields")
    m = _rows(v[:16], 4)
    check(m[0][0] > 0, "nonpositive mean intensity")
    _axis_tests(m)
    power = sum(z * z for z in v[:16])
    limit = 4 * m[0][0] ** 2
    check(power <= limit, "Mueller norm exceeds pure limit")
    h = _coherency(m)
    if tag == "REJECT":
        _negative(h, v[16], _pairs(v[17:]))
        return
    rank, *factors = _factor(h)
    check(rank == v[16], "Cloude rank mismatch")
    check(factors == list(v[17:]), "Cloude LDL mismatch")
    if tag == "JONES":
        check(rank == 1 and power == limit, "impure Jones train")
    else:
        check(2 <= rank <= 4 and power < limit, "expected a depolarizer")


def _diagonal(*values):
    return tuple(tuple(Q(v) if i == j else Q(0) for j in range(4))
                 for i, v in enumerate(values))


def records():
    half = _z(Q(1, 2))
    minus_half = _z(Q(-1, 2))
    horiz = ((ONE, ZERO), (ZERO, ZERO))
    vert = ((ZERO, ZERO), (ZERO, ONE))
    plus = ((half, half), (half, half))
    minus = ((half, minus_half), (minus_half, half))
    quarter = ((ONE, ZERO), (ZERO, IM))
    half_wave = SIGMA[1]
    rotation = ((_z(Q(3, 5)), _z(Q(-4, 5))), (_z(Q(4, 5)), _z(Q(3, 5))))
    for train in ((ID,), (horiz,), (vert,), (plus,), (minus,), (quarter,),
                  (half_wave,), (rotation,), (quarter, quarter),
                  (plus, quarter, minus), (rotation, quarter, half_wave, rotation)):
        m = _mueller(train)
        yield ("JONES", len(train), *_parts(z for j in train for z in _flat(j)),
               *_flat(m), *_factor(_coherency(m)))

    # A circular retarder after a partially depolarizing element.
    mixed = tuple(tuple(x * (1 if j == 0 else Q(1, 2)) for j, x in enumerate(row))
                  for row in _mueller((rotation, quarter)))
    third = Q(1, 3)
    eps = Q(1, 10**7)
    for m in (_diagonal(1, 1, 0, 0), _diagonal(1, 0, 1, 0),
              _diagonal(1, third, third, -third), _diagonal(1, 0, 0, 0),
              _diagonal(1, *([1 - eps] * 3)), mixed):
        yield ("POLAR", *_flat(m), *_factor(_coherency(m)))

    # Scaled transposition crosses the PSD boundary at t = 1/3.
    antisymmetric = (ZERO, ONE, MINUS, ZERO)
    for t in (third + eps, Q(3, 4), Q(1)):
        m = _diagonal(1, t, t, -t)
        yield ("REJECT", *_flat(m), (1 - 3 * t) / 4, *_parts(antisymmetric))
    # Transposition followed by a quarter-wave plate has a complex witness.
    swap = ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 0, 1), (0, 0, 1, 0))
    yield ("REJECT", *_flat(swap), Q(-1, 2), *_parts((ZERO, ONE, _conj(IM), ZERO)))
    # This element fails the cone test away from the six coordinate axes.
    over = ((1, 0, 0, 0), (0, Q(3, 4), 1, 0), (0, 0, 0, 0), (0, 0, 0, 0))
    yield ("REJECT", *_flat(over), Q(-1, 16), *_parts((ONE, _z(-2), ZERO, ZERO)))
