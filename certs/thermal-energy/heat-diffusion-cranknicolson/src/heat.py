"""Exact heat equations on cell-centered grids, with row-major states.

A missing Neumann neighbor copies the boundary cell itself. This convention
gives unit cell masses at the ends. Only the explicit integrator wraps around.
All scalar inputs must be integers or fractions.
"""

from fractions import Fraction


def _check(condition, message):
    if not condition:
        raise ValueError(message)


def _rational(value):
    if type(value) is Fraction:
        return value
    if type(value) is int:
        return Fraction(value)
    raise TypeError("expected an integer or Fraction")


def _vector(values):
    if isinstance(values, (str, bytes, bytearray)):
        raise TypeError("expected a sequence of rational values")
    return tuple(_rational(v) for v in values)


def _state(values, n):
    u = _vector(values)
    _check(len(u) == n, "state length disagrees with grid")
    return u


def _parameters(method, width, height, boundary, rx, ry):
    _check(type(width) is int and width > 0, "invalid width")
    _check(type(height) is int and height > 0, "invalid height")
    _check(boundary in ("neumann", "periodic"), "unknown boundary")
    rx, ry = _rational(rx), _rational(ry)
    _check(height > 1 or ry == 0, "a one-dimensional grid requires ry = 0")
    if method == "ftcs":
        _check(rx >= 0 and ry >= 0 and 2 * (rx + ry) <= 1, "invalid FTCS weights")
    else:
        _check(method in ("be", "cn"), "unknown method")
        _check(height == 1 and boundary == "neumann", "implicit solves need a Neumann line")
        _check(rx > 0, "implicit ratio must be positive")
    return rx, ry


def energy(u):
    """Return the exact squared Euclidean norm."""
    return sum((v * v for v in _vector(u)), Fraction(0))


def _explicit(u, width, height, boundary, rx, ry):
    center = 1 - 2 * (rx + ry)
    wrap = boundary == "periodic"
    result = []
    for i, value in enumerate(u):
        y, x = divmod(i, width)
        left = i - 1 if x else (i + width - 1 if wrap else i)
        right = i + 1 if x + 1 < width else (i - width + 1 if wrap else i)
        above = i - width if y else (len(u) - width + x if wrap else i)
        below = i + width if y + 1 < height else (x if wrap else i)
        result.append(center * value + rx * (u[left] + u[right]) + ry * (u[above] + u[below]))
    return tuple(result)


def neumann_matrix(n, t):
    """Return the three diagonals of I + tL and verify its M-matrix criterion."""
    _check(type(n) is int and n > 0, "invalid matrix size")
    t = _rational(t)
    _check(t > 0, "matrix ratio must be positive")
    off = (-t,) * (n - 1)
    diagonal = tuple(1 + t * ((i > 0) + (i + 1 < n)) for i in range(n))
    for left, d, right in zip((0,) + off, diagonal, off + (0,)):
        _check(left <= 0 and right <= 0, "positive off-diagonal")
        _check(d - abs(left) - abs(right) == 1, "incorrect row dominance margin")
    return off, diagonal, off


def thomas(lower, diagonal, upper, rhs):
    """Solve a tridiagonal system over Q without pivoting.

    Both off-diagonals have length n-1. A zero pivot raises ValueError.
    """
    a, b, c, f = map(_vector, (lower, diagonal, upper, rhs))
    n = len(b)
    _check(n > 0 and len(f) == n, "invalid diagonal or right-hand side")
    _check(len(a) == len(c) == n - 1, "invalid off-diagonal lengths")
    pivots, x = list(b), list(f)
    for i in range(n):
        if i:
            multiplier = a[i - 1] / pivots[i - 1]
            pivots[i] -= multiplier * c[i - 1]
            x[i] -= multiplier * x[i - 1]
        _check(pivots[i] != 0, "zero Thomas pivot")
    x[-1] /= pivots[-1]
    for i in range(n - 2, -1, -1):
        x[i] = (x[i] - c[i] * x[i + 1]) / pivots[i]
    for i, value in enumerate(x):
        row = b[i] * value
        if i > 0:
            row += a[i - 1] * x[i - 1]
        if i + 1 < n:
            row += c[i] * x[i + 1]
        _check(row == f[i], "nonzero tridiagonal residual")
    return tuple(x)


def _implicit(method, u, rx):
    t = rx if method == "be" else rx / 2
    matrix = neumann_matrix(len(u), t)
    rhs = u
    if method == "cn":
        left, right = u[:1] + u[:-1], u[1:] + u[-1:]
        rhs = tuple((1 - 2 * t) * a + t * (b + c) for a, b, c in zip(u, left, right))
    return thomas(*matrix, rhs)


def _edge_form(u, width, height, boundary, rx, ry):
    """Accumulate Ku and uᵀKu over positive-direction edges, K = rx Lx + ry Ly."""
    action = [Fraction(0)] * len(u)
    form = Fraction(0)

    def add_edge(i, j, weight):
        nonlocal form
        delta = u[i] - u[j]
        flux = weight * delta
        action[i] += flux
        action[j] -= flux
        form += delta * flux

    # A periodic axis with two cells has two edges between the same pair.
    for y in range(height):
        for x in range(width):
            i = y * width + x
            if x + 1 < width or boundary == "periodic":
                add_edge(i, y * width + (x + 1) % width, rx)
            if y + 1 < height or boundary == "periodic":
                add_edge(i, ((y + 1) % height) * width + x, ry)
    return action, form


def certify_step(method, u, v, width, height, boundary, rx, ry=0):
    """Verify the equation, energy balance, mass and applicable bounds of u → v."""
    rx, ry = _parameters(method, width, height, boundary, rx, ry)
    u, v = _state(u, width * height), _state(v, width * height)
    delta = tuple(b - a for a, b in zip(u, v))
    if method == "cn":
        probe = tuple(a + b for a, b in zip(u, v))
    else:
        probe = u if method == "ftcs" else v
    action, form = _edge_form(probe, width, height, boundary, rx, ry)
    scale = 2 if method == "cn" else 1
    _check(all(scale * d + k == 0 for d, k in zip(delta, action)), "nonzero equation residual")

    if method == "cn":
        loss = form / 2
    elif method == "be":
        loss = 2 * form + energy(delta)
    else:
        loss = 2 * form - energy(delta)
    _check(energy(u) - energy(v) == loss >= 0, "energy balance failed")
    _check(sum(u) == sum(v), "mass balance failed")
    if method != "cn" or rx <= 1:
        _check(min(u) <= min(v) and max(v) <= max(u), "extremum escaped the prior range")


def step(method, u, width, height, boundary, rx, ry=0):
    """Compute and certify one FTCS, backward Euler or Crank–Nicolson update."""
    rx, ry = _parameters(method, width, height, boundary, rx, ry)
    u = _state(u, width * height)
    if method == "ftcs":
        v = _explicit(u, width, height, boundary, rx, ry)
    else:
        v = _implicit(method, u, rx)
    certify_step(method, u, v, width, height, boundary, rx, ry)
    return v


def trajectory(method, u, width, height, boundary, rx, ry=0, *, steps=1):
    """Return the initial state followed by every certified iterate."""
    _check(type(steps) is int and steps >= 0, "invalid step count")
    rx, ry = _parameters(method, width, height, boundary, rx, ry)
    states = [_state(u, width * height)]
    for _ in range(steps):
        states.append(step(method, states[-1], width, height, boundary, rx, ry))
    return tuple(states)


def amplification(method, r, s):
    """Evaluate the modal factor at s = sin²(θ/2), including unstable FTCS."""
    r, s = _rational(r), _rational(s)
    _check(method in ("ftcs", "be", "cn"), "unknown method")
    _check(0 <= s <= 1, "invalid squared sine")
    _check(r >= 0 if method == "ftcs" else r > 0, "invalid ratio")
    z = 4 * r * s
    if method == "ftcs":
        return 1 - z
    if method == "be":
        return 1 / (1 + z)
    g = (2 - z) / (2 + z)
    _check(1 - g * g == 8 * z / (2 + z) ** 2 >= 0, "modal contraction failed")
    return g


def certify_mode(method, r, s):
    """Check an exact real Fourier vector on four periodic cells."""
    g = amplification(method, r, s)
    modes = {0: (1, 1, 1, 1), Fraction(1, 2): (1, 0, -1, 0), 1: (1, -1, 1, -1)}
    _check(s in modes, "expected mode 0, 1/2 or 1")
    u = modes[s]
    v = tuple(g * a for a in u)
    for i in range(4):
        eigen = 2 * u[i] - u[i - 1] - u[(i + 1) % 4]
        _check(eigen == 4 * s * u[i], "mode eigenvalue mismatch")
        image = 2 * v[i] - v[i - 1] - v[(i + 1) % 4]
        if method == "ftcs":
            operator = eigen
        elif method == "be":
            operator = image
        else:
            operator = (eigen + image) / 2
        _check(v[i] - u[i] + r * operator == 0, "modal equation failed")
    if method != "ftcs" or 2 * r <= 1:
        _check(abs(g) <= 1, "unstable mode")
    return g


def cfl_witness():
    """Evolve a nonnegative checkerboard beyond the FTCS stability limit."""
    r = Fraction(3, 5)
    g = certify_mode("ftcs", r, 1)
    _check(g == Fraction(-7, 5), "unexpected unstable factor")
    initial = _vector((1, 0, 1, 0))
    states = [initial]
    for n in range(1, 13):
        v = _explicit(states[-1], 4, 1, "periodic", r, 0)
        _check(all(2 * b - 1 == (2 * a - 1) * g**n for a, b in zip(initial, v)),
               "checkerboard amplitude mismatch")
        _check(min(v) < 0 and max(v) > 1, "missing range violation")
        _check(sum(v) == 2 and energy(v) > energy(states[-1]), "unexpected unstable balance")
        states.append(v)
    return tuple(states)


def cn_witness():
    """An implicit, energy-dissipating step creates a negative center value."""
    states = trajectory("cn", (0, 0, 1, 0, 0), 5, 1, "neumann", 2)
    u, v = states
    _check(v[2] == Fraction(-1, 11) and energy(v) < energy(u), "missing CN obstruction")
    return states


def leak_witness():
    """Replace only the left insulating ghost with zero and measure the loss."""
    u = _vector((4, 0, 0))
    r = Fraction(1, 4)
    good = step("ftcs", u, 3, 1, "neumann", r)
    broken_left = (1 - 2 * r) * u[0] + r * (0 + u[1])
    bad = (broken_left,) + good[1:]
    _check(sum(good) - sum(bad) == r * u[0] > 0, "missing boundary loss")
    return u, bad
