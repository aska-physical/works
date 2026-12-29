"""Exact longitudinal-mode exclusions and a grounded rectangular grid.

The TEM records use a unit mesh with nx by ny interior nodes in row-major
order. The outer ring belongs to one equipotential conductor.
"""

from fractions import Fraction


def _sine_product(m, n):
    # Laurent expansion of (2i)^2 sin(m pi x/a) sin(n pi y/b).
    # Keep zero terms so the certificate names every cancelled frequency.
    terms = {}
    for s in (-1, 1):
        for t in (-1, 1):
            key = s * m, t * n
            terms[key] = terms.get(key, 0) + s * t
    return dict(kind="tm_axis", m=m, n=n,
                terms=[[p, q, terms[p, q]] for p, q in sorted(terms)])


def _stokes(a, b, omega_mu):
    # H_z = h cos(0) cos(0). After removing the phasor factor i,
    # zero PEC circulation gives (omega mu) a b h = 0.
    flux_factor = a * b * omega_mu
    return dict(kind="te00", m=0, n=0, a=str(a), b=str(b),
                omega_mu=str(omega_mu), flux_factor=str(flux_factor),
                circulation="0", hz=str(Fraction(0) / flux_factor))


def _dirichlet(nx, ny, v0):
    """Solve for denominator(v0) times the interior potential by Bareiss elimination."""
    size = nx * ny
    aug = []
    for i in range(size):
        y, x = divmod(i, nx)
        row = [0] * (size + 1)
        row[i] = 4
        for u, v in ((x + 1, y), (x - 1, y), (x, y + 1), (x, y - 1)):
            if 0 <= u < nx and 0 <= v < ny:
                row[v * nx + u] = -1
            else:
                row[-1] += v0.numerator
        aug.append(row)

    minors = []
    previous = 1
    for k, top in enumerate(aug):
        pivot = top[k]
        for lower in aug[k + 1:]:
            for j in range(k + 1, size + 1):
                num = pivot * lower[j] - lower[k] * top[j]
                lower[j], remainder = divmod(num, previous)
                if remainder:
                    raise ArithmeticError("inexact elimination")
        minors.append(pivot)
        previous = pivot

    values = [Fraction(0)] * size
    for i in reversed(range(size)):
        tail = sum(aug[i][j] * values[j] for j in range(i + 1, size))
        values[i] = Fraction(aug[i][-1] - tail, aug[i][i])
    phi = [[v0] * (nx + 2) for _ in range(ny + 2)]
    for i, value in enumerate(values):
        y, x = divmod(i, nx)
        phi[y + 1][x + 1] = value / v0.denominator

    energy = sum((a - b) ** 2 for lines in (phi, zip(*phi))
                 for line in lines for a, b in zip(line, line[1:]))
    return dict(kind="tem", nx=nx, ny=ny, v0=str(v0), minors=minors,
                phi=[list(map(str, row)) for row in phi], energy=str(energy))


def generate():
    """Emit independent algebraic, integral and discrete obstructions."""
    yield _sine_product(0, 0)
    for k in (*range(1, 17), 2**40 + 39):
        yield _sine_product(k, 0)
        yield _sine_product(0, k)

    for a, b in ((1, 1), (2, 1), (7, 3), (5, 7), (11, 2)):
        for scale in (Fraction(1), Fraction(2, 3), Fraction(5, 11)):
            yield _stokes(a * scale, b * scale, 3 / scale)

    for nx in range(1, 7):
        for ny in range(1, 7):
            yield _dirichlet(nx, ny, Fraction(nx - ny, nx + 2 * ny))
