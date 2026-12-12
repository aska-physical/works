"""Integer reference by pairwise transfers, plus a binary32 counterexample."""

from fractions import Fraction
from struct import Struct

LIMIT = (1 << 62) - 1


def _faces(width, height, boundary):
    """One orientation per face, including both faces of a periodic pair."""
    for y in range(height):
        for x in range(width):
            i = y * width + x
            if x + 1 < width:
                yield i, i + 1
            elif boundary == "periodic" and width > 1:
                yield i, i - x
            if y + 1 < height:
                yield i, i + width
            elif boundary == "periodic" and height > 1:
                yield i, x


def evolve(grid, width, height, steps, shift, boundary):
    """Return integer ticks after checking mass and range at every step."""
    if any(type(x) is not int for x in (width, height, steps, shift)):
        raise TypeError("dimensions, steps and shift must be integers")
    if width < 1 or height < 1 or steps < 0 or shift not in (2, 3):
        raise ValueError("invalid shape, step count or shift")
    if boundary not in ("neumann", "periodic"):
        raise ValueError("unknown boundary")
    u = tuple(grid)
    if len(u) != width * height:
        raise ValueError("wrong cell count")
    if any(type(value) is not int or abs(value) > LIMIT for value in u):
        raise ValueError("invalid tick count")

    faces = tuple(_faces(width, height, boundary))
    mass = sum(u)
    for _ in range(steps):
        v = list(u)
        for i, j in faces:
            delta = u[j] - u[i]
            magnitude = abs(delta) >> shift
            transfer = magnitude if delta >= 0 else -magnitude
            v[i] += transfer
            v[j] -= transfer
        if sum(v) != mass or min(v) < min(u) or max(v) > max(u):
            raise ArithmeticError("integer mass or range invariant failed")
        u = tuple(v)
    return u


_SINGLE = Struct("<f")


def _round32(value):
    return _SINGLE.unpack(_SINGLE.pack(value))[0]


def drift_witness():
    """Return exact mass errors after 4096 steps on a periodic unit impulse."""
    # At this width all nonzero products stay normal. Each multiplication by
    # 2^-k is exact. Force a separate rounding after each of the two sums.
    u = (1.0,) + (0.0,) * 60
    for _ in range(4096):
        u = tuple(
            _round32(_round32(left * 0.25 + center * 0.5) + right * 0.25)
            for left, center, right in zip(u[-1:] + u[:-1], u, u[1:] + u[:1])
        )
    scale = 1 << 48
    ticks = evolve((scale,) + (0,) * 60, 61, 1, 4096, 2, "periodic")
    return sum(map(Fraction, u)) - 1, Fraction(sum(ticks), scale) - 1
