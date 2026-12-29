"""Reference staggered-grid integrator. Five flat periodic planes, row major."""

from fractions import Fraction


def courant2(a, b, c):
    """Maximum squared Courant number in 2D, with Q8 time coefficients."""
    if any(type(k) is not int for k in (a, b, c)):
        raise TypeError("coefficients must be integers")
    if min(a, c, 3*b + 2*c) <= 0:
        raise ValueError("invalid time scale or material")
    return Fraction(2 * a * (b + 2*c), 256**2)


def _check(planes, limit):
    for plane in planes:
        if min(plane) < -limit or max(plane) > limit:
            raise OverflowError("field outside fixed-point domain")


def rollout(fields, nx, ny, steps, a, b, c):
    """Return a new state. Each spatial difference spans one whole cell."""
    if any(type(k) is not int for k in (nx, ny, steps)):
        raise TypeError("integer dimensions required")
    if min(nx, ny) < 1 or steps < 0 or len(fields) != 5 * nx * ny:
        raise ValueError("invalid grid shape or step count")
    if any(type(x) is not int for x in fields):
        raise TypeError("integer field required")
    if courant2(a, b, c) >= 1:
        raise ValueError("CFL violation")
    k = b + 2*c
    vmax = (2**31 - 1) // (2 * (k + abs(b)))
    smax = (2**31 - 1) // (4 * a)
    n = nx * ny
    vx, vy, xx, yy, xy = (list(fields[i:i+n]) for i in range(0, 5*n, n))
    _check((vx, vy), vmax)
    _check((xx, yy, xy), smax)
    for _ in range(steps):
        for j in range(ny):
            for i in range(nx):
                p = j*nx + i
                left = j*nx + (i-1) % nx
                right = j*nx + (i+1) % nx
                vx[p] += a * (xx[right] - xx[p] + xy[p] - xy[p-nx]) // 256
                vy[p] += a * (xy[p] - xy[left] + yy[(p+nx) % n] - yy[p]) // 256
        _check((vx, vy), vmax)
        for j in range(ny):
            for i in range(nx):
                p = j*nx + i
                dx = vx[p] - vx[j*nx + (i-1) % nx]
                dy = vy[p] - vy[p-nx]
                shear = vx[(p+nx) % n] - vx[p] + vy[j*nx + (i+1) % nx] - vy[p]
                xx[p] += (k * dx + b * dy) // 256
                yy[p] += (k * dy + b * dx) // 256
                xy[p] += c * shear // 256
        _check((xx, yy, xy), smax)
    return vx + vy + xx + yy + xy


def pattern(nx, ny, seed):
    """Reproducible broadband initial data, with values spanning both signs."""
    state = seed
    values = []
    for _ in range(5 * nx * ny):
        state = (1664525 * state + 1013904223) % 2**32
        values.append((state >> 18) - 8192)
    return values
