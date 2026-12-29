"""Rational two-sphere kinetics, compact dimensions and sealed-pore balances."""

from fractions import Fraction as Q


# (neck exponent, radius exponent), in increasing order of neck exponent.
LAWS = {
    "viscous": (2, 1),
    "evaporation": (3, 2),
    "lattice": (5, 3),
    "boundary": (6, 4),
    "surface": (7, 4),
}


def positive(*values):
    if any(type(v) not in (int, Q) for v in values):
        raise TypeError("use integers or fractions")
    if min(values) <= 0:
        raise ValueError("expected positive quantities")
    return tuple(map(Q, values))


def exact_root(value, degree):
    """Positive square or cube root. Fail explicitly outside the rational domain."""
    value, = positive(value)
    if type(degree) is not int or degree not in (2, 3):
        raise ValueError("expected degree two or three")

    def root(n):
        low, high = 1, n
        while low <= high:
            mid = (low + high) // 2
            if mid**degree == n:
                return mid
            if mid**degree < n:
                low = mid + 1
            else:
                high = mid - 1
        raise ValueError("root is irrational")

    return Q(root(value.numerator), root(value.denominator))


def neck_time(mechanism, radius, coefficient, y):
    a, k, y = positive(radius, coefficient, y)
    if y >= 1 or mechanism not in LAWS:
        raise ValueError("expected a known mechanism and 0 < x/a < 1")
    n, p = LAWS[mechanism]
    return a**p * y**n / k


def herring(mechanism, a1, a2, k, y):
    a1, a2, k, y = positive(a1, a2, k, y)
    if a2 >= a1:
        raise ValueError("a reduction in particle radius is required")
    t1 = neck_time(mechanism, a1, k, y)
    t2 = neck_time(mechanism, a2, k, y)
    n, p = LAWS[mechanism]
    return dict(mechanism=mechanism, n=n, p=p, a1=a1, a2=a2, K=k, y=y,
                x1=y*a1, x2=y*a2, t1=t1, t2=t2, radius_ratio=a2/a1,
                time_ratio=(a2/a1)**p, acceleration=t1/t2)


def rate(mechanism, radius, coefficient, y):
    """Instantaneous growth of y at a given geometry, in inverse time."""
    t = neck_time(mechanism, radius, coefficient, y)
    n, _ = LAWS[mechanism]
    return Q(y) / (n * t)


def crossover(higher, lower, a, k_high, k_low):
    """Return d and B such that the higher-n mechanism leads iff y**d < B."""
    a, kh, kl = positive(a, k_high, k_low)
    nh, ph = LAWS[higher]
    nl, pl = LAWS[lower]
    if nh <= nl:
        raise ValueError("put the larger neck exponent first")
    return nh - nl, kh * nl * a**pl / (kl * nh * a**ph)


def surface_transfer(mechanism, a, k, y1, y2, gamma):
    """Leading small-neck geometry. Volumes and areas are divided by pi."""
    a, k, y1, y2, gamma = positive(a, k, y1, y2, gamma)
    if mechanism not in ("surface", "evaporation") or not y1 < y2 < 1:
        raise ValueError("increasing neck and a free-surface source required")
    solid = 8 * a**3 / 3

    def state(y):
        x = y * a
        deposited = x**4 / (2*a)
        outside = solid - deposited
        pitch = 2*a
        bulk = 5 * pitch**3 / 8
        b = x**2 / (2*a)
        return dict(y=y, time=neck_time(mechanism, a, k, y), pitch=pitch,
                    deposited=deposited, outside=outside, bulk=bulk,
                    density=(deposited+outside)/bulk, area=x**2, curvature_radius=b,
                    capillary=gamma*(1/b - 1/x))

    start, end = state(y1), state(y2)
    return dict(mechanism=mechanism, a=a, K=k, gamma=gamma, start=start, end=end,
                transferred=end["deposited"]-start["deposited"],
                shrinkage=1-end["pitch"]/start["pitch"],
                load_ratio=end["area"]/start["area"],
                stress_drop=start["capillary"]-end["capillary"])


def dimensions(rho0, rho, green, target, tolerance):
    """Conserved solid mass. Dimensions are measured after binder removal."""
    rho0, rho, green, target = positive(rho0, rho, green, target)
    if type(tolerance) not in (int, Q):
        raise TypeError("use an exact tolerance")
    tol = Q(tolerance)
    if not (rho0 <= rho <= 1 and 0 <= tol < target):
        raise ValueError("inadmissible relative density or tolerance")
    scale = exact_root(rho0/rho, 3)
    length = green * scale
    return dict(rho0=rho0, rho=rho, green=green, target=target, tolerance=tol,
                length=length, shrinkage=1-scale, tool_factor=1/scale,
                rho_min=max(rho0, rho0*(green/(target+tol))**3),
                rho_max=min(Q(1), rho0*(green/(target-tol))**3),
                within=abs(length-target) <= tol)


def warp():
    """An illustrative unit bridge with unequal contraction and midspan sag."""
    sx, sy, sz = Q(8, 9), Q(9, 10), Q(16, 25)
    h, rho0 = Q(1, 25), Q(1, 2)
    volume = sx * sy * sz
    bottom = [-h*x*(1-x) for x in (0, Q(1, 4), Q(1, 2), Q(3, 4), 1)]
    return dict(stretches=[sx, sy, sz], h=h, bottom=bottom,
                midspan_sag=-bottom[2], volume=volume,
                rho0=rho0, rho=rho0/volume, axial_cubes=[s**3 for s in (sx, sy, sz)],
                isotropic_scale=exact_root(volume, 3))


def pressure_margin(r, r0, p0, gamma):
    """Positive means the capillary pressure exceeds the gas pressure."""
    r, r0, p0, gamma = positive(r, r0, p0, gamma)
    return 2*gamma/r - p0*(r0/r)**3


def closed_pore(r0, p0, gamma, rho0):
    """Identical pores, constant solid volume, zero applied pressure."""
    r0, p0, gamma, rho0 = positive(r0, p0, gamma, rho0)
    if rho0 >= 1:
        raise ValueError("a closed pore requires nonzero porosity")
    square = p0 * r0**3 / (2*gamma)
    eq = exact_root(square, 2)
    density = rho0 / (rho0 + (1-rho0)*(eq/r0)**3)
    return dict(r0=r0, p0=p0, gamma=gamma, rho0=rho0, equilibrium_squared=square,
                equilibrium=eq, pressure=2*gamma/eq, density_at_balance=density,
                ceiling=max(rho0, density), initial=pressure_margin(r0, r0, p0, gamma),
                below=pressure_margin(eq/2, r0, p0, gamma),
                at=pressure_margin(eq, r0, p0, gamma),
                above=pressure_margin(2*eq, r0, p0, gamma))
