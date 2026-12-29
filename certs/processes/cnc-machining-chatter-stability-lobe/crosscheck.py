"""Independent integer grid and phase verification, without the generator."""

from functools import lru_cache
from fractions import Fraction as Q
from hashlib import sha256
from math import ceil, floor


def _atan(t):
    """Bound atan(t) for 0 <= t <= 1 by integrating a positive series.

    Factor 1 + t²s² = (1 + t²)(1 - w(1 - s²)), w = t²/(1 + t²).
    Expand the reciprocal and integrate t/(1 + t²s²) over s in [0,1].
    Integration by parts gives successive term ratios w*2j/(2j+1).
    Each is at most half, so twice the first omitted term bounds the tail.
    """
    a, b = t.numerator, t.denominator
    if not 0 <= a <= b:
        raise ValueError("angle outside the reduced interval")
    unit = 1 << 112
    den = a*a + b*b
    initial = unit*a*b
    low, high = initial // den, -(-initial // den)
    lower = upper = 0
    j = 1
    while low:
        lower += low
        upper += high
        p, q = 2*j*a*a, (2*j+1)*den
        low, high = low*p // q, -(-high*p // q)
        j += 1
    return Q(lower, unit), Q(upper + 2*high, unit)


# The tangent addition formula gives atan(1/2) + atan(1/3) = pi/4.
_PI_LO, _PI_HI = (4*(a+b) for a, b in zip(_atan(Q(1, 2)), _atan(Q(1, 3))))


def speed(r, z, n, f, flutes):
    """Enclose rpm independently using the smaller of two complementary angles."""
    if any(type(t) not in (int, Q) for t in (r, z, f)):
        raise ValueError("expected rational parameters")
    if type(n) is not int or n < 0 or type(flutes) is not int or flutes < 1:
        raise ValueError("invalid lobe or flute count")
    if r <= 1 or not 0 <= z < 1 or f <= 0:
        raise ValueError("invalid frequency or damping")
    tangent = Q(2*z*r, r*r-1)
    if tangent == 1:
        low = high = n + Q(3, 4)
    elif tangent < 1:
        a, b = _atan(tangent)
        low, high = n + Q(1, 2) + a/_PI_HI, n + Q(1, 2) + b/_PI_LO
    else:
        a, b = _atan(1/tangent)
        low, high = n + 1 - b/_PI_LO, n + 1 - a/_PI_HI
    scale = Q(60*f*r, flutes)
    return scale/high, scale/low


def _sign(value):
    return 1 if value > 0 else -1 if value < 0 else 0


def _block(u, v):
    # In ticks of 1/8192 mm the floor and crossing equations are integral.
    real, imag = 128**2 - u*u, -2*u*v
    den = real**2 + imag**2
    floor = 4*v*(128+v)
    centres = [floor]
    if real < 0:
        centres.append(den // -real)
    ticks = {0, 1, 4096, 16384, 32768}
    for centre in centres:
        ticks.update(range(centre-1, centre+2))
    for p in sorted(ticks):
        if 0 <= p <= 32768:
            yield u, v, p, real, imag, den, _sign(floor-p), _sign(den+p*real)


def verify_grid(report, grid, speeds):
    """Reconstruct every sample and check the one-based rpm index against it."""
    samples = iter(grid.decode("ascii").splitlines())
    index = iter(speeds.decode("ascii").splitlines())
    if next(index, "") != "u\tv\tlobe\trpm_low\trpm_high\tfirst_line\trows":
        raise ValueError("invalid speed header")
    rows = matched = intervals = 0
    for u in (*range(129, 225), 1, 64, 127, 128):
        for v in range(int(u == 128), 33):
            start = rows + 1
            for expected in _block(u, v):
                rows += 1
                if tuple(map(int, next(samples, "").split())) != expected:
                    raise ValueError(f"wrong sample at line {rows}")
            if u <= 128 or v == 0:
                continue
            count = rows + 1 - start
            n = (u + 3*v) % 5
            lo, hi = speed(Q(u, 128), Q(v, 128), n, 1000, 4)
            scale = 10**6
            left = Q(floor(lo*scale), scale)
            right = Q(ceil(hi*scale), scale)
            fields = (u, v, n, left, right, start, count)
            if next(index, "") != "\t".join(map(str, fields)):
                raise ValueError(f"wrong speed interval for u={u}, v={v}")
            matched += count
            intervals += 1
    if next(samples, None) is not None or next(index, None) is not None:
        raise ValueError("trailing grid or speed rows")
    expected_report = {
        "rows": rows, "matched_rows": matched, "speed_intervals": intervals,
        "grid_sha256": sha256(grid).hexdigest(),
        "speeds_sha256": sha256(speeds).hexdigest(),
    }
    if report != expected_report:
        raise ValueError("grid counts or hashes disagree")


@lru_cache(maxsize=200)
def _chart_roots(z, q):
    """Bisect the two sign changes of P on the chart's fixed depth grid."""
    scale = 10**17
    # Evaluate D - 2qx after clearing the two input denominators.
    a, b = z.numerator, z.denominator
    p, h = q.numerator, q.denominator

    def margin(u):
        x = u*u-scale**2
        return b*b*x*(h*x-2*p*scale**2) + h*(2*a*u*scale)**2

    def bracket(lo, hi, direction):
        if not direction*margin(lo) < 0 < direction*margin(hi):
            raise ValueError("missing chart root")
        while hi-lo > 1:
            mid = (lo+hi)//2
            if direction*margin(mid) < 0:
                lo = mid
            else:
                hi = mid
        return Q(lo, scale), Q(hi, scale)

    mid = 201*scale//200
    return bracket(scale, mid, -1), bracket(mid, 5*scale//4, 1)


def chart_band(z, q, n, f, flutes):
    return tuple((speed(a, z, n, f, flutes)[0], speed(b, z, n, f, flutes)[1])
                 for a, b in _chart_roots(z, q))
