"""Produce rational witnesses. The verifier does not import these constructions."""

from fractions import Fraction as Q
from itertools import product


def geometry(a, b, m, n, k0):
    cut = (m / a)**2 + (n / b)**2
    return dict(a=str(a), b=str(b), m=m, n=n, k0=str(k0), kc2=str(cut),
                kz2=str(k0**2 - cut))


def forward(a, b, m, n, kc, t, c, eta, h2):
    """Intersect a rational line through (kc,0) with the dispersion hyperbola."""
    k0 = kc * (1 + t*t) / (1 - t*t)
    z = 2 * kc * t / (1 - t*t)
    vp, vg = c * k0 / z, c * z / k0
    te, tm = eta * k0 / z, eta * z / k0
    eps, mu = 1 / (eta * c), eta / c
    flow = {}
    for pol, impedance in (("TE", te), ("TM", tm)):
        if pol == "TM" and not m*n:
            continue
        et2 = impedance**2 * h2
        hz2 = (kc / z)**2 * h2 if pol == "TE" else Q(0)
        ez2 = (kc / z)**2 * et2 if pol == "TM" else Q(0)
        energy = (eps * (et2 + ez2) + mu * (h2 + hz2)) / 4
        flow[pol] = dict(et2=str(et2), hz2=str(hz2), ez2=str(ez2),
                         energy=str(energy), power=str(impedance * h2 / 2))
    return dict(geometry(a, b, m, n, k0), kind="forward",
                c=str(c), eta=str(eta), h2=str(h2),
                kc=str(kc), kz=str(z), vp=str(vp), vg=str(vg),
                zte=str(te), ztm=str(tm), velocity_residual=str(vp*vg - c*c),
                impedance_residual=str(te*tm - eta*eta), flow=flow)


def decay(a, b, m, n, k0, c, eta, h2):
    row = geometry(a, b, m, n, k0)
    alpha2 = -Q(row["kz2"])
    # A pair [r,s] denotes r + s i alpha. No square root is needed.
    te, tm = -eta*k0 / alpha2, eta / k0
    flux = {"TE": ["0", str(te * h2 / 2)]}
    if m*n:
        flux["TM"] = ["0", str(tm * h2 / 2)]
    return dict(row, kind="decay", alpha2=str(alpha2),
                c=str(c), eta=str(eta), h2=str(h2),
                zte=["0", str(te)], ztm=["0", str(tm)], flux=flux)


def dispersion():
    # x, y and length form a transverse triple. The unused dimension
    # on each axis remains positive as the indices and scale vary.
    transverse = [(1, 0, 1), (0, 1, 1), (3, 4, 5), (4, 3, 5),
                  (5, 12, 13), (8, 15, 17), (7, 24, 25)]
    scales = [Q(1), Q(2, 5), Q(7, 3), Q(1, 11)]
    media = [(Q(1), Q(1)), (Q(3), Q(377)), (Q(11, 7), Q(13, 2)), (Q(7), Q(41))]
    slopes = [Q(1, 3), Q(1, 2), Q(2, 3), Q(3, 4), Q(1, 4)]
    for (x, y, length), (j, scale) in product(transverse, enumerate(scales)):
        m, n = (1+j if x else 0), (5-j if y else 0)
        a = m / (scale*x) if x else Q(3+j, 2)
        b = n / (scale*y) if y else Q(2+j, 3)
        kc = length * scale
        c, eta = media[j]
        h2 = Q(2+j, 1+j)
        for t in slopes:
            yield forward(a, b, m, n, kc, t, c, eta, h2)
        yield dict(geometry(a, b, m, n, kc), kind="cutoff")
        for fraction in [Q(1, 7), Q(3, 5), Q(15, 16), Q(1023, 1024)]:
            yield decay(a, b, m, n, kc*fraction, c, eta, h2)
    # Irrational cutoffs are admitted without encoding an approximate kc.
    for m, n in product(range(1, 6), repeat=2):
        yield decay(Q(3, 2), Q(4, 5), m, n, Q(5, 6), Q(3, 2), Q(31, 5), Q(2, 7))


def cones():
    # For a real mode p = u_t, q = c u_z, r = c*pi*kc*u.
    # Each list is a sum of squared linear forms, after dividing by c.
    for speed in (Q(1), Q(3, 2), Q(11), Q(299792458)):
        yield dict(kind="cone", c=str(speed), flux_pq=str(-speed),
                   right=[[1, 1, 0], [0, 0, 1]], left=[[1, -1, 0], [0, 0, 1]])


def rounded(value, bits):
    """Round a nonnegative rational to the nearest even binary significand."""
    if value == 0:
        return Q(0)
    digits, min_exp = {32: (24, -126), 64: (53, -1022)}[bits]
    exp = value.numerator.bit_length() - value.denominator.bit_length()
    if value < Q(2)**exp:
        exp -= 1
    step = Q(2)**(max(min_exp, exp) + 1 - digits)
    whole, remainder = divmod(value, step)
    if 2*remainder > step or (2*remainder == step and whole % 2):
        whole += 1
    return whole*step


def _witness(bits, gap, x, y, kc):
    k0 = kc * (1 + Q(1, 2**gap))
    k = rounded(k0, bits)
    square = rounded(k*k, bits)
    xx = rounded(rounded(x, bits)**2, bits)
    yy = rounded(rounded(y, bits)**2, bits)
    cut = rounded(xx + yy, bits)
    if square < cut:
        cause = "transverse"
    elif square == cut:
        cause = "input" if k == kc else "product"
    else:
        cause = "positive"
    return dict(kind="rounding", bits=bits, gap=gap, kc=str(kc), k0=str(k0),
                x=str(x), y=str(y), exact=str(k0*k0 - kc*kc), stored=str(k),
                square=str(square), cut=str(cut), difference=str(square - cut), cause=cause)


def rounding():
    # Positive controls distinguish input rounding from product rounding.
    for bits, exponent, gap in [(32, 0, 23), (32, 0, 24), (32, 0, 25),
                                (32, -68, 21), (64, 0, 25), (64, 0, 52),
                                (64, 0, 53), (64, 0, 54), (64, -530, 25)]:
        kc = Q(2)**exponent
        yield _witness(bits, gap, kc, Q(0), kc)
    # The rounded transverse sum can overshoot even the rounded free-space square.
    yield _witness(32, 25, Q(247, 265), Q(96, 265), Q(1))
    yield _witness(64, 54, Q(5, 13), Q(12, 13), Q(1))
    scale = Q(1, 7 * 2**537)
    yield _witness(64, 25, 5*scale, 12*scale, 13*scale)
