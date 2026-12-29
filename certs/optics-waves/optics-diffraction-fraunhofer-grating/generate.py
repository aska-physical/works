"""Deterministic witnesses. The verifiers do not import this module."""

import json
import sys
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import ceil, comb, floor, gcd, isqrt
from pathlib import Path


def evaluate(poly, x):
    y = 0
    for coefficient in reversed(poly):
        y = y * x + coefficient
    return y


def multiply(a, b):
    result = [0] * (len(a) + len(b) - 1)
    for i, u in enumerate(a):
        for j, v in enumerate(b):
            result[i + j] += u * v
    return result


def divide(dividend, monic):
    remainder = dividend.copy()
    quotient = [0] * (len(dividend) - len(monic) + 1)
    for i in reversed(range(len(quotient))):
        q = remainder[i + len(monic) - 1]
        quotient[i] = q
        for j, coeff in enumerate(monic):
            remainder[i + j] -= q * coeff
    if any(remainder):
        raise ArithmeticError("nonzero polynomial remainder")
    return quotient


@lru_cache(None)
def cyclotomic(order):
    f = [-1] + [0] * (order - 1) + [1]
    for d in range(1, order):
        if order % d == 0:
            f = divide(f, cyclotomic(d))
    return f


def cosine_polynomial(order):
    # Fold z^(-h) Phi_order(z) in z + z^(-1) = 2x.
    f = cyclotomic(order)
    h = len(f) // 2
    out = [f[h]] + [0] * h
    previous, current = [2], [0, 2]
    for i in range(1, h + 1):
        for j, coeff in enumerate(current):
            out[j] += coeff * f[h + i]
        nxt = [0] + [2 * c for c in current]
        for j, coeff in enumerate(previous):
            nxt[j] -= coeff
        previous, current = current, nxt
    content = gcd(*out)
    return [a // content for a in out]


def kernels():
    grid = sorted({Q(j, k) for k in range(1, 13) for j in range(-k, k + 1)})
    for n in range(2, 25):
        u = [0] * n
        for j in range((n + 1) // 2):
            power = n - 1 - 2 * j
            u[power] = (-1)**j * comb(n - 1 - j, j) * 2**power
        intensity = multiply(u, u)
        yield dict(n=n, u=u, intensity=intensity, secondary=n - 2,
                   dark=[cosine_polynomial(2*n // gcd(2*n, p)) for p in range(1, n)],
                   dft=[n*n] + [0] * (n - 1),
                   samples=[[str(x), str(evaluate(u, x)), str(evaluate(intensity, x))]
                            for x in grid])


def gratings():
    # Include the two sides of a cutoff less than 2^-64 apart in d/lambda.
    pairs = [(250, 500), (450, 500), (500, 500), (1600, 400),
             (Q(3500, 3), Q(1200, 7)), (3600, 300),
             (1 - Q(1, 2**70), 1), (1 + Q(1, 2**70), 1)]
    for (period, wavelength), ratio, incidence in product(
            pairs, (2, 3, Q(5, 2), Q(7, 3), Q(6, 5)),
            (-1, Q(-2, 5), Q(-1, 3), 0, Q(1, 3), Q(2, 5), 1)):
        d, lam, s = map(Q, (period, wavelength, incidence))
        a = d / ratio
        lo, hi = ceil(-d * (1+s) / lam), floor(d * (1-s) / lam)
        orders = []
        for m in range(lo - 2, hi + 3):
            sine = s + m * lam / d
            phase = m * a / d
            lost = m != 0 and phase.denominator == 1
            # Bound the combined principal-order intensity divided by N^2.
            gap = abs(phase - round(phase))
            lower = (gap / (2*phase))**2 if phase else Q(1)
            orders.append(dict(m=m, sine=str(sine), kz2_over_k2=str(1 - sine**2),
                               alpha_over_pi=str(phase), missing=lost,
                               sinc2_bounds=[str(lower), "0" if lost else "1"]))
        yield dict(d=str(d), a=str(a), wavelength=str(lam), incident=str(s),
                   lo=lo, hi=hi, count=hi - lo + 1, orders=orders)


def irrational():
    # r = (d/a)^2. Enclose |alpha/pi| strictly between consecutive integers.
    for r, m in product((Q(2), Q(3), Q(5, 2), Q(17, 13)), range(-24, 25)):
        if m:
            phase2 = m*m / r
            yield dict(ratio_squared=str(r), m=m, phase_squared=str(phase2),
                       lower=isqrt(floor(phase2)))


def rayleigh():
    for n, m, lam in product(range(2, 25), (-7, -2, -1, 1, 2, 7), (Q(400), Q(1375, 3))):
        d, s = Q(10000), Q(1, 4)
        power = abs(m) * n
        delta, fsr = lam / power, lam / abs(m)
        trials = []
        for j in (-3, -2, -1, 1, 2, 3):
            other = lam + j * delta / 2
            trials.append(dict(wavelength=str(other), sine=str(s + m * other / d),
                               position={1: "inside", 2: "null", 3: "outside"}[abs(j)]))
        yield dict(n=n, m=m, wavelength=str(lam), d=str(d), incident=str(s),
                   power=power, delta=str(delta), fsr=str(fsr),
                   edge_sine=str(s + m * (lam + fsr) / d), trials=trials)


def overlaps():
    pairs = [(400, 800), (400, 400), (400, 600),
             (Q(1500, 7), Q(1000, 7)), (400, 800 + Q(1, 2**65))]
    for (l1, l2), i, j, s in product(pairs, range(-3, 4), range(-3, 4), (Q(0), Q(-1, 3))):
        d = Q(4800)
        yield dict(d=str(d), incident=str(s), m1=i, m2=j, lambda1=str(l1), lambda2=str(l2),
                   sine1=str(s + i*l1/d), sine2=str(s + j*l2/d), same=i*l1 == j*l2)


def direction(t):
    return 2*t / (1+t*t), (1-t*t) / (1+t*t)


def blaze():
    for sign, denom, j in product((-1, 1), (3, 5), range(1, 5)):
        d, m = Q(2500, 3), sign * j
        tilt = Q(sign, denom)
        x, z = direction(tilt)
        for t in (-tilt, Q(-sign, 8), Q(0)):
            u, w = direction(t)
            v = -w
            dot = u*x + v*z
            ox, oz = u - 2*dot*x, v - 2*dot*z
            yield dict(d=str(d), m=m, facet=[str(x), str(z)], incoming=[str(u), str(v)],
                       outgoing=[str(ox), str(oz)], wavelength=str(d*(ox-u)/m),
                       littrow=t == -tilt)


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent / "data"
    folder.mkdir(exist_ok=True, parents=True)
    for name, generate in (("kernel", kernels), ("grating", gratings),
                           ("irrational", irrational), ("rayleigh", rayleigh),
                           ("overlap", overlaps), ("blaze", blaze)):
        with (folder / (name + ".jsonl")).open("w", encoding="ascii", newline="\n") as out:
            for row in generate():
                print(json.dumps(row, sort_keys=True, separators=(",", ":")), file=out)
