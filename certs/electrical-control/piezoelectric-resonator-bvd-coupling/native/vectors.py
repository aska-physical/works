"""Build an independent, exact admittance oracle in field order from bvd.h."""

from fractions import Fraction as F
from pathlib import Path
from struct import Struct
import sys


def integer(q):
    if q.denominator != 1:
        raise ValueError(f"non-integral scaled result {q}")
    return q.numerator


def sign(q):
    return (q > 0) - (q < 0)


def reciprocal(real, imag):
    power = real**2 + imag**2
    return real / power, -imag / power


def response(scale, omega, x, loss, shunt):
    # Use Cm=1, Lm=x/omega². Solve the original parallel circuit in
    # physical units, then normalise the measured components for transport.
    lm = x / omega**2
    resistance = loss / omega
    reactance = omega * lm - 1 / omega
    if not (resistance or reactance):
        return 0, 0, 0, scale**2, 0
    conductance, motional_b = reciprocal(resistance, reactance)
    susceptance = omega * shunt + motional_b
    y_den = integer((scale * omega)**2 * (resistance**2 + reactance**2))
    if not (conductance or susceptance):
        return 0, 0, y_den, 0, 2
    re_z, im_z = reciprocal(conductance, susceptance)
    z_den = integer(y_den * (conductance**2 + susceptance**2) / omega**2)
    real = integer(re_z * omega * z_den)
    imag = integer(im_z * omega * z_den)
    if (F(real, y_den), F(-imag, y_den)) != (conductance / omega, susceptance / omega):
        raise ValueError("inconsistent admittance")
    return real, imag, y_den, z_den, sign(im_z)


def vector(scale, d, e, k, h, omega=F(1)):
    x = 1 + F(d, scale)
    loss = F(e, scale)
    actual = response(scale, omega, x, loss, k)
    ideal = response(scale, omega, x, F(0), k)
    loaded = 1 + F(1, k + h)
    if not 1 < loaded < 1 + F(1, k):
        raise ValueError("invalid load")
    pull = loaded.numerator, loaded.denominator, sign(x - loaded)
    # M²=Lm Cm/(Rm C0)². Preserve the common scale even at zero loss.
    m_num = integer(x * scale**2)
    m_den = integer((loss * k * scale)**2)
    barrier = m_num, m_den, sign(x / (loss * k)**2 - 4) if loss else 1
    if barrier[-1] <= 0 and actual[-1] == 1:
        raise ValueError("inductive response below the barrier")
    return (scale, d, e, k, h) + actual + ideal[1:] + pull + barrier


def cases():
    # Edge cases come first so that each is exercised in full SIMD blocks.
    for k in (1, 2, 5, 10, 250, 1000, 10000):
        scale = 20000
        p = scale // k
        for d, e in ((0, 0), (p, 0), (p // 2, 0), (p // 2, p // 2),
                     (0, p // 2 - 1), (0, p // 2), (0, p // 2 + 1),
                     (-p + 1, p), (min(2 * p, scale), p)):
            yield vector(scale, d, e, k, k)
    # Same (x,t) on either side of the shunt where Im Z passes through zero.
    for k in (2499, 2500, 2501):
        yield vector(20000, 4, 4, k, 1)
    yield vector(20000, -10000, 10000, 2, 10000)
    yield vector(1, 1, 1, 1, 1)
    # Every (v,b,k) specifies Cm=Lm=1, Rm=b/v, C0=k. Hold the design
    # fixed while sweeping through six rational angular frequencies.
    for v in range(110, 141):
        for b in range(1, 5):
            for k in range(2, 25):
                h = 1 + (v * k + b) % 100
                for u in range(v - 2, v + 4):
                    yield vector(v**2, u**2 - v**2, u * b, k, h, F(u, v))
    for k in range(250, 10001):
        yield vector(20000, 1, 1, k, 10001 - k)


def main(path):
    rows = list(cases())
    record = Struct("<20i")
    with path.open("wb") as dest:
        dest.write(Struct("<I").pack(len(rows)))
        for row in rows:
            dest.write(record.pack(*row))
    print(f"Fraction oracle produced {len(rows)} rows including 2852 six-point sweeps")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
