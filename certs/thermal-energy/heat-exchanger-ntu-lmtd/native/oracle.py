"""Deterministic stream of inputs and independent exact reference outputs."""

from array import array
from fractions import Fraction as F
import sys


S = 1 << 16
R = 1 << 10


def states():
    """Parameterise both unbalanced exponentials by the same rational base."""
    ratios = [(a, b) for a in range(1, 16) for b in range(1, a + 1) if a + b <= 16]
    for i in range(8192):
        a, b = ratios[(i // 16) % len(ratios)]
        multiple = 1 + (i * 23) % (256 // a)
        ch, cc = a * multiple, b * multiple
        if (i // (16 * len(ratios))) % 2:
            ch, cc = cc, ch
        power = 1 + (i * 7) % (16 // (a + b))
        base = 1 - F(1, 1 << power)
        x = scaled(base ** (a - b), S) if a != b else S - 1
        e = scaled(base ** (a + b), S)
        ua, rf = 1 + (i * 47) % 4096, (i * 71) % (R + 1)

        # Drive the limiting terminal through zero and the specified allowance.
        parallel, case = i % 2, (i // 2) % 8
        required = 1 + (29 * i) % 128
        gap = [-1, 0, 1, required, required + 1, 200, 20, 5][case]
        step = 1 + (i * 13) % 30
        fall, rise = (cc // multiple) * step, (ch // multiple) * step
        h0 = 500 + gap + (fall + rise if parallel else max(fall, rise))
        h1, c0, c1 = h0 - fall, 500, 500 + rise
        if case == 6:
            c1 += 1  # incompatible duties
        if case == 7:
            h0, h1, c0, c1 = h1, h0, c1, c0  # reversed duty
        yield ch, cc, h0, h1, c0, c1, parallel, required, ua, rf, x, e

    # Extremal values, including both signs of the largest local products.
    yield 256, 256, 2048, 1, 1, 2048, 1, 128, 4096, R, 1, S - 1
    yield 256, 256, 1, 2048, 2048, 1, 0, 1, 1, 0, S - 1, 1
    yield 1, 256, 2048, 1, 1, 1, 0, 128, 4096, 1, S - 1, S - 1
    yield 256, 1, 1, 2048, 1, 2048, 1, 1, 1, R, 1, 1
    yield 1, 1, 300, 300, 280, 280, 0, 20, 1, 0, 1, 1
    yield 2, 1, 400, 350, 280, 380, 0, 20, 2, R, S // 2, S // 8
    yield 2, 1, 400, 350, 280, 380, 1, 20, 2, R, S // 2, S // 8


def scaled(value, denominator):
    exact = value * denominator
    if exact.denominator != 1:
        raise ValueError("inexact scaling")
    return exact.numerator


def expected(ch, cc, h0, h1, c0, c1, parallel, required, ua, rf, x, e):
    lo, hi = sorted((ch, cc))
    ratio = F(lo, hi)
    if ratio == 1:
        ntu = F(ua, lo)
        cf, cf_den = 1 - 1 / (1 + ntu), ua + lo
    else:
        cf = (1 - F(x, S)) / (1 - ratio * F(x, S))
        cf_den = hi * S - lo * x
    pf, pf_den = (1 - F(e, S)) / (1 + ratio), S * (hi + lo)
    fouled = 1 / (F(1, ua) + F(rf, R))
    ua_den = R + rf * ua
    ua_num = scaled(fouled, ua_den)
    ntu_den = scaled(lo / fouled, ua_num)

    qh, qc = ch * (h0 - h1), cc * (c1 - c0)
    left, right = (c0, c1) if parallel else (c1, c0)
    gaps = (h0 - left, h1 - right)
    first = qh * (F(1, left) - F(1, h0))
    last = qh * (F(1, right) - F(1, h1))
    valid = int(qh == qc > 0 and first > 0 and last > 0)
    return (scaled(cf, cf_den), cf_den, scaled(pf, pf_den), pf_den,
            ua_num, ua_den, ntu_den, qh, qc, min(gaps),
            int(all(d >= required for d in gaps)),
            scaled(first, h0 * left), scaled(last, h1 * right), valid)


def main():
    rows = []
    for row in states():
        ch, cc, h0, h1, c0, c1, parallel, required, ua, rf, x, e = row
        if not (1 <= min(ch, cc) <= max(ch, cc) <= 256
                and all(1 <= t <= 2048 for t in (h0, h1, c0, c1))
                and parallel in (0, 1) and 1 <= required <= 128
                and 1 <= ua <= 4096 and 0 <= rf <= R
                and 0 < x < S and 0 < e < S):
            raise ValueError("input outside kernel range")
        rows.append(row + expected(*row))
    # Put extremes inside a full vector and ordinary records in the tail.
    rows = rows[-7:] + rows[:-7]
    if len(set(rows)) != 8199:
        raise ValueError("expected 8199 distinct records")
    for column in zip(*rows, strict=True):
        data = array("i", column)
        if data.itemsize != 4:
            raise RuntimeError("32-bit integer storage required")
        sys.stdout.buffer.write(data.tobytes())


if __name__ == "__main__":
    main()
