"""Exact batch oracle. Only the integer wire format is common to C and Python."""

from fractions import Fraction as Q
import hashlib
import json
import struct


COUNT = 131101


def scale(value, denominator):
    num, rem = divmod(value.numerator * denominator, value.denominator)
    if rem:
        raise ValueError("inexact integer export")
    return num


def geometry(r, t):
    x = Q(r, t)
    k = Q(1, 2) - 1/(4*x + 4)
    rho = r + k*t
    outer = (r + t)/rho - 1
    inner = r/rho - 1
    d = 4*(r + t)
    h = scale(rho, d)
    return (scale(k, d), d, scale(rho/8, 8*d), 8*d, scale(outer, h),
            scale(inner, h), h)


def retention(r, t, y):
    s = Q(r, t)*Q(y, 64)
    g = 1 - 3*s + 4*s**3 if s < Q(1, 2) else Q(0)
    d = (64*t)**3
    return scale(g, d), d


def critical(a):
    return 1/(2*Q(a, 64)) - 1


def envelope(b):
    beta = Q(b, 16)
    if beta <= 0:
        return 1/(1 + beta), 16 + b
    # Use the major-to-minor loading relation in stress space.
    alpha = (1 + 2*beta)/(2 + beta)
    ratio = 2*(2 - alpha)*(1 - alpha + alpha**2) / (
        4 - 3*alpha - 3*alpha**2 + 4*alpha**3)
    denominator = scale(2 + beta + beta**2 + 2*beta**3, 16**3)
    return ratio, denominator


def samples():
    # Deliberate equalities and one-step perturbations, including the elastic cut.
    for r in (31, 32, 33):
        for m in (63, 64, 65):
            yield r, 1, 8, 1, 1, 64, m, 0
    yield 1, 16, 1, 63, 16, 1, 1, -15
    yield 64, 16, 16, 32, 16, 255, 512, 16
    yield 1, 1, 16, 16, 1, 128, 256, -8
    yield 1, 1, 1, 16, 1, 128, 128, 16
    # Include each radius/thickness/yield triple, then vary all eight inputs.
    for i in range(COUNT - 13):
        data = hashlib.sha256(struct.pack("<I", i)).digest()
        r, t, y = data[0] % 64, data[1] % 16, data[2] % 16
        if i < 64*16*16:
            r, t, y = i % 64, (i >> 6) % 16, i >> 10
        yield (r+1, t+1, data[3] % 16 + 1, data[4] % 63 + 1, y+1,
               data[5] % 255 + 1, 1 + data[6] + 256*(data[7] & 1),
               data[8] % 32 - 15)


def round_word(value):
    """Nearest even on the binary32 lattice, still in units of 2^-32."""
    step = 1 << (abs(value).bit_length() - 24)
    units, remainder = divmod(value, step)
    if 2*remainder > step or (2*remainder == step and units % 2):
        units += 1
    return units*step


def boundary(i):
    # Include both certified reversals, exact equality, and rounding ties.
    special = ((1610612752, -536870912, 1073741824),
               (1610612801, -536870943, 1073741887),
               (1610612736, -536870912, 1073741824),
               (1610612800, -536870912, 1073741824),
               (1610612928, -536870912, 1073741952))
    if i < len(special):
        return special[i]
    # Offset n from the exact Hill boundary by at most 128 units.
    x = 1610612736 + i % 513 - 256
    y = -536870912 + i // 513 - 128
    return x, y, x + y + (31*i % 257) - 128


def table():
    # Cache repeated rational subproblems, never a native result.
    pairs = [(r, t) for t in range(1, 17) for r in range(1, 65)]
    arcs = {(r, t): geometry(r, t) for r, t in pairs}
    springs = {(r, t, y): retention(r, t, y) for r, t in pairs for y in range(1, 17)}
    radii = {a: critical(a) for a in range(1, 64)}
    limits = {b: envelope(b) for b in range(-15, 17)}
    columns = [bytearray() for _ in range(28)]
    pack = struct.Struct("<i").pack
    for i, inputs in enumerate(samples()):
        r, t, angle, a, y, n, m, b = inputs
        p, d, arc, divisor, outer, inner, h = arcs[r, t]
        minimum = radii[a]
        ratio, den = limits[b]
        limit = n*ratio
        x, minor, hardening = boundary(i)
        rounded = round_word(round_word(x) + round_word(minor))
        inputs += (x, minor, hardening)
        outputs = (p, d, angle*arc, divisor, outer, inner, h, scale(minimum, a),
                   a, *springs[r, t, y], scale(limit, den), den,
                   int(Q(r, t) < minimum), int(m > limit),
                   int(x + minor > hardening), int(rounded > round_word(hardening)))
        for column, value in zip(columns, inputs + outputs, strict=True):
            column.extend(pack(value))
    if len(columns[0]) != 4*COUNT:
        raise ValueError("wrong sample count")
    return struct.pack("<8sI", b"BENDTAB1", COUNT) + b"".join(columns)


if __name__ == "__main__":
    payload = table()
    with open("build/batch.bin", "wb") as stream:
        stream.write(payload)
    print(json.dumps({"bytes": len(payload), "rows": COUNT,
                      "sha256": hashlib.sha256(payload).hexdigest()},
                     sort_keys=True, indent=2))
