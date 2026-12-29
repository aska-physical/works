"""Generate the exact, field-major test table independently of native code."""

from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
import json
import struct
import sys

ROWS = 131071
MAX_D = 32767
BITS = 15


def check(test, reason):
    if not test:
        raise ArithmeticError(reason)


def thresholds():
    # Positive Taylor series for e. From 1/21! onwards the ratio is <= 1/22.
    low = term = F(1)
    for i in range(1, 21):
        term /= i
        low += term
    high = low + term * F(22, 21 * 21)
    # Prove that no allowed diameter pair can fall strictly between the
    # neighbours of each cut. Squaring preserves order for the first cut.
    cells = []
    for p, q, r, s, lo, hi, power in (
            (16568, 10049, 17793, 10792, low, high, 2),
            (17793, 10792, 19018, 11535, F(27660953, 2**24), F(27660953, 2**24), 1),
            (32493, 19708, 1225, 743, F(27660955, 2**24), F(27660955, 2**24), 1)):
        check(r*q - p*s == 1 and p+r > MAX_D, "diameter separation")
        check(F(p, q)**power < lo <= hi < F(r, s)**power, "cut enclosure")
        cells.append(dict(left=str(F(p, q)), right=str(F(r, s)), power=power,
                          bounds=[str(lo), str(hi)], least_numerator=p+r))
    return low, high, cells


def parameters(e_upper):
    # Threshold equalities, then the nearest admissible pairs for each
    # entry diameter and a wider sweep in the other coordinates.
    yield (17793, 10792, 128, 8, 32, 0, 384, 32, 0)
    yield (16568, 10049, 128, 8, 4, 128, 384, 0, 123)
    yield (19018, 11535, 128, 8, 128, 64, 384, 32, 20)
    yield (32493, 19708, 128, 32, 64, 0, 1, 128, 32767)
    yield (1225, 743, 255, 1, 1, 255, 1024, 128, 32767)
    yield (3, 2, 1, 1, 1, 0, 1, 0, 0)
    yield (32767, 1, 512, 64, 192, 255, 1024, 128, 32767)
    yield (32767, 32766, 256, 64, 128, 1, 1024, 1, 1)
    yield (4, 3, 64, 1, 8, 64, 384, 32, 5)
    yield (2, 1, 300, 1, 42, 32, 1, 128, 32767)
    yield (16, 13, 140, 11, 51, 30, 32, 32, 8)
    for i in range(11, ROWS):
        d = 2 + ((i-11) // 2) % (MAX_D-1)
        if i < 11 + 2*(MAX_D-1):
            below = isqrt(d*d * e_upper.denominator // e_upper.numerator)
            f = min(d-1, below + ((i-11) % 2))
        else:
            f = 1 + (i * 45943 + 53) % (d-1)
        e = 1 + (i * 211 % 512)
        m = 1 + ((i // 512 + i * 17) % 64)
        a = 1 + ((i * 73 + i // 192) % 192)
        b = (i * 167 + i // 256) % 256
        p = 1 + (i * 509 % 1024)
        c = i * 37 % 129
        length = (i * 15313) % 32768
        yield d, f, e, m, a, b, p, c, length


def answer(row, low, high):
    d, f, e, m, a, b, p, c, length = row
    valid = (0 < f < d <= MAX_D and 1 <= e <= 512 and 1 <= m <= 64 and
             1 <= a <= 192 and 0 <= b <= 255 and 1 <= p <= 1024 and
             0 <= c <= 128 and 0 <= length <= 32767)
    if not valid:
        raise ValueError("out of domain")

    # Compare the area ratio with both rational ends of the e enclosure.
    start, end = d**2, f**2
    broken = start * high.denominator > end * high.numerator
    check(broken or start * low.denominator < end * low.numerator, "uncertain pass")
    scaled = d << 24
    safe = scaled <= 27660953 * f
    unsafe = scaled >= 27660955 * f
    # Prescribed strain experiment, with unit shear coefficient.
    friction, shear = m * e, a**2
    stress = (e + a)*a + friction
    root = isqrt(friction)
    best_floor = e + isqrt(4 * friction)
    # Sachs at B = 1/2 in units of 1/(256 D0). Signed pressure as a word.
    limit = 256*d
    loaded = 3*limit - (768-b)*f
    unloaded = 3*(limit - 256*f)
    pressure = limit - loaded
    # Constant wall shear. Both pressures use the same denominator as above.
    base = p*d
    direct = base + c*(length << 2)
    # Split the slab at an integer station and integrate each segment.
    mid = (d + f) // 2
    intermediate = b*d + (768-b)*(d-mid)
    second = loaded - intermediate
    # With local wall pressure, x = (direct-base)/base in the exponential.
    # Use the least power of two that makes x/N <= 1.
    rise = direct - base
    shift = ((rise-1)//base).bit_length() if rise else 0
    scale = base << shift
    tests = (broken, safe, unsafe, (broken and safe) or (not broken and unsafe),
             friction > shear, friction < shear, stress >= 256*a,
             best_floor >= 256, root**2 == friction, unloaded >= limit,
             pressure <= 0, pressure < limit-unloaded, c*length > 0,
             pressure == 0, stress == 256*a)
    flags = sum(1 << i for i, yes in enumerate(tests) if yes)
    return (int(valid), start, end, start-end, d*f, friction, shear, stress, root,
            unloaded, loaded-unloaded, loaded, pressure % 2**32, base, direct,
            base + 4*c*(length+1), flags, intermediate, second, scale, 2*scale-rise)


def generate(path):
    low, high, cells = thresholds()
    fields = [[] for _ in range(30)]
    for row in parameters(high):
        result = answer(row, low, high)
        for column, value in zip(fields, row + result, strict=True):
            column.append(value)
    digest = sha256()
    binary = struct.Struct(f"<{ROWS}I")
    with open(path, "wb") as stream:
        for column in fields:
            block = binary.pack(*column)
            digest.update(block)
            stream.write(block)
    flags = fields[9 + 16]
    counts = [sum((w >> i) & 1 for w in flags) for i in range(BITS)]
    check(all(0 < x < ROWS for x in counts), "missing decision outcome")
    check(any(w & 6 == 0 for w in flags), "missing rounded equality")
    check(any(w & 48 == 0 for w in flags), "missing stationary point")
    return dict(rows=ROWS, inputs=9, outputs=21, sha256=digest.hexdigest(),
                set_bits_by_index=counts, ratio_cuts=cells)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("expected path to output table")
    print(json.dumps(generate(sys.argv[1]), indent=2, sort_keys=True))
