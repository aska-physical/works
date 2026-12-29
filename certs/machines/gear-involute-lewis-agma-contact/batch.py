"""Independent rational reference for the bounded integer wire format."""

from fractions import Fraction as F
from hashlib import sha256, shake_256
from math import isqrt
from struct import pack


ROWS = 65551
FIELDS = 35
ANGLES = ((5, 12, 13), (152, 345, 377), (36, 77, 85))
SINE, COSINE = F(5, 13), F(12, 13)


def _floor_tip(z):
    # Express tip and base radii in modules before quantising the tangent.
    radius = F(z, 2)
    square = ((radius + 1)**2 - (radius * COSINE)**2) * 1664**2
    return isqrt(square.numerator // square.denominator)


def _rows():
    tips = {z: _floor_tip(z) for z in range(8, 73)}
    for index in range(ROWS):
        # Independent, deterministic draws. Early rows pin the named examples.
        a = shake_256(pack("<I", index)).digest(40)
        p, q, m = 8 + a[0] % 57, 8 + a[1] % 65, 1 + a[2] % 4
        angle, error = a[3] % 3, a[4] % 32
        shift = (a[5]*256 + a[6]) % 339 - 169
        w, b, y, j = (a[7]*256 + a[8]) % 4096 + 1, a[9]%32 + 1, a[10]%31 + 1, a[11]%31 + 1
        k, limit = 16 + a[12]%33, (a[13]*256 + a[14]) % 1024 + 1
        e, h = (a[15]*256 + a[16]) % 640 + 1, (a[17]*256 + a[18]) % 3600 + 1
        form = 3187600 + a[19]%101
        sun, planet, count = 12 + a[20]%32, 10 + a[21]%32, 2 + a[22]%5
        ring = sun + 2*planet
        wc, scale, torque = a[23]-128, a[24]%19 - 9, a[25]%45 - 22
        ws, wr = wc + ring*scale, wc - sun*scale
        ts, tr, tc = sun*torque, ring*torque, -(sun+ring)*torque
        defect = a[26]%12
        ring += defect == 0
        ws += defect == 1
        tr += defect == 2
        if defect == 3:
            ts, tr = ts + 1, tr - 1
        if defect == 4:
            wr = wc

        if index < 4:
            p, q, m, angle, error = 24, 48, 2, index%3, 31
            form = 3187671
            sun, planet, ring, count = 25, 20, 65, 3 + index%2
            ws, wr, wc, ts, tr, tc = 19, 1, 6, 25, 65, -90
            if index == 3:
                q, m, w, b, y, j, k, limit, e, h = 72, 3, 2160, 24, 10, 9, 27, 96, 540, 900
        elif index < 9:
            p, shift = (12, 17, 18, 31, 32)[index-4], 19
        elif index == 9:
            # Exercise the largest contact capacity and fourfold demand.
            p, q, m, w, b, e, h, error = 64, 72, 4, 4096, 32, 640, 3600, 31
        elif 100 <= index < 100 + 57*65*3:
            # All tooth pairs at all three working angles, free of input faults.
            pair, angle = divmod(index-100, 3)
            p, q, error = 8 + pair//65, 8 + pair%65, 31
        elif index % 32 == 0:
            # Exact equality in both stress inequalities for b=m=1.
            p, q, w, b, m, y, limit, e, h = 16, 32, 128, 1, 1, 8, 512, 100, 1200
        elif index % 32 == 1:
            p, shift = 12, 19 + (a[27]%3 - 1)
        elif index % 32 == 2:
            form = 3187671

        s, c, d = ANGLES[angle] if error != 9 else (20, 99, 101)
        expansion = COSINE / F(c, d)
        numerator, denominator = expansion.numerator, expansion.denominator
        yield (p, q, m, m*(p+q) - (error == 0),
               12*m*p - (error == 1), 12*m*q - (error == 2),
               numerator + (error == 3), denominator,
               s + (error == 4), c, d,
               q + (error == 5), -p,
               tips[p] + (error == 6), tips[q] - (error == 7), shift,
               w, b, y, j, k, limit, e, h, form,
               sun, ring, planet, count, ws, wr, wc, ts, tr, tc)


def _edges():
    # Reach both extremes of every field, including combinations with no
    # geometric interpretation. These are still well-defined input words.
    lo = (8, 8, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, -512, 1, 1, -169,
          1, 1, 1, 1, 16, 1, 1, 1, 3187600, 1, 1, 1, 2) + (-4096,)*6
    hi = (64, 72, 4, 544, 3072, 3456, 2000, 2000, 400, 400, 400, 512, -1,
          25000, 28000, 169, 4096, 32, 31, 31, 48, 1024, 640, 3600,
          3187700, 128, 128, 128, 6) + (4096,)*6
    yield lo
    yield hi
    for i in range(8192):
        choices = int.from_bytes(sha256(pack("<I", i)).digest()[:5], "little")
        yield tuple((hi if choices >> j & 1 else lo)[j] for j in range(FIELDS))

    # Every permitted sun/ring sum, with every divisor and all binary32 forms.
    for n in range(2, 7):
        for total in range(2, 257):
            sun = total//2
            yield lo[:24] + (3187600 + total%101, sun, total-sun, 1, n) + (0,)*6
    # All coaxial triples in range, with consistent speeds and torques.
    for sun in range(1, 127):
        for planet in range(1, (128-sun)//2 + 1):
            ring = sun + 2*planet
            for n in range(2, 7):
                yield hi[:25] + (sun, ring, planet, n, ring, -sun, 0, sun, ring, -sun-ring)


def _clearances(geometry):
    # Both endpoints must give the same integer decision at every tooth count.
    tables = []
    for rack in geometry["racks"][:2]:
        lo, hi = map(F, rack["sin_squared"])
        lower = int(lo * 10**6)
        upper = lower + 1
        if not lower <= lo * 10**6 < hi * 10**6 <= upper:
            raise ValueError("inadequate angular precision")
        table = {}
        for z in range(8, 65):
            if lower * z < 2000000 <= upper * z:
                raise ValueError("indeterminate undercut")
            table[z] = z * lo >= 2
        tables.append(table)
    return tables


def _safety(form, loads):
    def nearest(q):
        return loads._decode(loads._encode(q))

    y = F(form, 2**23)
    exact = F(200) / (6612 / (29 * 3 * y))
    section = nearest(87 * y)
    rounded = nearest(200 / nearest(6612 / section))
    return exact > 1, rounded > 1, exact < 1 < rounded


def _separated(sun, planet, count):
    # Squared chord exceeds squared tip diameter, with module divided out.
    a, b = (sun+planet)**2, (planet+2)**2
    if count == 5:
        # sin²(pi/5) = (5 - sqrt(5))/8. Check sign before squaring.
        d = 5*a - 8*b
        return d > 0 and d*d > 5*a*a
    return a * {2: 4, 3: 3, 4: 2, 6: 1}[count] > 4*b


def _check_chords():
    # Certify the small-denominator separator for the entire finite box.
    for sun in range(1, 129):
        for planet in range(1, 129):
            fits = 76*(sun+planet)**2 > 220*(planet+2)**2
            if fits != _separated(sun, planet, 5):
                raise ValueError("five-planet clearance")


def _mask(row, racks, safety, tips, pitch):
    (p, q, m, c2, b1, b2, a, b, os, oc, od, v1, v2, t1, t2, x,
     w, width, y, j, k, limit, e, h, form, sun, ring, planet, count,
     ws, wr, wc, ts, tr, tc) = row
    r1, r2 = F(m*p, 2), F(m*q, 2)
    centre = F(c2, 2)
    tangent = centre == r1+r2
    base = F(b1, 26) == r1*COSINE and F(b2, 26) == r2*COSINE
    s, c = F(os, od), F(oc, od)
    unit = s*s + c*c == 1
    expansion = F(a, b)
    projected = expansion >= 1 and c == COSINE/expansion
    ratio = -F(v1, v2)
    first, second = t1 == tips[p], t2 == tips[q]
    usable = tangent and base and unit and projected and first and second
    overlap = gap = False
    if usable:
        # All lengths here are in modules. Test the two rack flanks
        # separately before interpreting the enclosure for the path.
        span = centre*expansion*s/m
        for z, tip, other in ((p, t1, t2), (q, t2, t1)):
            start = z*SINE/2 - 1/SINE
            working = z*expansion*s/2
            if not (0 < start < span-F(other+1, 1664) and working < F(tip, 1664)):
                usable = False
        lo, hi = F(t1+t2, 1664)-span, F(t1+t2+2, 1664)-span
        overlap = usable and lo / pitch[1] >= 1
        gap = usable and hi / pitch[0] <= 1

    boundary = 1 - p*SINE**2/2
    shift = F(x, 169)
    root = w / (width*m*F(y, 32))
    modified = w*F(k,16) / (width*m*F(j,32))
    u = F(q, p)
    h2 = 60*e * F(w, width*m*p) * (u+1)/u * 2/(2*SINE*COSINE)
    h_limit = 169*h
    coaxial = sun + planet == ring - planet
    phased = F(sun+ring, count).denominator == 1
    willis = wr != wc and F(ws-wc, wr-wc) == -F(ring, sun)
    balanced = ts+tr == -tc
    lossless = ts*ws + tr*wr == -tc*wc
    stage = (coaxial and phased and willis and balanced and lossless and ts != 0
             and _separated(sun, planet, count))
    tests = (
        tangent, base, unit, projected, ratio == F(q, p), ratio == F(b2, b1),
        first, second, usable, overlap, gap, racks[0][p], racks[1][p],
        boundary <= 0, shift >= boundary, shift == boundary,
        root <= limit, modified <= limit, h2 <= h_limit, 4*root <= limit,
        4*h2 <= h_limit, *safety[form], coaxial, phased, willis, balanced,
        lossless, stage, root == limit, h2 == h_limit,
    )
    return sum(1 << bit for bit, passed in enumerate(tests) if passed)


def build(geometry, loads):
    _check_chords()
    racks = _clearances(geometry)
    pi_lo, pi_hi = map(F, geometry["pi"])
    pitch = F(4825, 1664), F(4826, 1664)
    if not pitch[0] < pi_lo*COSINE < pi_hi*COSINE < pitch[1]:
        raise ValueError("base pitch enclosure")
    safety = {f: _safety(f, loads) for f in range(3187600, 3187701)}
    tips = {z: _floor_tip(z) for z in range(8, 73)}
    mixed, data = _pack(_rows(), racks, safety, tips, pitch)
    edges, limits = _pack(_edges(), racks, safety, tips, pitch)
    if mixed["rows"] != ROWS or edges["rows"] != 29629:
        raise ValueError("wrong row count")
    if min(mixed["true_counts"]) <= 0 or max(mixed["true_counts"]) >= ROWS:
        raise ValueError("incomplete batch coverage")
    return {"mixed": mixed, "edges": edges}, data, limits


def _pack(rows, racks, safety, tips, pitch):
    columns = [bytearray() for _ in range(FIELDS)]
    words = bytearray()
    totals = [0]*32
    for row in rows:
        mask = _mask(row, racks, safety, tips, pitch)
        for bit in range(32):
            totals[bit] += (mask >> bit) & 1
        for column, value in zip(columns, row, strict=True):
            column.extend(pack("<i", value))
        words.extend(pack("<I", mask))
    size = len(words)//4
    data = pack("<8sII", b"GEARv001", FIELDS, size) + b"".join(columns) + words
    return {"rows": size, "fields": FIELDS, "true_counts": totals,
            "sha256": sha256(data).hexdigest()}, data
