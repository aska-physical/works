"""Independent rational oracle for the column-major native test table."""

from fractions import Fraction as Q
from hashlib import sha256
from struct import pack


def single(x):
    """Nearest binary32 value in the table's range, including zero."""
    if not x:
        return Q(0)
    # One unit in the last place is 1/scale. All non-zero results here
    # are normal, with magnitudes below 2**23 and no negative operands.
    scale = 1 << (23 + x.denominator.bit_length() - x.numerator.bit_length())
    if x.numerator * scale < x.denominator << 23:
        scale *= 2
    return Q(round(x * scale), scale)


def mask(row):
    if not admissible(row):
        raise ValueError("row outside the batch domain")
    (R, h0, hn, h1, m, k, L, b, w, Y, V, n0, nn, n1, vd,
     p, s, c, F, f, Z, z, U, u) = row
    d, a, e = h0 - h1, h0 - hn, hn - h1
    mu, C = Q(m, k), Q(1, c)
    v0, vn, v1 = Q(n0, vd), Q(nn, vd), Q(n1, vd)
    pn, force, increase, moment = Q(Y * p, s), Q(F, f), Q(Z, z), Q(U, u)

    cosine = 1 - Q(d, 2 * R)
    tangent2 = 1 / (cosine * cosine) - 1
    cf = single(1 - single(Q(d, 2 * R)))
    cf2 = single(cf * cf)
    mf = single(mu)
    drive = single(single(mf * mf) * cf2)
    resistance = single(1 - cf2)

    H0, H1 = Q(h0 + hn, 2), Q(hn + h1, 2)
    tau = mu * (Y + pn) / 2
    lower = Y * w * L
    gauge = R * C * Y * mu
    q = hn * V
    plastic = Y * q * (a / H0 + e / H1)
    heat = 2 * tau * ((V - q / H0) * (L - b) + (q / H1 - V) * b)
    tests = (
        tangent2 <= mu * mu, d > mu * mu * R, tangent2 == mu * mu,
        drive >= resistance, drive >= resistance and tangent2 > mu * mu,
        L * L == d * (R - Q(d, 4)), b * b == e * (R - Q(e, 4)),
        h0 * v0 == hn * vn, hn * vn == h1 * v1, vn == V,
        v0 < V < v1, (v1 - V) / V == Q(e, h1), (V - v0) / V == Q(a, h0),
        pn > Y,
        H0 * (pn - Y) == -Y * a + 2 * tau * (L - b),
        H1 * (pn - Y) == Y * e + 2 * tau * b,
        force > lower, force == lower * (1 + mu * L / (h0 + h1)),
        force == w * L * (pn + Y) / 2, increase == C * force / (w * d),
        h0 + h1 <= gauge, L * L < R * (1 + increase) * d - Q(d * d, 4),
        moment == tau * (L - 2 * b) / Y,
        2 * V * tau * (L - 2 * b) == plastic + heat,
        moment < mu * force / (w * Y), drive == resistance, h0 + h1 == gauge,
    )
    return sum(int(test) << i for i, test in enumerate(tests))


def admissible(row):
    if len(row) != 24 or any(type(x) is not int for x in row):
        return False
    (R, h0, hn, h1, m, k, L, b, w, Y, V, n0, nn, n1, vd,
     p, s, c, F, f, Z, z, U, u) = row
    d = h0 - h1
    if not (1 <= R <= 4096 and 400 >= h0 > hn > h1 > 0 and d < 2 * R and
            0 <= m <= 32 and 1 <= k <= 32 and 0 < b < L <= 128 and
            1 <= w <= 8 and 1 <= Y <= 32 and 1 <= V <= 64 and
            all(1 <= x <= 1000000 for x in (n0, nn, n1, vd)) and
            1 <= p <= 64 and 1 <= s <= 64 and 1 <= c <= 1024 and
            1 <= F <= 80000 and 1 <= f <= 128 and
            0 <= Z <= 65536 and 1 <= z <= 65536 and
            0 <= U <= 65536 and 1 <= u <= 65536):
        return False
    products = (
        (m * (2 * R - d)) ** 2, k * k * d * (4 * R - d),
        f * w * Y * L * (k * (h0 + h1) + m * L),
        Z * c * w * d * f, z * F, 4 * R * (z + Z) * d, z * (4 * L * L + d * d),
        k * U * f * w * Y, m * F * u, u * m * (p + s) * L, V * vd * hn,
        2 * k * s * U + u * m * (p + s) * b,
    )
    return max(products) < 1 << 31


def sample(i):
    # A fixed byte stream selects geometry, material and claim perturbations.
    t = sha256(pack("<I", i)).digest()
    R = 2 + (t[0] * 256 + t[1]) % 710
    d = 2 + t[2] % min(398, 2 * R - 2)
    e = 1 + t[3] % (d - 1)
    h = 1 + t[4] % (400 - d)
    L = 2 + t[5] % 127
    b = 1 + t[6] % (L - 1)
    m, k = t[7] % 33, 1 + t[8] % 32
    p, s = 1 + t[9] % 64, 1 + t[10] % 64
    w, Y, c = 1 + t[11] % 8, 1 + t[12] % 32, 1 + t[13] * 4
    # Families with exact balances, and neighbours obtained by changing
    # a single pressure or geometric parameter.
    kind = t[14] % 16
    if kind < 4:
        R, d, e, L, b, m, k = 85, 16, 2, 36, 13, 4, 5
        h = (10, 11, 13, 16, 17, 19, 22, 25, 31, 36, 37, 43, 49, 55, 61, 74, 93)[t[4] % 17]
        ratio = Q(5 * h + 67, 5 * h - 47)
        p, s = ratio.numerator, ratio.denominator
        if kind == 3:
            p += 1
    elif kind == 4:
        R, d, e, h, L, b, m, k, p, s = 197, 4, 1, 26, 28, 10, 1, 4, 5, 4
    elif kind == 5:
        scale = 1 + t[3] % 42
        R, d, e, L, b, m, k = 5 * scale, 2 * scale, scale, 3 * scale, scale, 3, 4
        h = 1 + t[4]
    elif kind == 6:
        R, d, h, m, k = 3471, 316, 4, 5, 16
        e = 1 + t[3]
    elif kind == 7:
        m, k, R, d, e, h, c, Y = 3, 4, 5, 2, 1, 2, 5, 8
    elif kind == 8:
        # A rounded tie on the refusal side of the exact bite boundary.
        R, d, e, h, m, k = 373, 122, 1 + t[3] % 121, 1 + t[4], 19, 29

    h0, hn = h + d, h + e
    V = 1 + t[15] % min(64, 999999 // (hn * h0))
    vd = h0 * h
    n0, nn, n1 = V * hn * h, V * vd, V * hn * h0
    fault = t[16] % 8
    if fault == 0:
        n0 += 1
    elif fault == 1:
        nn += 1
    elif fault == 2:
        n1 += 1
    elif fault == 3:
        n0 = nn
    elif fault == 4:
        n1 = nn

    lower = w * Y * L
    force = (Q(lower), Q(lower * (p + s), 2 * s),
             lower * (1 + Q(m * L, k * (h0 + h))), Q(lower + t[17] - 128))[t[18] % 4]
    increase = (force / (c * w * d), Q(0), Q(t[19], 1 + t[20]))[t[21] % 3]
    torque = (Q(m * (p + s) * (L - 2 * b), 2 * k * s),
              Q(m, k) * force / (w * Y), Q(t[22], 1 + t[23]))[t[24] % 3]
    return (R, h0, hn, h, m, k, L, b, w, Y, V, n0, nn, n1, vd, p, s, c,
            force.numerator, force.denominator, increase.numerator, increase.denominator,
            torque.numerator, torque.denominator)


def rows(n):
    if not 0 <= n <= 1 << 20:
        raise ValueError("unsupported row count")
    probes = (
        (197, 30, 27, 26, 1, 4, 28, 10, 1, 4, 1, 117, 130, 135, 130,
         5, 4, 32, 126, 1, 63, 64, 9, 4),
        (85, 33, 19, 17, 4, 5, 36, 13, 1, 1, 1, 323, 561, 627, 561,
         4, 1, 128, 90, 1, 45, 1024, 20, 1),
        (3471, 320, 162, 4, 5, 16, 128, 20, 1, 1, 1, 81, 160, 6480, 160,
         2, 1, 8, 192, 1, 6, 79, 165, 4),
        (5, 4, 3, 2, 3, 4, 3, 1, 1, 8, 1, 3, 4, 6, 4,
         2, 1, 5, 36, 1, 18, 5, 9, 8),
        (4096, 400, 399, 1, 0, 1, 128, 127, 8, 32, 1, 399, 400, 159600, 400,
         1, 1, 1024, 32768, 1, 0, 1, 0, 1),
        # A formal high-friction case meeting both force laws, both
        # circular projections and both slab balances simultaneously.
        (13, 224, 210, 208, 4, 1, 12, 5, 1, 9, 1, 195, 208, 210, 208,
         11, 9, 8, 120, 1, 15, 16, 80, 9),
    )
    for row in probes[:n]:
        if not admissible(row):
            raise ValueError("invalid fixed probe")
        yield row
    left = n - len(probes)
    i = 0
    while left > 0:
        row = sample(i)
        i += 1
        if admissible(row):
            yield row
            left -= 1


def main():
    n = 65549
    columns = [[] for _ in range(25)]
    counts = [0] * 27
    for row in rows(n):
        result = mask(row)
        for i in range(27):
            counts[i] += (result >> i) & 1
        for column, value in zip(columns, row + (result,), strict=True):
            column.append(value)
    if not all(0 < x < n for x in counts):
        raise ValueError(f"one-sided predicate coverage {counts}")
    table = pack("<4sII", b"ROLL", n, 24) + b"".join(pack(f"<{n}I", *x) for x in columns)
    with open("build/table.bin", "wb") as out:
        out.write(table)
    print(f"{n} rows, true counts by bit {counts}")
    print("table sha256", sha256(table).hexdigest())


if __name__ == "__main__":
    main()
