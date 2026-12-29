"""Emit scalar-sensor failures using explicit rounding after every operation."""

import json
import struct
from fractions import Fraction


def generate(bits, case, p, h, noise):
    prior = [[p, 1], [1, p]]
    # Exact covariance via rank-one subtraction.
    cross = [row[0] * h[0] + row[1] * h[1] for row in prior]
    innovation = noise + h[0] * cross[0] + h[1] * cross[1]
    exact = [v - cross[i] * cross[j] / innovation
             for i, row in enumerate(prior) for j, v in enumerate(row)]

    fmt = struct.Struct(">f" if bits == 32 else ">d")

    def cast(value):
        return fmt.unpack(fmt.pack(float(value)))[0]

    def transpose(matrix):
        return list(zip(*matrix))

    def product(left, right):
        def dot(row, col):
            value = 0.0
            for a, b in zip(row, col):
                value = cast(value + cast(a * b))
            return value

        return [[dot(row, col) for col in transpose(right)] for row in left]

    def combine(left, right, sign=1):
        return [[cast(x + sign * y) for x, y in zip(a, b)]
                for a, b in zip(left, right)]

    stages = {}

    def record(name, matrix):
        stages[name] = [fmt.pack(x).hex() for row in matrix for x in row]
        return matrix

    P = record("P", [list(map(cast, row)) for row in prior])
    H = record("H", [list(map(cast, h))])
    R = record("R", [[cast(noise)]])
    C = record("PHt", product(P, transpose(H)))
    S = record("S", combine(product(H, C), R))
    K = record("K", [[cast(row[0] / S[0][0])] for row in C])
    M = record("M", combine([[1, 0], [0, 1]], product(K, H), -1))
    naive = record("naive", product(M, P))
    first = record("MPMt", product(naive, transpose(M)))
    KR = record("KR", product(K, R))
    second = record("KRKt", product(KR, transpose(K)))
    joseph = record("joseph", combine(first, second))

    def determinant(values):
        a, b, c, d = map(Fraction, values)
        return str(a * d - b * c)

    return {
        "bits": bits, "case": case, "p": p, "h": list(map(str, h)), "r": str(noise),
        "exact": list(map(str, exact)), "stages": stages,
        "det": {"exact": determinant(exact),
                "naive": determinant(naive[0] + naive[1]),
                "joseph": determinant(joseph[0] + joseph[1])},
    }


if __name__ == "__main__":
    for width, diagonal, shift, exponent, dense in (
        (32, 10, 11, 8, (1, 2)),
        (64, 100000, 21, 12, (30, 72)),
    ):
        r = Fraction(1, 10**exponent)
        axis = (1 + Fraction(1, 2**shift), 0)
        for label, scale, sensor in (("asymmetric", diagonal, axis),
                                     ("symmetric", 2, dense)):
            print(json.dumps(generate(width, label, scale, sensor, r),
                             sort_keys=True, separators=(",", ":")))
