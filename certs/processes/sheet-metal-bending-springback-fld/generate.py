"""Produce a small, human-readable set of exact sheet forming certificates."""

from fractions import Fraction as Q
import json
import struct


def row(**values):
    return {k: str(v) if isinstance(v, Q) else v for k, v in values.items()}


def neutral(x):
    return (2*x + 1) / (4*x + 4)


def bend(radius, thickness, angle):
    x = radius / thickness
    k = neutral(x)
    arc_radius = radius + k*thickness
    return row(radius=radius, thickness=thickness, angle=angle, k=k,
               inward=(Q(1, 2) - k)*thickness, allowance=angle*arc_radius,
               outer=(1 - k)*thickness/arc_radius, inner=-k*thickness/arc_radius)


def fracture(grade, reduction, x):
    minimum = 1 / (2*reduction) - 1
    threshold = reduction / (1 - reduction)
    outer = (1 - neutral(x)) / (x + neutral(x))
    return row(grade=grade, reduction=reduction, x=x, minimum=minimum,
               threshold=threshold, outer=outer, obstruction=x < minimum,
               excess=outer - threshold)


def recover(radius, thickness, yield_ratio, angle):
    s = radius*yield_ratio/thickness
    retained = 4*s**3 - 3*s + 1 if s < Q(1, 2) else Q(0)
    return row(radius=radius, thickness=thickness, yield_ratio=yield_ratio,
               angle=angle, s=s, retained=retained, lost=1 - retained,
               final_angle=angle*retained, elastic=s >= Q(1, 2),
               final_radius=radius/retained if retained else None,
               for_target_angle=angle/retained if retained else None)


def limits(n, b):
    hill = n / (1 + b)
    swift = 2*n*(1 + b + b*b) / ((1 + b)*(2 - b + 2*b*b))
    major = hill if b <= 0 else swift
    return row(n=n, beta=b, hill=hill, swift=swift, major=major, minor=b*major,
               swift_minus_hill_major=swift - hill,
               swift_minus_hill_minor=b*(swift - hill))


def rounded(value):
    # These dyadics fit exactly in the intermediate binary64 representation.
    data = struct.pack('>f', value)
    return Q(struct.unpack('>f', data)[0]), data.hex()


def rounding(major, minor, n):
    x, y, z = map(rounded, (major, minor, n))
    total, bits = rounded(x[0] + y[0])
    return row(major=major, minor=minor, n=n, margin=major + minor - n,
               split=major + minor > n, binary32=[x[1], y[1], z[1], bits],
               rounded_margin=total - z[0], rounded_split=total > z[0])


def document():
    h = Q(1, 2)
    d = h**32
    return {
        "bends": [bend(Q(r), Q(t), Q(a, 8)) for r, t, a in
                  [(1, 16, 1), (1, 2, 12), (3, 2, 9), (4, 2, 8), (10**9, 1, 16)]],
        "fracture": [fracture(g, a, Q(1)) for g, a in [
            ("6061-T6", Q(1, 8)), ("1100-O", Q(2, 5)),
            ("DP980", Q(1, 6)), ("DQSK", Q(3, 8))]]
        + [fracture("boundary", Q(1, 4), Q(1)),
           fracture("above-bound", Q(9, 32), Q(1))],
        "springback": [recover(Q(r), Q(2), Q(y, 256), Q(3, 2))
                       for r, y in [(2, 1), (2, 2), (64, 2), (127, 2),
                                    (128, 2), (129, 2), (256, 2)]],
        "limits": [limits(Q(1, 5), Q(i, 4)) for i in range(-3, 5)],
        "rounding": [rounding(Q(3, 8) + h**28, -h**3, h**2),
                     rounding(Q(3, 8) + h**26 + d, -h**3 - h**27 + d,
                              h**2 + h**26 - d)],
        # Coefficients in increasing powers of S or beta, with n factored out.
        "polynomials": {
            "retained": [1, -3, 0, 4],
            "lost_derivative": [3, 0, -12],
            "swift_numerator": [2, 2, 2],
            "swift_denominator": [2, 1, 1, 2],
            "major_gap_numerator": [0, 3],
            "minor_gap_numerator": [0, 0, 3],
            "swift_above_plane_numerator": [0, 1, 1, -2],
        },
    }


if __name__ == "__main__":
    print(json.dumps(document(), sort_keys=True, indent=2, allow_nan=False))
