"""Check rational optical certificates from raw JSON without importing the producer."""

import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"


class Rejected(ValueError):
    """A certificate has failed an explicit condition."""


def require(condition, reason):
    if not condition:
        raise Rejected(reason)


def rational(value):
    require(type(value) is str, "expected a rational string")
    result = Q(value)
    require(str(result) == value, "noncanonical rational")
    return result


def decode(row, fields):
    require(type(row) is dict and row.keys() == set(fields.split()), "wrong fields")
    values = {}
    for key, v in row.items():
        if key in ("stable", "tir"):
            require(type(v) is int and v in (0, 1), "invalid flag")
            values[key] = v
        elif key in ("matrix", "in1", "in2", "out1", "out2"):
            size = 4 if key == "matrix" else 2
            require(type(v) is list and len(v) == size, "bad vector")
            values[key] = tuple(map(rational, v))
        elif key == "elements":
            require(type(v) is list and 2 <= len(v) <= 12, "invalid train length")
            steps = []
            for step in v:
                require(type(step) is list and len(step) in (2, 3), "bad element")
                kind, *parameters = step
                require(kind in ("P", "K", "L", "R") and
                        len(parameters) == (2 if kind == "R" else 1), "bad opcode")
                steps.append((kind, *map(rational, parameters)))
            values[key] = steps
        else:
            values[key] = rational(v)
    return values


def check_angle(u, s, c):
    require(0 <= u <= 1 and s >= 0 and c >= 0, "angle outside first quadrant")
    require(s*s + c*c == 1 and s == (1+c)*u, "unit circle and half-angle")


def fermat(u, v, n1, n2, x, a, L, b, r1, r2, T, curvature):
    require(min(a, b, n1, n2, r1, r2) > 0 and 0 <= x <= L, "leg signs")
    z = L-x
    require(x*x + a*a == r1*r1 and z*z + b*b == r2*r2, "Pythagorean legs")
    check_angle(u, x/r1, a/r1)
    check_angle(v, z/r2, b/r2)
    require(n1*x/r1 - n2*z/r2 == 0, "signed derivative")
    require((n1*x)**2 * (z*z+b*b) == (n2*z)**2 * (x*x+a*a), "squared derivative")
    require(T == n1*r1 + n2*r2, "optical path")
    require(curvature == n1*a*a/r1**3 + n2*b*b/r2**3 > 0, "strict convexity")
    # The linear terms of the two supporting lines cancel. The positive
    # coefficients below force strict separation for every nonzero displacement.
    for offset, height, length in ((x, a, r1), (z, b, r2)):
        require(length**2-offset**2 == height**2 > 0, "support gap coefficient")
    return "normal" if x == 0 else "oblique"


def snell(u, n1, n2, s1, c1, s2sq, c2sq, tir):
    require(min(n1, n2) > 0, "index sign")
    check_angle(u, s1, c1)
    require(n2*n2*s2sq == (n1*s1)**2 and s2sq+c2sq == 1, "Snell residual")
    require(tir == (s2sq > 1) == (n1*s1 > n2) == (c2sq < 0), "TIR threshold")
    if n1 <= n2:
        require(0 <= s2sq <= s1*s1 <= 1 and not tir, "forbidden TIR")
        return "matched" if n1 == n2 else "increasing"
    return "above" if tir else "critical" if c2sq == 0 else "below"


def brewster(n1, n2, sisq, cisq, stsq, ctsq, rp, rs):
    require(min(n1, n2) > 0 and n1 != n2, "Brewster contrast")
    require(min(sisq, cisq, stsq, ctsq) > 0, "positive direction magnitudes")
    require(sisq+cisq == stsq+ctsq == 1, "unit directions")
    require(sisq*n1**2 == cisq*n2**2 == stsq*n2**2, "tangent and Snell")
    # Products have positive square roots, so equality of squares is sufficient.
    require(sisq*stsq == cisq*ctsq and ctsq == sisq, "Brewster dot product")
    require(cisq*n2**2 == ctsq*n1**2 and rp == 0, "p reflection")
    norm = n1*n1 + n2*n2
    require(rs*norm == n1*n1 - n2*n2 != 0, "s reflection")
    square = all(isqrt(k)**2 == k for k in (norm.numerator, norm.denominator))
    return "rational" if square else "radical"


def wedge(a, b):
    return a[0]*b[1] - a[1]*b[0]


def apply(matrix, ray):
    A, B, C, D = matrix
    y, angle = ray
    return A*y+B*angle, C*y+D*angle


def trace_basis(nin, steps):
    """Trace two basis rays in (height, reduced angle) and check each prefix."""
    require(nin > 0, "initial index")
    n = nin
    first, second = (Q(1), Q(0)), (Q(0), nin)
    for kind, *args in steps:
        target = args[0] if kind == "R" else n
        z = args[-1]
        require(target > 0 and (kind == "P" or z != 0), "optical element domain")

        def advance(y, p):
            if kind == "P":
                return y+z*p/n, p
            if kind == "L":
                return y, p-n*y/z
            if kind == "K":
                return y, p-2*n*y/z
            require(kind == "R", "unknown element")
            return y, p+(n-target)*y/z

        first, second = advance(*first), advance(*second)
        n = target
        require(wedge(first, second) == nin, "prefix wedge")
    return n, (first[0], second[0], first[1]/n, second[1]/n)


def trains(nin, nout, elements, matrix, in1, in2, out1, out2, invariant):
    require((nout, matrix) == trace_basis(nin, elements), "ray transfer")
    A, B, C, D = matrix
    require(nout*(A*D - B*C) == nin, "determinant")
    require((out1, out2) == (apply(matrix, in1), apply(matrix, in2)), "output rays")
    require(nin*wedge(in1, in2) == invariant == nout*wedge(out1, out2) != 0,
            "Lagrange–Helmholtz invariant")
    check_spans(nin, nout, matrix)
    return len(elements)


def check_spans(nin, nout, matrix):
    """Full spans of the image of a filled phase-space rectangle."""
    A, B, C, D = matrix
    width, angle = Q(7, 5), Q(1, 40)
    w = abs(A)*width + abs(B)*angle
    t = abs(C)*width + abs(D)*angle
    require(nout*w*t >= nin*width*angle, "phase-space compression")
    if B == 0 or C == 0:
        require(nout*abs(A*D) == nin, "reciprocal magnifications")
    if nin == nout:
        require(not (w < width and t < angle), "double shrink")


def lenses(f, so, si, m, n, R1, R2, d, power):
    require(so > 0 and f != 0 and si != 0, "finite thin conjugates")
    A, B, _, _ = trace_basis(Q(1), (("P", so), ("L", f), ("P", si)))[1]
    require(B == 0 and 1/so + 1/si == 1/f, "Gaussian imaging")
    require(m == A == -si/so, "transverse magnification")
    require(n > 1 and R1*R2 != 0 and d >= 0, "lens geometry")
    _, thick = trace_basis(Q(1), (("R", n, R1), ("P", d), ("R", Q(1), R2)))
    require(power == -thick[2], "thick lens power from axial slope")
    require(power*n*R1*R2 == (n-1)*(n*(R2-R1) + (n-1)*d), "Gullstrand")
    return "thin" if d == 0 else "virtual" if si < 0 else "real"


def cavities(d, R1, R2, g1, g2, matrix, trace, stable):
    require(d > 0 and R1*R2 != 0, "resonator geometry")
    steps = (("P", d), ("K", R2), ("P", d), ("K", R1))
    require(trace_basis(Q(1), steps)[1] == matrix, "round trip")
    A, B, C, D = matrix
    require(A*D-B*C == 1 and trace == A+D, "cavity determinant or trace")
    require(R1*(1-g1) == R2*(1-g2) == d, "g parameters")
    g = g1*g2
    require(trace == 4*g-2 and stable == (abs(trace) <= 2) == (0 <= g <= 1),
            "closed stability interval")
    if stable:
        if abs(trace) == 2:
            # Repeated root. A nonzero nilpotent part gives linear drift.
            e = trace/2
            N = A-e, B, C, D-e
            for ray in ((1, 0), (0, 1)):
                require(apply(N, apply(N, ray)) == (0, 0), "boundary Jordan form")
            return "lower" if g == 0 else "upper"
        return "interior"

    # For |lambda| the polynomial is z^2 - t*z + 1. Its signs at 0,1,t
    # isolate one root on each side of 1, without approximating a radical.
    t = abs(trace)
    require(t*t-4 > 0 and 2-t < 0 and B == 2*d*g2 != 0, "hyperbolic roots")
    last, height, angle = Q(0), B, D  # M times (0,1)
    for _ in range(11):
        y, angle = apply(matrix, (height, angle))
        require(y == trace*height-last, "Cayley–Hamilton recurrence")
        require(abs(y) >= (t-1)*abs(height) > abs(height), "exponential growth")
        last, height = height, y
    return "negative" if g < 0 else "above"


def intercept(x, y, nx, ny):
    """Reflect (-1,0) about the surface normal, then intersect the forward ray."""
    k = 2*nx/(nx*nx+ny*ny)
    dx, dy = k*nx-1, k*ny
    require(dx*dx+dy*dy == 1 and dy*y < 0, "reflected direction")
    return x - y*dx/dy


def sphere_gap_squared(R, h):
    """Return q in x = R - sqrt(q), including irrational intercepts."""
    require(0 < h < R, "nonaxial spherical hit")
    q = Q(R)**4 / (4*(R*R-h*h))
    require(4*q > R*R, "strictly short of paraxial focus")
    return q


def mirrors(R, h, c, x, delta, f, y, focus):
    require(0 < h < R and 0 < c < 1 and (R*c)**2+h*h == R*R, "sphere")
    require(x == intercept(R*(1-c), h, -R*c, h), "sphere intercept")
    require(x < R and (R-x)**2 == sphere_gap_squared(R, h), "intercept branch")
    require(2*c*(R-x) == R and delta == R/2-x > 0, "longitudinal aberration")
    require(2*c*delta == R*(1-c), "aberration residual")
    require(f > 0 and y != 0, "parabola")
    require(intercept(y*y/(4*f), y, 2*f, -y) == focus == f, "parabolic focus")
    return "negative" if x < 0 else "nonnegative"


def check_concentration(nin, nout, sine, area_ratio):
    """Compare occupied input étendue with the output hemisphere's capacity."""
    require(min(nin, nout, area_ratio) > 0 and 0 < sine <= 1, "acceptance cone")
    require(area_ratio*(nin*sine)**2 <= nout**2, "excess concentration")


def obstructions():
    # An entire filled cone with sin(alpha) = 3/5 has capacity ratio 25/9 in air.
    check_concentration(Q(1), Q(1), Q(3, 5), Q(25, 9))
    require(sphere_gap_squared(Q(2), Q(1)) == Q(4, 3), "irrational focus")
    # A negative-trace cavity with two rational eigenlines.
    steps = (("P", Q(1)), ("K", Q(4, 3)), ("P", Q(1)), ("K", Q(2, 3)))
    _, matrix = trace_basis(Q(1), steps)
    for slope, factor in ((-3, Q(-2)), (0, Q(-1, 2))):
        ray = (Q(1), Q(slope))
        for k in range(1, 13):
            ray = apply(matrix, ray)
            require(ray == (factor**k, slope*factor**k), "cavity eigenline")


def binary32():
    """Replay round-to-nearest, ties-to-even using only rational grid sizes."""
    def rounded(q):
        require(Q(1, 2) <= q < 2, "outside the two witness binades")
        scale = 1 << (24 if q < 1 else 23)
        return Q(round(q*scale), scale)

    s = Q(5720, 5729)
    check_angle(Q(52, 55), s, Q(321, 5729))
    ratio = Q(4456, 4449)
    exact = 1 - (ratio*s)**2
    require(exact == Q(50976641, 649654507399041) > 0, "exact critical margin")
    r, t = rounded(ratio), rounded(s)
    sin2 = rounded(rounded(r*r) * rounded(t*t))
    require(1 - sin2 == -Q(1, 1 << 23), "binary32 radicand")
    print(f"Near critical: exact cos²={exact}  binary32 radicand={1-sin2}")


# Each output field (including every vector component) is corrupted separately.
# Inputs are passed to the verifier unchanged in these tests.
CASES = [
    (fermat, 145, "u v n1 n2 x a L b", "r1 r2 T curvature", {"normal", "oblique"}),
    (snell, 360, "u n1 n2", "s1 c1 s2sq c2sq tir",
     {"below", "critical", "above", "matched", "increasing"}),
    (brewster, 132, "n1 n2", "sisq cisq stsq ctsq rp rs", {"radical", "rational"}),
    (trains, 264, "nin elements in1 in2", "nout matrix out1 out2 invariant",
     set(range(2, 13))),
    (lenses, 180, "f so n R1 R2 d", "si m power", {"thin", "real", "virtual"}),
    (cavities, 256, "d R1 R2", "g1 g2 matrix trace stable",
     {"interior", "lower", "upper", "negative", "above"}),
    (mirrors, 144, "R h f y", "c x delta focus", {"negative", "nonnegative"}),
]


def must_fail(test, *args, **kwargs):
    try:
        test(*args, **kwargs)
    except Rejected:
        return
    raise RuntimeError(f"{test.__name__} accepted a mutation")


def corrupt_outputs(test, values, fields):
    count = 0
    for key in fields.split():
        v = values[key]
        if isinstance(v, tuple):
            changes = [v[:i] + (x+1,) + v[i+1:] for i, x in enumerate(v)]
        else:
            changes = [1-v if type(v) is int else v+1]
        for change in changes:
            must_fail(test, **{**values, key: change})
            count += 1
    return count


def malformed():
    checks = [
        (decode, ({"tir": True}, "tir")),
        (decode, ({"tir": -1}, "tir")),
        (decode, ({"n1": "2/2"}, "n1")),
        (decode, ({"n1": 1}, "n1")),
        (decode, ({"matrix": ["1", "0"]}, "matrix")),
        (decode, ({"n1": "1", "n2": "2"}, "n1")),
        (decode, ({"elements": [["P", "1"], ["R", "2"]]}, "elements")),
        (trace_basis, (Q(1), [("K", Q(0))])),
        (trace_basis, (Q(1), [("R", Q(-1), Q(2))])),
        (check_spans, (Q(1), Q(1), (Q(1, 2), 0, 0, Q(1, 2)))),
        (check_concentration, (Q(1), Q(1), Q(3, 5), Q(3))),
        (sphere_gap_squared, (Q(2), Q(2))),
        # A spurious root of the squared equation: opposite horizontal legs.
        (fermat, tuple(map(Q, (Q(1, 3), Q(-1, 3), 1, 1, 3, 4, 0, 4, 5, 5, 10,
                               Q(32, 125))))),
        (brewster, (Q(1), Q(1), *([Q(1, 2)]*4), Q(0), Q(0))),
        (snell, (Q(1, 3), Q(5), Q(3), Q(3, 5), Q(4, 5), Q(1), Q(0), 1)),
    ]
    for test, args in checks:
        must_fail(test, *args)
    return len(checks)


def verify_file(test, expected, inputs, outputs, required):
    name = test.__name__ + ".jsonl"
    data = (DATA / name).read_bytes()
    lines = data.splitlines()
    require(len(lines) == len(set(lines)) == expected, name + " count or duplicates")
    coverage = Counter()
    mutations = 0
    for i, line in enumerate(lines, 1):
        try:
            obj = json.loads(line)
            canonical = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
            require(line == canonical, "noncanonical JSON or duplicate key")
            values = decode(obj, inputs + " " + outputs)
            coverage[test(**values)] += 1
            mutations += corrupt_outputs(test, values, outputs)
        except (ValueError, TypeError, ArithmeticError, RuntimeError) as error:
            raise Rejected(f"{name} line {i}: {error}") from error
    require(coverage.keys() == required, name + " incomplete coverage")
    print(f"{name:16s} {len(lines):4d} rows  {mutations:4d} mutations  {dict(coverage)}")
    return mutations, f"{hashlib.sha256(data).hexdigest()}  {name}\n"


def main():
    names = {test.__name__ + ".jsonl" for test, *_ in CASES}
    require({p.name for p in DATA.glob("*.jsonl")} == names, "unexpected datasets")
    manifest = []
    mutations = malformed()
    for case in CASES:
        count, entry = verify_file(*case)
        mutations += count
        manifest.append(entry)
    expected = "".join(sorted(manifest, key=lambda line: line.split()[1])).encode()
    require((DATA / "SHA256SUMS").read_bytes() == expected, "manifest mismatch")
    obstructions()
    binary32()
    print(f"PASS  {sum(case[1] for case in CASES)} certificates  "
          f"{mutations} rejected mutations  0 residuals")


if __name__ == "__main__":
    main()
