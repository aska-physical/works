"""Independent exact oracle. No imports from the producers, even for fixtures."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import comb, factorial, gcd
from pathlib import Path
import sys


class Rejected(ValueError):
    """A certificate or proof obligation failed."""


def require(condition, reason):
    if not condition:
        raise Rejected(reason)


AXES = range(3)
ID = [[int(i == j) for j in AXES] for i in AXES]


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True))


def transpose(a):
    return list(map(list, zip(*a, strict=True)))


def mv(a, v):
    return [dot(row, v) for row in a]


def mul(a, b):
    columns = transpose(b)
    return [[dot(row, column) for column in columns] for row in a]


def scale(k, a):
    return [[k * x for x in row] for row in a]


def strings(a):
    return [list(map(str, row)) for row in a]


def eliminate(a):
    """Return signed determinant and inverse by pivoted Gauss-Jordan."""
    work = [list(map(Q, row + unit)) for row, unit in zip(a, ID, strict=True)]
    det = Q(1)
    for j in AXES:
        p = next((i for i in range(j, 3) if work[i][j]), None)
        require(p is not None, "singular basis")
        if p != j:
            work[p], work[j] = work[j], work[p]
            det = -det
        pivot = work[j][j]
        det *= pivot
        work[j] = [x / pivot for x in work[j]]
        for i in AXES:
            if i != j:
                c = work[i][j]
                work[i] = [x - c * y for x, y in zip(work[i], work[j])]
    inverse = [row[3:] for row in work]
    require(mul(a, inverse) == mul(inverse, a) == ID, "inverse")
    return det, inverse


NAMES = ("sc", "bcc", "fcc", "diamond", "tetragonal", "bct",
         "orthorhombic", "rhombohedral", "monoclinic")


def bases():
    half, tall = Q(1, 2), Q(3, 2)
    bcc = [[half - x for x in row] for row in ID]
    fcc = [[half * (1 - x) for x in row] for row in ID]
    tetr = [[1, 0, 0], [0, 1, 0], [0, 0, tall]]
    ortho = [[1, 0, 0], [0, tall, 0], [0, 0, 2]]
    rhomb = [[Q(4 * x + 1, 5) for x in row] for row in ID]
    mono = [[1, 0, Q(1, 3)], *ortho[1:]]
    return dict(zip(NAMES, (ID, bcc, fcc, fcc, tetr, mul(tetr, bcc),
                            ortho, rhomb, mono), strict=True))


def lattices():
    cells = bases()
    for name, a in cells.items():
        volume, inverse = eliminate(a)
        b = transpose(inverse)
        dual_volume, back = eliminate(b)
        gram = mul(inverse, b)
        require(volume * dual_volume == 1 and transpose(back) == a, "bidual")
        # Coefficients of n_i h_j certify Laue integrality for all n,h.
        require(mul(transpose(a), b) == ID, "Laue coefficients")
        if name in ("bcc", "fcc"):
            other = "fcc" if name == "bcc" else "bcc"
            require(b == scale(2, cells[other]), "conventional dual edge")
            require(abs(dual_volume) == (2 if name == "bcc" else 4), "dual volume")
        motif = [["0"] * 3]
        if name == "diamond":
            motif.append(["1/4"] * 3)
        n = [-2, 3, 5]
        h = [3, -1, 2]
        phase = dot(mv(a, n), mv(b, h))
        require(phase == dot(n, h), "integer phase")
        for v in product(range(-2, 3), repeat=3):
            g = mv(b, v)
            q = dot(v, mv(gram, v))
            require(q == dot(g, g) and (q > 0) == any(v), "spacing")
        yield dict(name=name, A=strings(a), B=strings(b), gram=strings(gram),
                   volume=str(abs(volume)), dual_volume=str(abs(dual_volume)),
                   motif=motif, n=n, h=h, phase=int(phase),
                   d_inv2=str(dot(h, mv(gram, h))))


def shells():
    # In units a/2, radius^2 <= 12 implies every coordinate lies in [-3,3].
    for name, counts, scaled in (("sc", [6, 12, 8], 16),
                                 ("bcc", [8, 6, 12], 27),
                                 ("fcc", [12, 6, 24], 32)):
        histogram = Counter()
        det, inv = eliminate(bases()[name])
        for v in product(range(-3, 4), repeat=3):
            parity = [x % 2 for x in v]
            member = {"sc": sum(parity) == 0, "bcc": len(set(parity)) == 1,
                      "fcc": sum(parity) % 2 == 0}[name]
            require(member == all(x % 2 == 0 for x in mv(inv, v)), "centering")
            if member and 0 < dot(v, v) <= 12:
                histogram[Q(dot(v, v), 4)] += 1
        r2 = sorted(histogram)[:3]
        require([histogram[r] for r in r2] == counts, "shell multiplicity")
        packing = r2[0] ** 3 / (36 * det ** 2)
        require(576 * packing == scaled, "squared packing")
        yield dict(name=name, counts=counts, r2=list(map(str, r2)),
                   eta2_over_pi2=str(packing))

    # PACKING.md. Degree at most two in each variable, so this grid
    # certifies the factorization by polynomial interpolation.
    for b, x in product((1, 2, 3), (Q(0), Q(1, 4), Q(1, 2))):
        lower = 4 * b * (b - x*x) - b * (1 + b - 2*x)
        require(lower == 2 + (b - 1)*(3*b + 2) + 2*b*x*(1 - 2*x), "bound")
    require(Q(3, 4) * Q(2, 3) == Q(1, 2), "HCP volume per site squared")


CRYSTALS = ("sc", "bcc", "fcc", "diamond", "nacl", "cscl", "zincblende")


def rule(name, v):
    """Complex amplitudes per species and coefficients of a², ab, b²."""
    h, k, l = v
    s = sum(v)
    sign = (-1 if s % 2 else 1)
    centered = 4 if h % 2 == k % 2 == l % 2 else 0
    shift = ([4, 0], [0, 4], [-4, 0], [0, -4])[s % 4] if centered else [0, 0]
    zero = [0, 0]
    if name == "bcc":
        return [1 + sign, 0], zero, [4 if sign == 1 else 0, 0, 0]
    if name == "sc":
        return [1, 0], zero, [1, 0, 0]
    if name == "diamond":
        power = 0 if not centered else 32 if h % 2 else 64 if s % 4 == 0 else 0
        return [centered + shift[0], shift[1]], zero, [power, 0, 0]
    if name == "fcc":
        return [centered, 0], zero, [centered**2, 0, 0]
    if name in ("nacl", "cscl"):
        f = 1 if name == "cscl" else centered
        return [f, 0], [sign * f, 0], [f*f, 2 * sign * f*f, f*f]
    require(name == "zincblende", "structure")
    return [centered, 0], shift, [centered**2, 2 * centered * shift[0], centered**2]


def structures():
    # The glide (x+1/4, y+1/4, 1/4-z) permutes the diamond sites.
    face = {p for p in product((0, 2), repeat=3) if sum(p) % 4 == 0}
    diamond = face | {tuple(c + 1 for c in p) for p in face}
    image = {((x+1) % 4, (y+1) % 4, (1-z) % 4) for x, y, z in diamond}
    require(image == diamond and len(image) == 8, "diamond glide")
    for h, k in product(range(4), repeat=2):
        if (h + k) % 4:
            require(rule("diamond", (h, k, 0))[0] == [0, 0], "glide extinction")
    for name in CRYSTALS:
        for v in product(range(4), repeat=3):
            a, b, coeff = rule(name, v)
            require([dot(a, a), 2 * dot(a, b), dot(b, b)] == coeff, "intensity")
            yield dict(name=name, hkl=list(v), a=a, b=b, intensity=coeff)
    for h in ((2, 0, 0), (2, 2, 2)):
        require(rule("diamond", h)[0] == [0, 0], "diamond cancellation")
    require(rule("nacl", (1, 1, 1))[2] == [16, -32, 16], "salt 111")
    require(rule("zincblende", (1, 1, 1))[2] == [16, 0, 16], "zincblende 111")
    require(rule("zincblende", (2, 0, 0))[2] == [16, -32, 16], "zincblende 200")


def polymul(f, g):
    result = [0] * (len(f) + len(g) - 1)
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            result[i+j] += a * b
    return result


def rotations():
    # Planar trace -> exact order of the eigenvalue, with a fixed third axis.
    for t, n in ((2, 1), (-2, 2), (-1, 3), (0, 4), (1, 6)):
        if abs(t) == 2:
            m = [[t // 2, 0, 0], [0, t // 2, 0], [0, 0, 1]]
        else:
            m = [[0, -1, 0], [1, t, 0], [0, 0, 1]]
        g = [[2, t, 0], [t, 2, 0], [0, 0, 1]] if abs(t) == 1 else ID
        require(eliminate(m)[0] == 1 and sum(m[i][i] for i in AXES) == 1+t,
                "proper rotation")
        require(g[0][0] > 0 and g[0][0] * g[1][1] > g[0][1]**2 and
                eliminate(g)[0] > 0 and mul(mul(transpose(m), g), m) == g,
                "invariant positive definite metric")
        power = ID
        for j in range(1, n + 1):
            power = mul(power, m)
            require((power == ID) == (j == n), "exact order")
        yield dict(n=n, M=m, metric=g)

    # Build Phi_n from candidate real polynomials, certify by multiplication.
    phi = {1: [-1, 1], 2: [1, 1], 3: [1, 1, 1], 4: [1, 0, 1], 6: [1, -1, 1]}
    for n, p in ((5, [-1, 1, 1]), (7, [-1, -2, 1, 1]), (8, [-2, 0, 1]),
                 (10, [-1, -1, 1]), (12, [-3, 0, 1])):
        d = len(p) - 1
        # A monic quadratic or cubic can only factor over Q with an integer
        # root dividing the nonzero constant. Check a superset of candidates.
        require(d in (2, 3) and p[-1] == 1 and p[0] != 0, "root test hypotheses")
        radius = max(2, abs(p[0]))
        for t in range(-radius, radius+1):
            require(sum(a * t**j for j, a in enumerate(p)) != 0, "integral root")
        phi[n] = [0] * (2*d + 1)
        for j, a in enumerate(p):
            for k in range(j + 1):
                phi[n][d + j - 2*k] += a * comb(j, k)
        yield dict(n=n, phi=phi[n], real=p)
    for n in phi:
        polynomial = [1]
        for d in range(1, n + 1):
            if n % d == 0:
                polynomial = polymul(polynomial, phi[d])
        require(polynomial == [-1] + [0] * (n-1) + [1], "cyclotomic product")


TRANSFORMS = [
    [[1, 2, 0], [0, 1, -3], [0, 0, 1]],
    [[0, 1, 0], [1, 0, 0], [0, 0, 1]],
    [[2, 0, 0], [0, 1, 0], [0, 0, 1]],
    [[1, 1, 0], [1, -2, 0], [0, 0, 1]],
    [[1, 0, 1], [0, 1, 1], [0, 0, 6]],
]


def changes():
    for u in TRANSFORMS:
        det, inv = eliminate(u)
        index = abs(int(det))
        # inv*v mod 1 labels a coset. The period divides |det U|.
        require(all((x * index) % 1 == 0 for row in inv for x in row), "period")
        cosets = {tuple(x % 1 for x in mv(inv, v))
                  for v in product(range(index), repeat=3)}
        require(len(cosets) == index, "index")
        missing = next((v for v in ID if any(x % 1 for x in mv(inv, v))), None)
        require((missing is None) == (index == 1), "missing vector")
        for a in bases().values():
            b = transpose(eliminate(a)[1])
            direct = mul(a, u)
            reciprocal = mul(b, transpose(inv))
            require(mul(transpose(direct), reciprocal) == ID, "dual change")
            if missing is None:
                require(mul(direct, inv) == a and mul(reciprocal, transpose(u)) == b,
                        "unimodular round trip")
            else:
                coords = mv(eliminate(direct)[1], mv(a, missing))
                require(any(x % 1 for x in coords), "strict inclusion")
        yield dict(U=u, det=int(det), inverse=strings(inv), index=index, missing=missing)


def native():
    # Fix scales independently. Check primitivity, then use the Gram form.
    matrices = []
    for a, k in zip(bases().values(), (1, 1, 1, 1, 3, 3, 6, Q(28, 5), 6), strict=True):
        m = scale(k, transpose(eliminate(a)[1]))
        require(all(x % 1 == 0 for row in m for x in row), "integral M")
        entries = [int(x) for row in m for x in row]
        require(gcd(*entries) == 1 and max(map(abs, entries)) <= 16, "primitive M")
        matrices.append((entries, mul(transpose(m), m)))
    transforms = TRANSFORMS + [
        [[1000, 0, 0], [0, -999, 0], [0, 0, 998]],
        [[1000, 1000, 1000], [-1000, 1000, 1000], [-1000, -1000, 1000]]]
    determinants = [int(eliminate(u)[0]) for u in transforms]
    grid = list(product(range(-4, 5), repeat=3))
    grid += [(1000000, -999999, 999998), (-999997, 1000000, -1000000)]
    for i, v in enumerate(grid):
        entries, gram = matrices[i % len(matrices)]
        j = i % len(transforms)
        powers = [rule(name, v)[2][0] for name in CRYSTALS[:4]]
        yield [*v, *entries, *sum(transforms[j], []), *powers,
               int(dot(v, mv(gram, v))), determinants[j]]


def binary32(x):
    """Round rational x to normal binary32 or zero, nearest, ties to even."""
    if not x:
        return Q(0), "00000000"
    a = abs(x)
    e = a.numerator.bit_length() - a.denominator.bit_length()
    if a < Q(2)**e:
        e -= 1
    significand = round(a * Q(2)**(23 - e))
    if significand == 1 << 24:
        e += 1
        significand >>= 1
    require(-126 <= e <= 127 and 1 << 23 <= significand < 1 << 24, "float range")
    value = significand * Q(2)**(e - 23)
    word = (int(x < 0) << 31) | ((e + 127) << 23) | (significand - (1 << 23))
    return (-value if x < 0 else value), f"{word:08x}"


def rounded(x, error=0):
    lo, hi = binary32(x - error), binary32(x + error)
    require(lo == hi, "ambiguous binary32 rounding")
    return lo[0]


def half_pi_interval():
    # Machin's formula with alternating series remainders.
    def arctan(q):
        return sum(Q((-1)**i, (2*i+1) * q**(2*i+1)) for i in range(20))
    return 8 * arctan(5) - 2 * arctan(239), Q(10, 41 * 5**41)


def sincos(angle, half_pi, error):
    if angle == 0:
        return Q(1), Q(0)
    quadrant = round(angle / half_pi)
    x = angle - quadrant * half_pi
    require(abs(x) < 1, "Taylor range")
    # The angle error transfers to each coordinate with Lipschitz constant 1.
    def component(offset):
        approx = sum((-1)**j * x**(2*j+offset) / factorial(2*j+offset)
                     for j in range(11))
        return rounded(approx, abs(quadrant)*error + Q(1, factorial(22 + offset)))
    c, s = component(0), component(1)
    return ((c, s), (-s, c), (-c, -s), (s, -c))[quadrant % 4]


def leakage():
    half_pi, error = half_pi_interval()
    unit = rounded(half_pi, error)
    for name in ("bcc", "fcc", "diamond"):
        v = [999998 if name == "diamond" else 999999, 1000000, 1000000]
        total = sum(v)
        phases = [0, 2*total] if name == "bcc" else [0] + [2*(total-x) for x in v]
        if name == "diamond":
            phases += [p + total for p in phases]
        require(rule(name, v)[2][0] == 0, "allowed reflection in leakage set")
        r = i = Q(0)
        for m in phases:
            a, b = sincos(rounded(m * unit), half_pi, error)
            r, i = rounded(r + a), rounded(i + b)
        power = rounded(rounded(r*r) + rounded(i*i))
        require(power > 0, "no leakage")
        yield dict(name=name, hkl=v, real=binary32(r)[1], imag=binary32(i)[1],
                   intensity=binary32(power)[1])


FAMILIES = (changes, lattices, leakage, native, rotations, shells, structures)


def encode(row):
    return (json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")


def check_row(actual, expected, where):
    # Equality of canonical bytes also enforces exact types, keys and spelling.
    require(actual == expected, where)


def check_file(payload, expected, name):
    rows = payload.splitlines(keepends=True)
    require(len(rows) == len(expected), name + " row count")
    for j, (row, oracle) in enumerate(zip(rows, expected), 1):
        check_row(row, oracle, f"{name} row {j}")


def manifest(files):
    return b"".join(f"{sha256(content).hexdigest()}  {name}\n".encode("ascii")
                    for name, content in sorted(files.items()))


def check_bundle(files, sums, oracle):
    require(files.keys() == oracle.keys(), "file set")
    require(sums == manifest(files), "SHA256SUMS")
    for name, expected in oracle.items():
        check_file(files[name], expected, name)


def corruptions(obj):
    """Individually alter every scalar leaf, including null witnesses."""
    if isinstance(obj, (list, dict)):
        for key in range(len(obj)) if isinstance(obj, list) else obj:
            for replacement in corruptions(obj[key]):
                mutated = obj.copy()
                mutated[key] = replacement
                yield mutated
    elif isinstance(obj, int):
        yield obj ^ 1
    elif isinstance(obj, str):
        yield str(Q(obj) + 1) if obj[0] in "-0123456789" and "/" in obj else obj + "0"
    else:
        yield [1, 0, 0]


def rejects(fn, *args):
    try:
        fn(*args)
    except Rejected:
        return 1
    raise Rejected(f"mutation survived {fn.__name__}")


def mutations(files, sums, oracle):
    leaves = 0
    bundles = rejects(check_bundle, files, sums[1:], oracle)
    for name, payload in files.items():
        lines = payload.splitlines(keepends=True)
        for row, expected in zip(lines, oracle[name], strict=True):
            for bad in corruptions(json.loads(row)):
                leaves += rejects(check_row, encode(bad), expected, name)
        missing = files.copy()
        del missing[name]
        bundles += rejects(check_bundle, missing, manifest(missing), oracle)
        # Re-sign each forgery. The mathematical checks must still fail.
        forged = next(corruptions(json.loads(lines[0])))
        for bad in (payload[:-1], payload + lines[0], b"".join(lines[1:]),
                    b"".join(reversed(lines)), encode(forged) + b"".join(lines[1:]),
                    b"null\n" + b"".join(lines[1:])):
            modified = {**files, name: bad}
            bundles += rejects(check_bundle, modified, manifest(modified), oracle)
    print(f"Python mutations rejected {leaves} leaves and {bundles} bundles")


def main():
    require(sys.argv[1:] in ([], ["--mutate"]), "usage: verify.py [--mutate]")
    directory = Path(__file__).resolve().parent / "data"
    files = {p.name: p.read_bytes() for p in directory.iterdir() if p.name != "SHA256SUMS"}
    sums = (directory / "SHA256SUMS").read_bytes()
    oracle = {f.__name__ + ".jsonl": [encode(row) for row in f()] for f in FAMILIES}
    check_bundle(files, sums, oracle)
    print(f"PASS {sum(map(len, oracle.values()))} rows, {len(files)} files, SHA256SUMS")
    if sys.argv[1:]:
        mutations(files, sums, oracle)


if __name__ == "__main__":
    main()
