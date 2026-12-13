"""Independent certificate checker. Only the JSON Lines files cross the boundary."""

import argparse
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
import hashlib
from itertools import combinations, permutations, product
import json
from math import lcm
from pathlib import Path
from typing import NamedTuple

ROOT = Path(__file__).resolve().parent


class Rejected(ValueError):
    """A certificate or its container violates the specification."""


def require(condition, message):
    if not condition:
        raise Rejected(message)


class Z(NamedTuple):
    """Cartesian Gaussian rationals used by the checker."""

    x: F
    y: F = F(0)

    def __add__(self, w):
        return Z(self.x + w.x, self.y + w.y)

    def __sub__(self, w):
        return Z(self.x - w.x, self.y - w.y)

    def __mul__(self, w):
        return Z(self.x * w.x - self.y * w.y, self.x * w.y + self.y * w.x)

    def bar(self):
        return Z(self.x, -self.y)

    def norm(self):
        return self.x * self.x + self.y * self.y


ZERO, ONE, IM = Z(F(0)), Z(F(1)), Z(F(0), F(1))


def number(s):
    require(type(s) is str, "expected a rational string")
    try:
        value = F(s)
    except (ValueError, ZeroDivisionError) as exc:
        raise Rejected("invalid rational") from exc
    require(str(value) == s, "unreduced or noncanonical rational")
    return value


def sequence(values, size, parse=number):
    require(type(values) is list and len(values) == size, "bad array shape")
    return tuple(parse(v) for v in values)


def gaussian(pair):
    return Z(*sequence(pair, 2))


def matrix(rows, size=4, parse=number):
    return sequence(rows, size, lambda row: sequence(row, size, parse))


def matmul(b, a):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*a))
                 for row in b)


def apply(m, s):
    return tuple(sum(a * b for a, b in zip(row, s)) for row in m)


def margin(s):
    return s[0] * s[0] - sum(x * x for x in s[1:])


def physical(s):
    return s[0] >= 0 and margin(s) >= 0


def defect(m):
    return 4 * m[0][0] ** 2 - sum(x * x for row in m for x in row)


def diagonal(values):
    return tuple(tuple(F(x) if i == j else F(0) for j in range(4))
                 for i, x in enumerate(values))


# Independently specified instruments. A retarder or attenuator is t I + (1-t) P.
AXES = ((F(3, 5), F(4, 5)), (F(5, 13), F(12, 13)), (F(4, 5), F(-3, 5)))


def instruments():
    half = Z(F(1, 2))
    catalog = {
        "I": ((ONE, ZERO), (ZERO, ONE)),
        "H": ((ONE, ZERO), (ZERO, ZERO)),
        "D": ((half, half), (half, half)),
        "V": ((ZERO, ZERO), (ZERO, ONE)),
        "X": ((ZERO, ONE), (ONE, ZERO)),
        "Y": ((ZERO, IM.bar()), (IM, ZERO)),
        "Z": ((ONE, ZERO), (ZERO, Z(-1))),
    }
    for k, (c, s) in enumerate(AXES, 1):
        require(c*c + s*s == 1, "instrument axis")
        catalog[f"R{k}"] = ((Z(c), Z(-s)), (Z(s), Z(c)))
        for letter, t in (("P", ZERO), ("H", Z(-1)), ("Q", IM), ("A", half)):
            d = ONE - t
            cross = d * Z(c * s)
            catalog[f"{letter}{k}"] = (
                (t + d * Z(c*c), cross), (cross, t + d * Z(s*s))
            )
    return catalog


JONES = instruments()


def jones_product(b, a):
    return tuple(tuple(u * x + v * y for x, y in zip(*a)) for u, v in b)


def beam(u, v):
    uv = u.bar() * v
    return u.norm() + v.norm(), u.norm() - v.norm(), 2 * uv.x, 2 * uv.y


@lru_cache(maxsize=None)
def probes(j):
    """Recover M from fields (1,0), (0,1), (1,1), (1,i), without a trace."""
    (a, b), (c, d) = j
    h, v = beam(a, c), beam(b, d)
    diag, circ = beam(a + b, c + d), beam(a + IM*b, c + IM*d)
    return tuple((F(x+y, 2), F(x-y, 2), F(p-x-y, 2), F(q-x-y, 2))
                 for x, y, p, q in zip(h, v, diag, circ))


def cloude(m):
    """Rearrange the four images of the matrix units E_00, E_01, E_10, E_11."""
    def lift(column):
        t, z, x, y = column
        return (Z(t + z), Z(x, -y)), (Z(x, y), Z(t - z))

    cols = tuple(map(lift, zip(*m)))

    def block(i, k):
        a, b, c, d = (col[i][k] for col in cols)
        return ((a + b, c + IM*d), (c - IM*d, a - b))

    return tuple(tuple(Z(F(1, 4)) * block(i, k)[j][l]
                       for k, l in product(range(2), repeat=2))
                 for i, j in product(range(2), repeat=2))


def principal(h, indices):
    det = ZERO
    for p in permutations(indices):
        term = ONE
        for i, j in zip(indices, p):
            term = term * h[i][j]
        inversions = sum(a > b for a, b in combinations(p, 2))
        det = det - term if inversions % 2 else det + term
    require(det.y == 0, "complex principal minor")
    return det.x


def check_stokes(r, expected):
    s = sequence(r["s"], 4)
    require(s == expected and number(r["margin"]) == margin(s), "Stokes input or margin")
    # PSD of the two-dimensional polarization matrix via trace and determinant.
    t, z, x, y = s
    det4 = (t + z) * (t - z) - Z(x, y).norm()
    ok = t >= 0 and det4 >= 0
    require(ok == physical(s) and det4 == margin(s), "cone vs determinant")
    if not ok:
        state = "invalid"
    elif t == 0:
        state = "dark"
    else:
        state = "pure" if det4 == 0 else "partial"
    require(r["state"] == state, "Stokes classification")


@lru_cache(maxsize=None)
def composed(first, second):
    # This calculation depends only on the catalog, never on a candidate row.
    a, b = JONES[first], JONES[second]
    j = jones_product(b, a)
    require(probes(j) == matmul(probes(b), probes(a)), "homomorphism")
    return j


def check_jones(r, expected):
    if r["kind"] == "element":
        require(r["name"] == expected, "instrument")
        j = JONES[expected]
    else:
        require((r["first"], r["second"]) == expected, "ordered pair")
        j = composed(*expected)
    require(matrix(r["j"], 2, gaussian) == j, "Jones entries")
    m = matrix(r["m"])
    require(m == probes(j), "Mueller response to probes")
    require(number(r["defect"]) == defect(m) == 0, "purity identity")
    # The zero Jones matrix is allowed, e.g. crossed projectors.
    u = j[0] + j[1]
    h = cloude(m)
    require(all(Z(2) * h[i][k] == u[i] * u[k].bar()
                for i, k in product(range(4), repeat=2)), "Jones outer product")
    det2 = (j[0][0] * j[1][1] - j[0][1] * j[1][0]).norm()
    eta = diagonal((1, -1, -1, -1))
    require(matmul(tuple(zip(*m)), matmul(eta, m)) ==
            diagonal((det2, -det2, -det2, -det2)), "Lorentz congruence")


def check_mix(r, expected):
    names, weights = expected
    require(r["names"] == names and sequence(r["weights"], len(names)) == weights,
            "mixture members or weights")
    require(min(weights) > 0 and sum(weights) == 1, "non-convex mixture")
    m = matrix(r["m"])
    parts = [(w, probes(JONES[name])) for name, w in zip(names, weights)]
    for i, k in product(range(4), repeat=2):
        require(m[i][k] == sum(w * a[i][k] for w, a in parts), "mixture entries")
    require(number(r["defect"]) == defect(m) > 0, "strict purity defect")
    h = cloude(m)
    for size in range(1, 5):
        for subset in combinations(range(4), size):
            require(principal(h, subset) >= 0, "mixture PSD")


def check_malus(r, expected):
    c, s = sequence(r["axis"], 2)
    require((c, s) == expected and c*c + s*s == 1, "Malus axis")
    state = sequence(r["s"], 4)
    require(state == (F(7, 3), F(7, 3), 0, 0), "horizontal input")
    intensity = state[0] * c*c
    require(sequence(r["out"], 4) == (intensity, intensity * (c*c-s*s),
                                      intensity * 2*c*s, 0), "Malus law")


def check_train(r, names):
    s = sequence(r["s"], 4)
    require(r["names"] == names and s == (1, 0, 0, 0), "train input")
    for name in names:
        s = apply(probes(JONES[name]), s)
        require(physical(s), "train left forward cone")
    require(s == sequence(r["out"], 4) and s[0] == (F(1, 8) if len(names) == 3 else 0),
            "polarizer cascade")


def check_obstruction(r, expected):
    diag, indices, state = expected
    m, h = matrix(r["m"]), matrix(r["h"], 4, gaussian)
    require(m == diagonal(diag) and 0 <= m[0][0] <= 1 and defect(m) >= 0,
            "naive bounds")
    require(h == cloude(m) and all(h[i][j] == h[j][i].bar()
                                   for i, j in product(range(4), repeat=2)), "coherency")
    require(r["minor"] == indices and all(type(i) is int for i in r["minor"]),
            "principal indices")
    require(number(r["det"]) == principal(h, indices) < 0, "negative principal minor")
    s, out = sequence(r["s"], 4), sequence(r["out"], 4)
    require(s == state and physical(s) and out == apply(m, s), "witness action")
    if r["kind"] == "transpose":
        require(out == (*s[:3], -s[3]) and margin(out) == margin(s), "transpose")
    else:
        require(margin(out) < 0, "missing over-polarization")


def check_interface(r, expected):
    kind = r["kind"]
    n1, n2, si, ci, st = (number(r[k]) for k in ("n1", "n2", "si", "ci", "st"))
    ct, rs, ts, rp, tp = (gaussian(r[k]) for k in ("ct", "rs", "ts", "rp", "tp"))
    require(n1 != n2 and min(n1, n2) == 1 and ci > 0 and si >= 0, "index or incidence")
    require((si, st) == expected[:2], "Snell pair")
    if kind == "normal":
        require(n1 == expected[2] and n2 == expected[3], "normal indices")
    require(si*si + ci*ci == 1 and ct*ct == Z(1 - st*st), "unit circles")
    require(min(ct) >= 0 and n1*si == n2*st, "branch or Snell residual")
    # Tangential field continuity, without evaluating Fresnel quotients.
    require(ts == ONE + rs and Z(n2) * ct * ts == Z(n1*ci) * (ONE - rs),
            "s boundary fields")
    require(Z(n2) * tp == Z(n1) * (ONE + rp) and ct * tp == Z(ci) * (ONE - rp),
            "p boundary fields")
    for pol, reflected, transmitted in (("s", rs, ts), ("p", rp, tp)):
        power, flux = number(r["R"+pol]), number(r["T"+pol])
        require(power == reflected.norm() and
                flux*n1*ci == n2*ct.x*transmitted.norm(), "flux normalization")
        require(power + flux == 1 and min(power, flux) >= 0, "energy residual")
    gap = n2*n2 - (n1*si)**2
    brewster = Z(n1) * ct == Z(n2*ci)
    complementary = st == ci and ct == Z(si)
    require(brewster == complementary == (kind == "brewster"), "Brewster equivalence")
    require((rp == ZERO) == brewster, "Brewster zero")
    if brewster:
        require(r["Rp"] == "0" and r["Tp"] == "1" and rs.norm() > 0, "Brewster powers")
    if kind == "tir":
        require(n1 > n2 and gap < 0 and ct.x == 0 and ct.y > 0, "no real ray")
        require(rs.norm() == rp.norm() == 1 and rs.y < 0 and rp.y < 0
                and (rs * rp.bar()).y != 0, "TIR modulus or phase")
    elif kind == "critical":
        require(gap == 0 and ct == ZERO and rs == rp == ONE, "critical limit")
    else:
        require(gap > 0 and ct.y == 0 and ct.x > 0, "propagating ray")


def nearest(x, p):
    """Round a rational to p significant base-two digits, ties to even.

    These short trains stay in the normal range (or zero). Reject exponents
    outside that range instead of silently assuming subnormal behavior.
    """
    if not x:
        return F(0)
    a = abs(x)
    e = a.numerator.bit_length() - a.denominator.bit_length()
    if a < F(2)**e:
        e -= 1
    bound = 127 if p == 24 else 1023
    require(1 - bound <= e < bound, "out of rounding range")
    unit = F(2)**(e + 1 - p)
    i, rem = divmod(a, unit)
    if 2*rem > unit or (2*rem == unit and i % 2):
        i += 1
    return (-i if x < 0 else i) * unit


def integral(values):
    scale = lcm(*(x.denominator for x in values))
    return tuple(int(x * scale) for x in values), scale


def scaled_matrix(m):
    flat, scale = integral([x for row in m for x in row])
    return tuple(flat[i:i+4] for i in range(0, 16, 4)), scale


def check_drift(r, expected):
    bits, near, triples = expected
    require(type(r["bits"]) is int and r["bits"] == bits, "format")
    p = 24 if bits == 32 else 53
    state = sequence(r["input"], 4)
    require(state == (1, 1 - F(near, 2**p), 0, 0) and physical(state), "input")
    axes = sequence(r["axes"], len(triples), lambda t: sequence(t, 2))
    trace = sequence(r["rounded"], len(axes), lambda s: sequence(s, 4))

    def rnd(value):
        return nearest(value, p)

    def dot(row, vector):
        total = F(0)
        for x, y in zip(row, vector):
            total = rnd(total + rnd(rnd(x) * y))
        return total

    # Use integer-scaled 4x4 composition, independently of the planar recurrence.
    exact, scale = integral(state)
    combined, _ = scaled_matrix(diagonal((1, 1, 1, 1)))
    initial_margin = margin(state)
    for axis, (a, b, d), rounded in zip(axes, triples, trace):
        c, s = axis
        require((c*d, s*d) == (a, b) and c*c + s*s == 1, "rotation")
        rotation = probes(((Z(c), Z(-s)), (Z(s), Z(c))))
        stage, factor = scaled_matrix(rotation)
        combined = matmul(stage, combined)
        scale *= factor
        result = tuple(F(x, scale) for x in apply(combined, exact))
        require(physical(result) and margin(result) == initial_margin, "integer margin")
        state = tuple(dot(row, state) for row in rotation)
        require(state == rounded, "rounded stage")
    require(sequence(r["exact"], 4) == result and
            number(r["margin"]) == margin(result) >= 0, "exact endpoint")
    power = dot(state[1:], state[1:])
    dop2 = rnd(power / rnd(state[0] * state[0]))
    require(margin(state) < 0 and number(r["dop2"]) == dop2 == 1 + F(2, 2**p),
            "rounded endpoint")
    require(number(r["rounded_margin"]) == rnd(1 - dop2) < 0 and r["sqrt"] == "NaN",
            "negative radicand")


SCHEMAS = {
    "stokes": ("s margin state", check_stokes),
    "element": ("name j m defect", check_jones),
    "pair": ("first second j m defect", check_jones),
    "mix": ("names weights m defect", check_mix),
    "malus": ("axis s out", check_malus),
    "train": ("names s out", check_train),
    "cloude": ("m h minor det s out", check_obstruction),
    "transpose": ("m h minor det s out", check_obstruction),
    "drift": ("bits input axes exact rounded margin rounded_margin dop2 sqrt", check_drift),
}
for label in ("normal", "oblique", "brewster", "critical", "tir"):
    SCHEMAS[label] = ("n1 n2 si ci st ct rs rp ts tp Rs Rp Ts Tp", check_interface)


# Fix all inputs, their order and the number of cases, independently of the files.
def polarization_cases():
    for state in ((0, 0, 0, 0), (1, 0, 0, 0), (1, 1, 0, 0), (1, 0, 0, -1),
                  (1, F(1, 3), F(2, 3), F(-2, 3)), (5, 1, -2, 3),
                  (-1, 0, 0, 0), (1, 0, 1, 1)):
        yield "stokes", state
    for name in JONES:
        yield "element", name
    for names in product(JONES, repeat=2):
        yield "pair", names
    yield "mix", (["I", "X", "Y", "Z"], (F(1, 4),) * 4)
    yield "mix", (["I", "Z"], (F(1, 2),) * 2)
    yield "mix", (["H", "V"], (F(1, 3), F(2, 3)))
    yield "mix", (["A1", "Q2", "R3"], (F(1, 2), F(1, 3), F(1, 6)))
    for axis in ((1, 0), (0, 1), *AXES):
        yield "malus", axis
    yield "train", ["H", "V"]
    yield "train", ["H", "D", "V"]
    yield "cloude", ((1, F(3, 2), 0, 0), [1], (1, 1, 0, 0))
    yield "cloude", ((1, 0, F(3, 2), 0), [0, 3], (1, 0, 1, 0))
    yield "transpose", ((1, 1, 1, -1), [1, 2], (1, 0, 0, 1))


def interface_cases():
    yield "normal", (0, 0, 1, F(3, 2))
    yield "normal", (0, 0, F(3, 2), 1)
    sines = (F(3, 5), F(4, 5), F(5, 13), F(12, 13), F(8, 17), F(15, 17))
    for si in sines:
        for st in sines:
            if st != si:
                yield ("brewster" if si*si + st*st == 1 else "oblique"), (si, st)
        yield "critical", (si, 1)
        for st in (F(5, 4), F(5, 3), F(13, 12), F(13, 5), F(17, 15), F(17, 8)):
            yield "tir", (si, st)


def drift_cases():
    a, b, c = (3, 4, 5), (12, 35, 37), (5, 12, 13)
    yield "drift", (32, 0, [a, b])
    yield "drift", (32, 1, [(20, 21, 29), (7, 24, 25), c])
    yield "drift", (64, 0, [a, a, c])
    yield "drift", (64, 1, [b] * 5)


def check_row(row, spec):
    kind, inputs = spec
    fields, check = SCHEMAS[kind]
    require(type(row) is dict and row.get("kind") == kind, "case kind or order")
    require(row.keys() == {"kind", *fields.split()}, "incomplete or extra fields")
    check(row, inputs)


def reject(check, *args):
    try:
        check(*args)
    except Rejected:
        return
    raise RuntimeError(f"{check.__name__} accepted a mutation")


def faults(obj):
    """Perturb each scalar in turn. Numeric corruptions stay canonical."""
    if type(obj) in (list, dict):
        for key in (range(len(obj)) if type(obj) is list else obj):
            for bad in faults(obj[key]):
                changed = obj.copy()
                changed[key] = bad
                yield changed
    elif type(obj) is int:
        yield obj + 1
    else:
        try:
            yield str(F(obj) + 1)
        except ValueError:
            yield obj + "!"


def mutate(row, spec):
    # Bypass hashes and byte comparisons so the mathematical checker must reject.
    count = 0
    for bad in faults(row):
        reject(check_row, bad, spec)
        count += 1
    for key in row:
        bad = row.copy()
        del bad[key]
        reject(check_row, bad, spec)
        count += 1
    reject(check_row, dict(row, extra=0), spec)
    return count + 1


def parse_line(line):
    try:
        row = json.loads(line)
        canonical = json.dumps(row, separators=(",", ":"), sort_keys=True, allow_nan=False)
    except (ValueError, UnicodeError) as exc:
        raise Rejected("invalid JSON") from exc
    require(line == (canonical + "\n").encode("ascii"), "noncanonical JSON line")
    return row


def read_corpus():
    files = {"drift": drift_cases, "fresnel": interface_cases,
             "polarization": polarization_cases}
    require({path.name for path in (ROOT / "data").iterdir()} ==
            {f"{name}.jsonl" for name in files}, "corpus file set")
    manifest = []
    counts, mutations = Counter(), 0
    rows = []
    for name, cases in files.items():
        path = f"data/{name}.jsonl"
        data = (ROOT / path).read_bytes()
        manifest.append(hashlib.sha256(data).hexdigest() + "  " + path + "\n")
        lines, specs = data.splitlines(keepends=True), list(cases())
        require(len(lines) == len(specs), f"{path} record count")
        for i, (line, spec) in enumerate(zip(lines, specs), 1):
            try:
                row = parse_line(line)
                check_row(row, spec)
                mutations += mutate(row, spec)
            except Rejected as exc:
                raise Rejected(f"{path}:{i} {exc}") from exc
            counts[spec[0]] += 1
            if spec[0] in ("stokes", "element", "mix", "cloude", "transpose") or name == "fresnel":
                rows.append(row)
    require((ROOT / "SHA256SUMS").read_bytes() == "".join(manifest).encode("ascii"),
            "manifest mismatch")
    for bad in (b'{"a":0,"a":0}\n', b'{"a":NaN}\n', b'{}', b'{}\r\n'):
        reject(parse_line, bad)
        mutations += 1
    for bad in (1, True, "1.0", "2/2", "0/0", "-0", "1e0"):
        reject(number, bad)
        mutations += 1
    print(" ".join(f"{k}={v}" for k, v in counts.items()))
    print(f"Verified {sum(counts.values())} certificates, rejected {mutations} mutations")
    return rows


def flat(m):
    return tuple(x for row in m for x in row)


def vectors(rows):
    """Derive native test inputs from verified optics, including Fresnel reflectors."""
    matrices, states = [], []
    for r in rows:
        kind = r["kind"]
        if kind == "stokes":
            states.append(integral(sequence(r["s"], 4))[0])
            continue
        if "m" in r:
            m = matrix(r["m"])
        else:
            m = probes(((gaussian(r["rs"]), ZERO), (ZERO, gaussian(r["rp"]))))
            require(defect(m) == 0, "Fresnel Jones reflector")
        # Retain every stage that can individually pass the native range guard.
        a, _ = scaled_matrix(m)
        bound = max(1, *map(abs, flat(a)))
        if bound <= 2**26:
            matrices.append((a, bound, kind in ("cloude", "transpose")))
    states.extend(((1, 0, 1, 0), (7, -2, 3, -6)))
    for (a, ma, bad_a), (b, mb, bad_b) in product(matrices, repeat=2):
        if ma * mb > 2**26:
            continue
        ba = matmul(b, a)
        d = defect(ba)
        if not (bad_a or bad_b):
            require(d >= 0, "negative physical defect")
        for s in states:
            if ma * mb * max(1, *map(abs, s)) > 2**26:
                continue
            out = apply(ba, s)
            if not (bad_a or bad_b) and physical(s):
                require(physical(out), "physical cascade outside cone")
            yield (*flat(a), *flat(b), *s, *out, margin(out), *flat(ba), d)


def write_vectors(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    count = 0
    with path.open("w", encoding="ascii", newline="\n") as stream:
        for line in vectors(rows):
            require(len(line) == 58 and all(type(n) is int and -2**63 <= n < 2**63
                                            for n in line), "native row range")
            print(*line, file=stream)
            count += 1
    print(f"Wrote {count} native vectors")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vectors", type=Path, help="emit integer test vectors")
    args = parser.parse_args()
    rows = read_corpus()
    if args.vectors:
        write_vectors(args.vectors, rows)


if __name__ == "__main__":
    main()
