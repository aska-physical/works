"""Verify rational certificates after clearing denominators. No generator imports."""

import json
from fractions import Fraction
from itertools import combinations
from math import gcd, lcm
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data"
I = (1, 0, 0, 0, 1, 0, 0, 0, 1)
AXES = range(3)


class Invalid(ValueError):
    """A certificate failed an explicit proof obligation."""


def check(ok, reason):
    if not ok:
        raise Invalid(reason)


def scalar(pair):
    check(type(pair) is list and len(pair) == 2 and
          all(type(x) is int for x in pair), "expected a rational pair")
    n, d = pair
    check(d > 0 and gcd(n, d) == 1, "noncanonical rational")
    return Fraction(n, d)


def vector(values, n):
    check(type(values) is list and len(values) == n, "wrong vector dimension")
    return tuple(map(scalar, values))


def symmetric(values):
    x, y, z, xy, yz, zx = vector(values, 6)
    return (x, xy, zx, xy, y, yz, zx, yz, z)


def clear(*arrays):
    """Return a common denominator and integer numerators of all arrays."""
    d = lcm(*(x.denominator for a in arrays for x in a))
    return d, [tuple(x.numerator * (d // x.denominator) for x in a) for a in arrays]


def times(k, a):
    return tuple(k * x for x in a)


def difference(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def norm2(a):
    return dot(a, a)


def transpose(a):
    return tuple(a[3*j+i] for i in AXES for j in AXES)


def product(a, b):
    columns = transpose(b)
    return tuple(dot(a[i:i+3], columns[j:j+3])
                 for i in (0, 3, 6) for j in (0, 3, 6))


def determinant(a):
    return sum(a[i] * (a[3+j]*a[6+k] - a[3+k]*a[6+j])
               for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)))


def gram(a, b):
    """Lagrange's identity on all nine entries, including both shear copies."""
    squares = sum((a[i]*b[j] - a[j]*b[i])**2 for i, j in combinations(range(9), 2))
    check(squares == norm2(a)*norm2(b) - dot(a, b)**2, "Cauchy-Schwarz")
    return squares


def invariants(a):
    # a = A/d. The integer tensor t = 3A - tr(A)I represents s at scale 3d.
    d, (a,) = clear(a)
    tr = dot(a, I)
    t = difference(times(3, a), times(tr, I))
    check(dot(t, I) == 0 and 9*norm2(a) == 3*tr**2 + norm2(t), "orthogonality")
    square = product(t, t)
    j, remainder = divmod(dot(square, I), 2)
    k = determinant(t)
    check(remainder == 0 and 3*k == dot(square, t), "trace powers")
    # The 3-column matrix [vec(I), vec(t), vec(t²)] has 84 maximal minors.
    disc = 4*j**3 - 27*k**2
    sos = sum(determinant((I[i], t[i], square[i], I[h], t[h], square[h],
                           I[l], t[l], square[l]))**2
              for i, h, l in combinations(range(9), 3))
    check(disc == sos and disc >= 0, "integer discriminant")
    scale = 3*d
    return (Fraction(tr, d), Fraction(j, scale**2), Fraction(k, scale**3),
            Fraction(disc, scale**6))


def decomposition(r):
    a, s, shifted, rotated = map(symmetric, (r["sigma"], r["s"], r["shifted"], r["rotated"]))
    p, shift = scalar(r["p"]), scalar(r["alpha"])
    base = invariants(a)
    check(base == tuple(scalar(r[k]) for k in ("i1", "j2", "j3", "disc")), "invariants")
    check(3*p == base[0] and difference(a, times(p, I)) == s, "decomposition")
    check(difference(shifted, a) == times(shift, I), "pressure shift")
    check(invariants(shifted) == (base[0]+3*shift, *base[1:]), "pressure invariance")
    rows = r["q"]
    check(type(rows) is list and len(rows) == 3, "rotation dimension")
    q = tuple(v for row in rows for v in vector(row, 3))
    d, (q,) = clear(q)
    check(product(q, transpose(q)) == times(d*d, I) and determinant(q) == d**3,
          "proper orthogonal frame")
    check(product(q, product(a, transpose(q))) == times(d*d, rotated), "conjugation")
    check(invariants(rotated) == base, "frame invariance")
    return {"double" if base[3] == 0 else "distinct", "hydro" if not base[1] else "dev",
            "dense" if all(q) else "sparse"}


def envelope(r):
    d, ((x, m, z), (y,)) = clear(vector(r["principal"], 3), (scalar(r["y"]),))
    a, b = x-m, m-z
    check(min(a, b) >= 0 and y > 0, "ordering and strength")
    vm = a*a + a*b + b*b
    tr = (a+b)**2
    check(3*(x*x + m*m + z*z) - (x+m+z)**2 == 2*vm, "3 J2")
    lower, upper = (a-b)**2, 4*a*b
    check((4*vm - 3*tr, 4*tr - 4*vm) == (lower, upper) and min(lower, upper) >= 0,
          "bracket")
    for key, n in (("vm2", vm), ("tr2", tr), ("lower", lower), ("upper", upper)):
        check(d*d*scalar(r[key]) == n, key)
    check(r["vm_ok"] is (vm <= y*y) and r["tr_ok"] is (tr <= y*y), "classification")
    return {key for key, ok in (
        ("uniaxial", x == y and m == z == 0 and upper == 0),
        ("biaxial", x == m == y and z == upper == 0),
        ("shear", x == -z > 0 and m == lower == 0 and vm < y*y < tr),
        ("Tresca boundary", vm < tr == y*y)) if ok}


def convexity(r):
    weight = scalar(r["theta"])
    u, v = weight.as_integer_ratio()
    w = v-u
    d, (a, b, mix, (y,)) = clear(symmetric(r["a"]), symmetric(r["b"]),
                                  symmetric(r["mix"]), (scalar(r["y"]),))
    check(0 <= u <= v and y > 0 and dot(a, I) == dot(b, I) == 0, "convex inputs")
    check(difference(times(v, mix), times(u, a)) == times(w, b), "interpolation")
    aa, bb, ab = norm2(a), norm2(b), dot(a, b)
    limit = 2*y*y
    check(max(3*aa, 3*bb) <= limit, "admissible endpoints")
    g = gram(a, b)
    check(scalar(r["gram"])*d**4 == g and 9*ab**2 <= 9*aa*bb <= limit**2,
          "cleared Cauchy-Schwarz")
    expanded = u*u*aa + 2*u*w*ab + w*w*bb
    check(expanded == v*v*norm2(mix) and 3*expanded <= v*v*limit, "convexity")
    jensen = 3*u*w*norm2(difference(a, b))
    check(2*d*d*v*v*scalar(r["jensen"]) == jensen ==
          3*(v*(u*aa+w*bb) - expanded), "Jensen identity")
    check(2*d*d*scalar(r["slack"]) == limit - 3*norm2(mix), "yield slack")
    return {key for key, ok in (("equal", a == b and aa), ("opposite", a == times(-1, b) and aa),
                                ("strict CS", g), ("left", not u), ("right", not w)) if ok}


def radial(r):
    trial, plus, dep, star, full = (symmetric(r[k]) for k in ("trial", "plus", "dep", "star", "full"))
    params = tuple(scalar(r[k]) for k in ("vm", "p", "y", "g", "dl"))
    d, (t, a, e, b, stress, (vm, p, y, g, dl)) = clear(trial, plus, dep, star, full, params)
    check(all(dot(x, I) == 0 for x in (t, a, e, b)), "deviatoric stresses and flow")
    check(vm > y > 0 and g > 0 and dl > 0 and 3*norm2(t) == 2*vm**2, "plastic trial")
    check(3*g*dl == d*(vm-y) and times(vm, a) == times(y, t), "radial multiplier")
    check(times(2*y, e) == times(3*dl, a), "associated flow")
    check(times(d, difference(t, a)) == times(2*g, e), "elastic correction")
    check(difference(stress, a) == times(p, I), "preserved pressure")
    check(3*norm2(b) <= 2*y*y == 3*norm2(a), "admissibility and consistency")
    gram(a, b)
    check(dot(a, b)**2 <= norm2(a)*norm2(b) <= norm2(a)**2, "supporting plane")
    normal = dot(difference(a, b), e)
    check(2*y*normal == 3*dl*(norm2(a)-dot(a, b)), "normality identity")
    check(scalar(r["normal"])*d*d == normal >= 0, "maximum dissipation")
    check(scalar(r["work"])*d*d == dot(stress, e) == y*dl > 0, "plastic work")
    return {"contact" if normal == 0 else "strict support",
            "boundary" if norm2(b) == norm2(a) else "interior"}


def drucker(rows):
    # Normalize each surface to unit strength. Flow directions are unchanged.
    states = []
    for row in rows:
        y = scalar(row["y"])
        states.append((times(1/y, symmetric(row["plus"])), symmetric(row["dep"]),
                       scalar(row["dl"])))
    count = 0
    for (a, e, m), (b, f, n) in combinations(states, 2):
        d, (a, b, e, f, (m, n)) = clear(a, b, e, f, (m, n))
        delta = difference(a, b)
        first, second = dot(delta, e), -dot(delta, f)
        work = dot(delta, difference(e, f))
        check(min(first, second) >= 0 and first + second == work, "two supports")
        check(4*d*work == 3*(m+n)*norm2(delta) >= 0, "Drucker monotonicity")
        count += 1
    print(f"Drucker pairs={count} residual=0")


FAMILIES = {
    "invariants": (decomposition, "sigma p s i1 j2 j3 disc alpha q rotated shifted",
                   {"double", "distinct", "hydro", "dev", "dense", "sparse"}),
    "envelope": (envelope, "principal y vm2 tr2 lower upper vm_ok tr_ok",
                 {"uniaxial", "biaxial", "shear", "Tresca boundary"}),
    "convexity": (convexity, "a b y theta mix gram jensen slack",
                  {"equal", "opposite", "strict CS", "left", "right"}),
    "return": (radial, "trial vm p y g dl plus dep star full normal work",
               {"contact", "strict support", "boundary", "interior"}),
}


def mutate(value):
    """Flip a decision or increment the first rational by one in lowest terms."""
    if type(value) is bool:
        return not value
    if type(value[0]) is int:
        return [value[0]+value[1], value[1]]
    return [mutate(value[0]), *value[1:]]


def challenge(verify, row):
    # Bypass both checksums and regeneration. Test the equations themselves.
    for key, value in row.items():
        bad = mutate(value)
        if key == "theta":
            bad = [3, 2]
        if key == "y" and verify is envelope:
            # A different positive strength can yield identical labels.
            bad = [0, 1] if not scalar(row["tr2"]) else (
                [1 + int(scalar(row["tr2"])), 1] if not row["tr_ok"]
                else [1, 2*scalar(row["tr2"]).denominator])
        try:
            verify({**row, key: bad})
        except Invalid:
            continue
        raise Invalid(f"missed mutation in {key}")
    return len(row)


def main():
    killed = 0
    for name, (verify, fields, required) in FAMILIES.items():
        lines = (DATA / f"{name}.jsonl").read_bytes().splitlines()
        check(len(lines) == 128, f"{name} row count")
        seen = set()
        for i, line in enumerate(lines, 1):
            try:
                r = json.loads(line)
                check(type(r) is dict and set(r) == set(fields.split()), "schema")
                check(json.dumps(r, sort_keys=True, separators=(",", ":")).encode() == line,
                      "noncanonical JSON")
                seen.update(verify(r))
                killed += challenge(verify, r)
            except Invalid as exc:
                raise SystemExit(f"{name} row {i}: {exc}") from exc
        check(required <= seen, f"{name} missing cases {required - seen}")
        print(f"{name} rows={len(lines)} residual=0")
        if verify is radial:
            drucker(map(json.loads, lines))
    print(f"rational field mutations rejected={killed}")


if __name__ == "__main__":
    main()
