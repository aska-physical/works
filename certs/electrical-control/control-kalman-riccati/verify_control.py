"""Verify control.jsonl independently using minors and polynomial coefficients."""

import json
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, gcd
from pathlib import Path


class Invalid(ValueError):
    """An advertised identity, inequality or schema constraint failed."""


def require(condition, message):
    if not condition:
        raise Invalid(message)


def rational(value):
    require(type(value) is str, "expected a rational string")
    result = F(value)
    require(value == str(result), "noncanonical fraction")
    return result


def vector(values, size):
    require(type(values) is list and len(values) == size, "vector length")
    return tuple(map(rational, values))


def square(rows, n):
    require(type(rows) is list and len(rows) == n, "matrix height")
    return tuple(vector(row, n) for row in rows)


def minor(a, rows, cols):
    if not rows:
        return 1
    return sum((-1)**j * a[rows[0]][k] * minor(a, rows[1:], cols[:j] + cols[j+1:])
               for j, k in enumerate(cols))


def positive(a):
    require(a == tuple(zip(*a)), "asymmetric cost")
    for k in range(1, len(a) + 1):
        indices = tuple(range(k))
        require(minor(a, indices, indices) > 0, "nonpositive leading minor")


def dot(x, y):
    return sum(u * v for u, v in zip(x, y))


def apply(a, x):
    return tuple(dot(row, x) for row in a)


def orbit_rank(a, b):
    """Rank of the transpose of [b, Ab, ..., A^(n-1)b] by all minors."""
    n = len(a)
    orbit = [b]
    for _ in range(1, n):
        orbit.append(apply(a, orbit[-1]))
    for k in range(n, 0, -1):
        choices = tuple(combinations(range(n), k))
        if any(minor(orbit, rows, cols) for rows in choices for cols in choices):
            return k
    return 0


def hurwitz(c):
    require(all(x > 0 for x in c), "Schur boundary or wrong sign")
    if len(c) == 4:
        require(c[1] * c[2] > c[0] * c[3], "cubic Hurwitz determinant")


def stable(a, b, k, c):
    """Check the pencil column by column, without a root finder."""
    n = len(a)
    require(type(c) is list and len(c) == n + 1 and all(type(x) is int for x in c),
            "expected integer polynomial")
    require(gcd(*c) == 1, "nonprimitive coefficients")
    indices = tuple(range(n))
    coeff = [0] * (n + 1)
    for bits in product((0, 1), repeat=n):
        # Each column of (I-F) + s(I+F) contributes either its constant or linear part.
        matrix = [[int(i == j) + (2*bits[j] - 1) * (a[i][j] - b[i] * k[j])
                   for j in indices] for i in indices]
        coeff[sum(bits)] += minor(matrix, indices, indices)
    # At s=1 the determinant is 2^n. The sign of the scale matters.
    require(sum(c) > 0 and all(u * sum(c) == v * 2**n for u, v in zip(coeff, c)),
            "incorrect closed-loop polynomial")
    hurwitz(c)


def pbh(claim, a, channel, side):
    """A right eigenvector killed by the channel, or the dual left witness."""
    require(type(claim) is dict and set(claim) == {side, "pole"}, "mode schema")
    pole = rational(claim["pole"])
    v = vector(claim[side], len(a))
    require(abs(pole) >= 1, "decaying mode is no obstruction")
    require(next((x for x in v if x), 0) == 1, "missing or unnormalized mode")
    require(apply(a, v) == tuple(pole * x for x in v), "eigenvector")
    require(dot(channel, v) == 0, "mode couples to the channel")


def regulator(record, a, b):
    n = len(a)
    p, q = (square(record[key], n) for key in ("P", "Q"))
    positive(p)
    positive(q)
    r = rational(record["R"])
    require(r > 0, "control cost")
    k = vector(record["K"], n)

    # Compute [A B]^T P [A B] entrywise. Its Schur complement tests the DARE.
    cols = tuple(zip(*a)) + (b,)
    g = [[dot(x, apply(p, y)) for y in cols] for x in cols]
    h = r + g[n][n]
    require(h > 0, "action curvature")
    for i in range(n):
        require(h * k[i] == g[n][i], "stationarity")
        for j in range(n):
            require(h * (q[i][j] + g[i][j] - p[i][j]) == g[i][n] * g[n][j],
                    "Riccati residual")

    # For all x,u the Bellman gap equals h (u+Kx)^2, including the cross terms.
    w = k + (1,)
    for i, row in enumerate(g):
        for j, entry in enumerate(row):
            cost = q[i][j] - p[i][j] if max(i, j) < n else (r if i == j else 0)
            require(entry + cost == h * w[i] * w[j], "Bellman coefficient")
    stable(a, b, k, record["feedback"])


CASES = {f"{plant}-{step}" for plant in ("acceleration", "jerk", "oscillator")
         for step in ("1/2", "1")}
CASES.update(("stable-hidden", "unstable-unforced", "unstable-unseen",
              "unstable-both", "neutral-both"))


def plant(name, a, b, c):
    """Check the physical equations independently of the synthesis method."""
    n = len(a)
    kind, step = name.split("-")
    if kind in ("unstable", "stable"):
        pole = F(2, 3) if kind == "stable" else F(5, 4)
        require(a == ((1, 1, 0), (0, 1, 0), (0, 0, pole)), "augmented dynamics")
        require(b == (F(1, 2), 1, int(step == "unseen")), "augmented actuator")
        require(c == (1, 0, int(step == "unforced")), "augmented sensor")
    elif kind == "neutral":
        require(a == ((1, 1), (0, 1)) and b == (1, 0) and c == (0, 1), "neutral mode")
    else:
        t = F(step)
        require(c == (1,) + (0,) * (n-1), "position sensor")
        if kind == "oscillator":
            for j, (x, v) in enumerate((*zip(*a), b)):
                x0, v0, u = (int(j == i) for i in range(3))
                require(2 * (x - x0) == t * (v + v0), "midpoint position")
                require(2 * (v - v0) == t * (2*u - x - x0), "midpoint velocity")
        else:
            for i, row in enumerate(a):
                for j, value in enumerate(row + (b[i],)):
                    order = j - i
                    expected = t**order / factorial(order) if order >= 0 else 0
                    require(value == expected, "integrator coefficient")


def check(record):
    name = record["name"]
    require(name in CASES, "unknown plant")
    n = 3 if name.startswith(("jerk-", "unstable-", "stable-")) else 2
    blocked = name in ("neutral-both", "unstable-both", "unstable-unforced")
    hidden = name in ("neutral-both", "unstable-both", "unstable-unseen")
    fields = {"name", "A", "B", "C", "reachable", "observable"}
    fields.update({"unforced"} if blocked else {"K", "P", "Q", "R", "feedback"})
    fields.update({"unseen"} if hidden else {"L", "observer"})
    require(set(record) == fields, "certificate schema")

    a = square(record["A"], n)
    b, c = (vector(record[key], n) for key in ("B", "C"))
    plant(name, a, b, c)
    dual = tuple(zip(*a))
    for key, rank, deficient in (("reachable", orbit_rank(a, b), blocked),
                                 ("observable", orbit_rank(dual, c), hidden)):
        require(type(record[key]) is int and
                record[key] == rank == n - int(deficient or name == "stable-hidden"),
                f"wrong {key} rank")
    if blocked:
        pbh(record["unforced"], dual, b, "left")
    else:
        regulator(record, a, b)
    if hidden:
        pbh(record["unseen"], a, c, "right")
    else:
        gain = vector(record["L"], n)
        if name == "stable-hidden":
            require(gain[-1] == 0, "unseen component must be left autonomous")
        stable(a, gain, c, record["observer"])


def rejects(test, *args):
    try:
        test(*args)
    except Invalid:
        return
    raise Invalid(f"mutation survived {test.__name__}")


def mutate(record):
    """Perturb every scalar separately, bypassing file hashes and regeneration."""
    def visit(container):
        count = 0
        for key in (container if type(container) is dict else range(len(container))):
            old = container[key]
            if type(old) in (list, dict):
                count += visit(old)
            else:
                if key == "name":
                    container[key] = "unknown"
                elif type(old) is str:
                    container[key] = str(F(old) + 1)
                else:
                    container[key] += 1
                rejects(check, record)
                container[key] = old
                count += 1
        return count
    return visit(record)


def main():
    path = Path(__file__).resolve().parent / "data" / "control.jsonl"
    seen = set()
    mutations = regulators = observers = left = right = 0
    for line in path.read_text(encoding="ascii").splitlines():
        rec = json.loads(line)
        require(line == json.dumps(rec, sort_keys=True, separators=(",", ":")),
                "noncanonical JSON")
        check(rec)
        require(rec["name"] not in seen, "duplicate plant")
        seen.add(rec["name"])
        regulators += "K" in rec
        observers += "L" in rec
        left += "unforced" in rec
        right += "unseen" in rec
        mutations += mutate(rec)
    require(seen == CASES, "missing plant")

    # Include a cubic with every coefficient positive but negative Hurwitz determinant.
    guards = (
        (hurwitz, [0, 1, 1]),
        (hurwitz, [1, 2, 0]),
        (hurwitz, [1, 1, 1, 1]),
        (hurwitz, [41, 23, 23, 41]),
        (positive, ((1, 2), (2, 1))),
        (pbh, {"pole": "2/3", "right": ["0", "1"]},
         ((1, 0), (0, F(2, 3))), (1, 0), "right"),
    )
    for test, *args in guards:
        rejects(test, *args)
        mutations += 1
    print(f"control PASS plants={len(seen)} DARE/Bellman={regulators} observers={observers} "
          f"PBH_left={left} PBH_right={right} mutations={mutations}")


if __name__ == "__main__":
    main()
