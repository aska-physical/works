"""Check rational network certificates from first principles, without the producer."""

from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations
from math import prod


class Invalid(ValueError):
    """One of the certificate equations failed."""


def require(condition, reason):
    if not condition:
        raise Invalid(reason)


def number(text):
    require(type(text) is str, "rational type")
    try:
        value = Q(text)
    except (ValueError, ZeroDivisionError) as exc:
        raise Invalid("bad rational") from exc
    require(str(value) == text, "noncanonical rational")
    return value


def vector(values, size):
    require(type(values) is list and len(values) == size, "vector size")
    return [number(q) for q in values]


def ends(pair, n):
    require(type(pair) is list and len(pair) == 2
            and all(type(x) is int and 0 <= x < n for x in pair)
            and pair[0] != pair[1], "endpoints")
    return tuple(pair)


def branches(edges, n):
    require(type(n) is int and n >= 2, "order")
    require(type(edges) is list, "edges")
    result = []
    for e in edges:
        require(type(e) is list and len(e) == 3, "edge format")
        a, b = ends(e[:2], n)
        r = number(e[2])
        require(r > 0, "resistance")
        result.append((a, b, r))
    return result


def dot(x, y):
    return sum((a * b for a, b in zip(x, y, strict=True)), Q(0))


def apply(matrix, x):
    return [dot(row, x) for row in matrix]


def factor(matrix):
    """LDL^T, with a positive-pivot test on the exact Schur complements."""
    n = len(matrix)
    lower = [[Q(i == j) for j in range(n)] for i in range(n)]
    diag = []
    for j in range(n):
        tmp = [diag[k] * lower[j][k] for k in range(j)]
        pivot = matrix[j][j] - dot(lower[j][:j], tmp)
        require(pivot > 0, "positive pivot")
        diag.append(pivot)
        for i in range(j + 1, n):
            lower[i][j] = (matrix[i][j] - dot(lower[i][:j], tmp)) / pivot
    return lower, diag


def solve(lower, diag, rhs):
    n = len(rhs)
    x = list(rhs)
    for i in range(n):
        x[i] -= dot(lower[i][:i], x[:i])
    for i in reversed(range(n)):
        x[i] = x[i] / diag[i] - sum(lower[k][i] * x[k] for k in range(i + 1, n))
    return x


def incidence(n, edges):
    return [[int(i == a) - int(i == b) for a, b, _ in edges] for i in range(n)]


def laplacian(B, r):
    scaled = [[s / w for s, w in zip(row, r, strict=True)] for row in B]
    return [apply(B, row) for row in scaled]


def green(L):
    """Return the grounded inverse padded by zeros, and the cofactor."""
    k = len(L) - 1
    reduced = [row[:-1] for row in L[:-1]]
    lower, diag = factor(reduced)
    inverse = []
    for j in range(k):
        unit = [Q(i == j) for i in range(k)]
        col = solve(lower, diag, unit)
        require(apply(reduced, col) == unit, "inverse")
        inverse.append(col + [Q(0)])
    inverse.append([Q(0)] * (k + 1))
    require(all(list(col) == row for col, row in zip(zip(*inverse), inverse)),
            "reciprocity")
    return inverse, prod(diag)


def unit_response(H, a, b):
    return [row[a] - row[b] for row in H]


def distances(H, edges, n):
    """Measure unit-flow energy, including any interior vertices."""
    values = {}
    for s, t in combinations(range(n), 2):
        u = unit_response(H, s, t)
        net = [Q(0)] * len(H)
        energy = Q(0)
        for a, b, r in edges:
            current = (u[a] - u[b]) / r
            net[a] += current
            net[b] -= current
            energy += r * current**2
        target = [int(j == s) - int(j == t) for j in range(len(H))]
        require(net == target and energy == u[s] - u[t] > 0, "unit flow")
        values[s, t] = energy
    return values


def spanning_sum(n, edges):
    """Enumerate labelled edge subsets. A forest of n-1 edges is a tree."""
    weight = Q(0)
    inclusion = [Q(0)] * len(edges)
    for subset in combinations(range(len(edges)), n - 1):
        group = list(range(n))
        for index in subset:
            a, b, _ = edges[index]
            x, y = group[a], group[b]
            if x == y:
                break
            group = [x if t == y else t for t in group]
        else:
            term = 1 / prod(edges[index][2] for index in subset)
            weight += term
            for index in subset:
                inclusion[index] += term
    return weight, inclusion


def check_cycles(row, B, r, v, i, power):
    n, m = len(B), len(r)
    cycles = row["cycles"]
    require(type(cycles) is list and len(cycles) == m - n + 1, "cycle dimension")
    other = vector(row["other_u"], n)
    require(other == [Q((-1)**k * (k + 1)**2, k + 2) for k in range(n)],
            "independent potential")
    other_v = apply(zip(*B), other)
    for c in cycles:
        require(type(c) is list and len(c) == m and all(type(x) is int for x in c),
                "cycle format")
        require(apply(B, c) == [0] * n, "cycle KCL")
        require(dot(v, c) == dot(other_v, c) == 0, "cycle KVL")
    # Positive definiteness on m-n+1 generators proves they span ker B.
    gram = [apply(cycles, [w * x for w, x in zip(r, c)]) for c in cycles]
    factor(gram)
    delta = vector(row["delta"], m)
    coeff = [Q((j + 1)**3) + Q(2 * (-1)**j, j + 2) for j in range(len(cycles))]
    controlled = apply(zip(*cycles), coeff) if cycles else [0] * m
    require(delta == controlled and bool(cycles) == any(delta), "source law")
    require(apply(B, delta) == [0] * n, "circulation")
    require(dot(other_v, delta) == 0, "cross-network Tellegen")
    require(sum(w * x * d for w, x, d in zip(r, i, delta)) == 0, "cross term")
    trial = [x + d for x, d in zip(i, delta)]
    excess = sum(w * x**2 for w, x in zip(r, trial)) - power
    require(excess == number(row["surplus"]) == sum(w * d**2 for w, d in zip(r, delta))
            and (excess > 0 if cycles else excess == 0), "Thomson surplus")


def check_updates(row, edges, H, L, effective):
    n = len(L)
    s, t = ends(row["port"], n)
    require((s, t) == (0, n - 1), "test port")
    original = effective[s, t]
    response = unit_response(H, s, t)
    target = [int(k == s) - int(k == t) for k in range(n)]
    changes = row["rayleigh"]
    require(type(changes) is list and len(changes) == len(edges), "update count")
    strict = 0
    for (a, b, r), fields in zip(edges, changes):
        dr, new = vector(fields, 2)
        require(dr > 0, "positive increment")
        h = 1 / r - 1 / (r + dr)
        d = 1 - h * effective[min(a, b), max(a, b)]
        require(d > 0, "update denominator")
        drop = response[a] - response[b]
        increment = h * drop**2 / d
        require(new - original == increment and (new > original) == (drop != 0),
                "Rayleigh update")
        strict += int(new > original)
        # Independently check the updated response against all n nodal equations.
        updated = [q + h * drop * (x[a] - x[b]) / d for q, x in zip(response, H)]
        current = apply(L, updated)
        correction = h * (updated[a] - updated[b])
        current[a] -= correction
        current[b] += correction
        require(current == target and updated[s] - updated[t] == new,
                "updated nodal equations")
    return strict


def network(row):
    require(set(row) == set("name n edges external u v i power cycles other_u delta "
                            "surplus effective trees port rayleigh".split()), "network fields")
    n = row["n"]
    edges = branches(row["edges"], n)
    m = len(edges)
    B = incidence(n, edges)
    r = [e[2] for e in edges]
    L = laplacian(B, r)
    H, cofactor = green(L)
    external = vector(row["external"], n)
    u, v, i = vector(row["u"], n), vector(row["v"], m), vector(row["i"], m)
    require(any(external) and sum(external) == 0, "balanced injection")
    require(u[-1] == 0 and u == apply(H, external) and apply(L, u) == external,
            "grounded solve")
    require(apply(B, i) == external, "KCL")
    require(apply(zip(*B), u) == v, "KVL")
    require(all(w * x == y for w, x, y in zip(r, i, v)), "Ohm")
    power = number(row["power"])
    require(dot(v, i) == dot(u, apply(B, i)) == dot(u, external) == power
            == sum(w * x**2 for w, x in zip(r, i)), "Tellegen")
    check_cycles(row, B, r, v, i, power)
    effective = distances(H, edges, n)
    require(vector(row["effective"], len(effective)) == list(effective.values()),
            "pair resistances")
    leverage = [effective[min(a, b), max(a, b)] / w for a, b, w in edges]
    require(sum(leverage) == n - 1, "Foster")
    total, inclusion = spanning_sum(n, edges)
    require(number(row["trees"]) == cofactor == total, "matrix-tree")
    require(inclusion == [total * x for x in leverage], "tree marginals")
    strict = check_updates(row, edges, H, L, effective)
    return m, len(row["cycles"]), len(effective), strict


def star(row):
    require(set(row) == set("name n arms rest triangle effective".split()), "star fields")
    n = row["n"]
    rest = branches(row["rest"], n)
    require(n >= 3, "ports")
    arms = vector(row["arms"], 3)
    mesh = vector(row["triangle"], 3)
    require(min(arms + mesh) > 0, "star positivity")
    pairs = list(combinations(range(3), 2))
    for (a, b), r in zip(pairs, mesh):
        require(r == arms[a] + arms[b] + arms[a] * arms[b] / arms[3 - a - b],
                "Kennelly")
    Y = rest + [(j, n, w) for j, w in enumerate(arms)]
    D = rest + [(a, b, w) for (a, b), w in zip(pairs, mesh)]
    full = laplacian(incidence(n + 1, Y), [w for _, _, w in Y])
    reduced = laplacian(incidence(n, D), [w for _, _, w in D])
    schur = [[full[i][j] - full[i][n] * full[n][j] / full[n][n]
              for j in range(n)] for i in range(n)]
    require(schur == reduced, "exterior response")
    before = distances(green(full)[0], Y, n)
    after = distances(green(reduced)[0], D, n)
    require(before == after and list(after.values()) == vector(row["effective"], len(before)),
            "exterior pairs")
    return len(before)


def reject(check, row, path, bad, reason):
    damaged = deepcopy(row)
    obj = damaged
    for key in path[:-1]:
        obj = obj[key]
    obj[path[-1]] = bad
    try:
        check(damaged)
    except Invalid as exc:
        require(str(exc) == reason, f"{path} rejected for wrong reason: {exc}")
        return
    raise Invalid(f"accepted corruption of {path}")


def mutations(bridge, reduction):
    """Target distinct invariants even when the altered input still parses."""
    changes = [
        (["u", 0], "1/0", "bad rational"),
        (["u", 0], "2/2", "noncanonical rational"),
        (["u", 0], 1, "rational type"),
        (["edges", 0, 0], True, "endpoints"),
        (["edges", 0, 1], 0, "endpoints"),
        (["edges", 0, 2], "0", "resistance"),
        (["edges", 1, 2], "-1", "resistance"),
        (["edges", 0], [1, 0, "1"], "KCL"),
        (["external", 1], "1/4", "balanced injection"),
        (["u", 3], "1", "grounded solve"),
        (["i", 0], "-1/2", "KCL"),
        (["v", 4], "1/2", "KVL"),
        (["power"], "3/2", "Tellegen"),
        (["cycles"], bridge["cycles"][:1], "cycle dimension"),
        (["cycles", 0], bridge["cycles"][1], "positive pivot"),
        (["cycles", 0, 1], 2, "cycle KCL"),
        (["cycles", 0, 1], "1", "cycle format"),
        (["other_u", 0], "0", "independent potential"),
        (["delta"], ["0"] * 5, "source law"),
        (["surplus"], "0", "Thomson surplus"),
        (["effective", 1], "1", "pair resistances"),
        (["trees"], "9", "matrix-tree"),
        (["port"], [1, 2], "test port"),
        (["rayleigh"], [], "update count"),
        (["rayleigh", 0, 0], "-1/4", "positive increment"),
        (["rayleigh", 0, 1], "1", "Rayleigh update"),
        (["rayleigh", 4, 1], "5/4", "Rayleigh update"),
    ]
    # A circulation preserves every nodal balance but violates the element law.
    shifted = [str(number(x) + c) for x, c in zip(bridge["i"], bridge["cycles"][0])]
    changes.append((["i"], shifted, "Ohm"))
    for path, bad, reason in changes:
        reject(network, bridge, path, bad, reason)
    bad_stars = [
        (["arms", 2], "0", "star positivity"),
        (["triangle", 0], "1/2", "Kennelly"),
        (["triangle"], list(reversed(reduction["triangle"])), "Kennelly"),
        (["effective", 2], "1", "exterior pairs"),
        (["rest", 0, 1], reduction["n"], "endpoints"),
        (["rest", 0, 2], "1/8", "exterior pairs"),
    ]
    for path, bad, reason in bad_stars:
        reject(star, reduction, path, bad, reason)
    disconnected = dict(bridge, edges=bridge["edges"][:1])
    try:
        network(disconnected)
    except Invalid as exc:
        require(str(exc) == "positive pivot", "connectivity test")
    else:
        raise Invalid("accepted isolated vertices")
    return len(changes) + len(bad_stars) + 1


def verify(rows, reductions):
    # Unit tree counts double as small, topology-specific regression cases.
    counts = {"wheatstone": 8, "ladder-3": 15, "ladder-5": 209, "cube": 384,
              "petersen": 2000, "k4": 16, "k33": 81, "multiport": 704,
              "parallel": 5, "tree": 1}
    by_name = {row["name"]: row for row in rows}
    want = {f"{base}-{kind}" for base in counts for kind in ("unit", "rational")}
    require(set(by_name) == want and len(rows) == len(want), "network coverage")
    by_star = {row["name"]: row for row in reductions}
    require(set(by_star) == {"equal", "unequal", "bridge", "embedded"}
            and len(reductions) == 4, "star coverage")
    totals = [network(row) for row in rows]
    for base, count in counts.items():
        unit = by_name[base + "-unit"]
        weighted = by_name[base + "-rational"]
        require(number(unit["trees"]) == count and all(e[2] == "1" for e in unit["edges"]),
                "unit graph")
        require([e[:2] for e in unit["edges"]] == [e[:2] for e in weighted["edges"]]
                and any(e[2] != "1" for e in weighted["edges"]), "weighted graph")
        if base == "multiport":
            require(all(sum(x != "0" for x in row["external"]) == 6
                        for row in (unit, weighted)), "multiport coverage")
    bridge = by_name["wheatstone-unit"]
    require(bridge["edges"][4][:2] == [1, 2] and bridge["i"][4] == "0"
            and bridge["rayleigh"][4][1] == bridge["u"][0] == "1", "balanced bridge")
    m, cycles, pairs, strict = map(sum, zip(*totals))
    require(0 < strict < m, "strict and flat cases")
    exterior = sum(map(star, reductions))
    print(f"networks={len(rows)} cycles={cycles} pairs={pairs} Foster=PASS matrix-tree=PASS "
          f"Rayleigh={m} strict={strict} unchanged={m-strict} "
          f"stars={len(reductions)} exterior_pairs={exterior}")
    return mutations(by_name["wheatstone-unit"], by_star["embedded"])
