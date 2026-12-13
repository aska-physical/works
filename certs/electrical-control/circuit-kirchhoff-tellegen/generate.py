"""Construct rational certificates by direct nodal solves and tree paths."""

from fractions import Fraction as Q
from itertools import combinations


def grounded_inverse(n, edges):
    """Gauss-Jordan inverse with a zero row and column for the reference node."""
    lap = [[Q(0)] * n for _ in range(n)]
    for a, b, r in edges:
        g = Q(1) / r
        lap[a][a] += g
        lap[b][b] += g
        lap[a][b] -= g
        lap[b][a] -= g

    d = n - 1
    aug = [row[:d] + [Q(i == j) for j in range(d)]
           for i, row in enumerate(lap[:d])]
    det = Q(1)
    for k in range(d):
        # Positive definiteness makes every leading pivot positive.
        pivot = aug[k][k]
        if pivot <= 0:
            raise ValueError("nonpositive grounded pivot")
        det *= pivot
        aug[k] = [v / pivot for v in aug[k]]
        for i, row in enumerate(aug):
            if i != k and row[k]:
                aug[i] = [v - row[k] * w for v, w in zip(row, aug[k])]
    inverse = [row[d:] + [Q(0)] for row in aug] + [[Q(0)] * n]
    return inverse, det


def resistance(inverse, a, b):
    return inverse[a][a] + inverse[b][b] - inverse[a][b] - inverse[b][a]


def all_pairs(inverse, n):
    return [str(resistance(inverse, a, b)) for a, b in combinations(range(n), 2)]


def cycles(n, edges):
    """One signed tree path per vertex, then one closed walk per chord."""
    adjacency = [[] for _ in range(n)]
    for e, (a, b, _) in enumerate(edges):
        adjacency[a].append((b, e, 1))
        adjacency[b].append((a, e, -1))
    paths = {0: [0] * len(edges)}
    stack = [0]
    tree = set()
    while stack:
        a = stack.pop()
        for b, e, sign in adjacency[a]:
            if b not in paths:
                paths[b] = paths[a].copy()
                paths[b][e] = sign
                tree.add(e)
                stack.append(b)
    for e, (a, b, _) in enumerate(edges):
        if e not in tree:
            # Traverse the chord a -> b and return on the tree b -> a.
            walk = [x - y for x, y in zip(paths[a], paths[b])]
            walk[e] = 1
            yield walk


def families():
    yield "wheatstone", 4, [(0, 1), (1, 3), (0, 2), (2, 3), (1, 2)]
    for k in (3, 5):
        rails = [(i, i + 1) for i in range(2 * k - 1) if i != k - 1]
        yield f"ladder-{k}", 2 * k, rails + [(i, k + i) for i in range(k)]
    yield "cube", 8, [(i, i ^ bit) for i in range(8)
                      for bit in (1, 2, 4) if not i & bit]
    outer = [(i, (i + 1) % 5) for i in range(5)]
    inner = [(5 + i, 5 + (i + 2) % 5) for i in range(5)]
    yield "petersen", 10, outer + inner + [(i, i + 5) for i in range(5)]
    yield "k4", 4, list(combinations(range(4), 2))
    yield "k33", 6, [(i, j) for i in range(3) for j in range(3, 6)]
    ring = [(i, (i + 1) % 6) for i in range(6)]
    spokes = [(i, 6 + i % 2) for i in range(6)]
    yield "multiport", 8, ring + spokes + [(6, 7)]
    yield "parallel", 3, [(0, 1), (1, 0), (1, 2), (0, 2)]
    yield "tree", 5, [(0, 1), (2, 1), (2, 3), (2, 4)]


def encode(edges):
    return [[a, b, str(r)] for a, b, r in edges]


def certificate(name, n, edges, external):
    inverse, det = grounded_inverse(n, edges)
    u = [sum(x * y for x, y in zip(row, external)) for row in inverse]
    v = [u[a] - u[b] for a, b, _ in edges]
    i = [drop / r for drop, (_, _, r) in zip(v, edges)]
    power = sum(x * y for x, y in zip(u, external))

    basis = list(cycles(n, edges))
    other_u = [Q((-1)**k * (k + 1)**2, k + 2) for k in range(n)]
    delta = [Q(0)] * len(edges)
    for j, walk in enumerate(basis):
        # Controlled cycle current x^3 + (-1)^j t/(j+2) at x=j+1, t=2.
        amplitude = (j + 1)**3 + Q((-1)**j * 2, j + 2)
        for e, sign in enumerate(walk):
            delta[e] += sign * amplitude
    perturbed = sum(r * (i[e] + delta[e])**2 for e, (_, _, r) in enumerate(edges))

    rayleigh = []
    for e, (a, b, r) in enumerate(edges):
        dr = Q(e + 2, e + 3)
        changed = edges.copy()
        changed[e] = (a, b, r + dr)
        updated, _ = grounded_inverse(n, changed)
        rayleigh.append([str(dr), str(resistance(updated, 0, n - 1))])

    return {
        "name": name, "n": n, "edges": encode(edges),
        "external": list(map(str, external)), "u": list(map(str, u)),
        "v": list(map(str, v)), "i": list(map(str, i)), "power": str(power),
        "cycles": basis, "other_u": list(map(str, other_u)),
        "delta": list(map(str, delta)), "surplus": str(perturbed - power),
        "effective": all_pairs(inverse, n), "trees": str(det),
        "port": [0, n - 1], "rayleigh": rayleigh,
    }


def networks():
    for family, n, pairs in families():
        if family == "multiport":
            external = [Q(2, 3), Q(-2, 3), Q(5, 4), Q(-5, 4),
                        Q(7, 2), Q(-7, 2), Q(0), Q(0)]
        else:
            external = [Q(1)] + [Q(0)] * (n - 2) + [Q(-1)]
        unit = [(a, b, Q(1)) for a, b in pairs]
        weighted = [(a, b, Q(e + 2, e % 4 + 3)) for e, (a, b) in enumerate(pairs)]
        yield certificate(family + "-unit", n, unit, external)
        yield certificate(family + "-rational", n, weighted, external)


def stars():
    cases = [
        ("equal", 3, [Q(1)] * 3, []),
        ("unequal", 3, [Q(3, 2), Q(4, 3), Q(7, 5)], []),
        ("embedded", 5, [Q(2), Q(3), Q(4)],
         [(0, 3, Q(5)), (1, 3, Q(1, 4)), (2, 4, Q(5, 2)), (4, 3, Q(9))]),
        ("bridge", 6, [Q(1, 7), Q(11, 2), Q(9, 5)],
         [(1, 0, Q(3)), (0, 3, Q(1)), (3, 5, Q(4)), (3, 4, Q(2)),
          (1, 4, Q(3, 4)), (4, 5, Q(1, 3)), (2, 5, Q(3, 2))]),
    ]
    for name, n, arms, rest in cases:
        star = rest + [(k, n, r) for k, r in enumerate(arms)]
        inverse, _ = grounded_inverse(n + 1, star)
        products = sum(a * b for a, b in combinations(arms, 2))
        triangle = [products / r for r in reversed(arms)]
        yield {
            "name": name, "n": n, "arms": list(map(str, arms)), "rest": encode(rest),
            "triangle": list(map(str, triangle)), "effective": all_pairs(inverse, n),
        }
