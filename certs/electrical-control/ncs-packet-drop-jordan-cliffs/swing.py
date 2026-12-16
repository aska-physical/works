"""Two retained swing machines with shared packet masks and rewired controls."""
import itertools
import json
import math
import random
import struct
from fractions import Fraction as Q
from pathlib import Path

HALF = struct.Struct(">e")
RATES = (0, 1, 2, 3, 4)  # eighths
STEPS = 24


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def connected(n, edges):
    adj = [[] for _ in range(n+1)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    seen = {1}
    stack = [1]
    while stack:
        for v in adj[stack.pop()]:
            if v not in seen:
                seen.add(v)
                stack.append(v)
    return len(seen) == n


def degrees(n, edges):
    return [sum(v in edge for edge in edges) for v in range(1, n+1)]


def rewire(n, edges, rng):
    result = edges.copy()
    accepted = 0
    for _ in range(40*len(edges)):
        i, j = rng.sample(range(len(edges)), 2)
        (u, v), (x, y) = result[i], result[j]
        if len({u, v, x, y}) != 4:
            continue
        if rng.randrange(2):
            x, y = y, x
        trial = result.copy()
        trial[i], trial[j] = (u, x), (v, y)
        if connected(n, trial):
            result = trial
            accepted += 1
            if accepted == 2*len(edges):
                break
    check(accepted == 2*len(edges) and degrees(n, result) == degrees(n, edges)
          and sorted(map(sorted, result)) != sorted(map(sorted, edges)), "topology match")
    return result


def kron_weight(n, edges, weights):
    # Eliminate zero-injection vertices by positive star-mesh updates.
    adj = {i: {} for i in range(1, n+1)}
    def link(i, j, w):
        adj[i][j] = adj[j][i] = adj[i].get(j, Q(0))+w
    for (i, j), w in zip(edges, weights, strict=True):
        link(i, j, w)
    history = []
    while len(adj) > 2:
        v = min((i for i in adj if i not in (1, n)), key=lambda i: len(adj[i]))
        links = list(adj.pop(v).items())
        total = sum(w for _, w in links)
        history.append((v, links, total))
        for a, (i, x) in enumerate(links):
            del adj[i][v]
            for j, y in links[:a]:
                link(i, j, x*y/total)
    g = adj[1][n]
    potential = {1: Q(1), n: Q(0)}
    for v, links, total in reversed(history):
        potential[v] = sum(w*potential[i] for i, w in links)/total
    flow = [Q(0)]*(n+1)
    for (i, j), w in zip(edges, weights, strict=True):
        current = w*(potential[i]-potential[j])
        flow[i] += current
        flow[j] -= current
    check(g > 0 and flow[1:] == [g]+[0]*(n-2)+[-g], "harmonic extension")
    return g


def networks():
    data = json.loads(Path(__file__).with_name("incidence.json").read_text())
    for n, count in ((14, 20), (30, 41), (57, 80)):
        edges = [tuple(map(int, e.split("-"))) for e in data[str(n)].split()]
        check(len(edges) == count and connected(n, edges), "incidence")
        for seed in range(7001, 7021):
            rng = random.Random(seed)
            weights = [rng.randint(1, 7) for _ in edges]
            null = rewire(n, edges, random.Random(20000+seed))
            for name, graph in (("case", edges), ("null", null)):
                yield n, name, seed, kron_weight(n, graph, weights)


def ideal(f, p, s, steps=STEPS):
    # Triangular covariance recurrence on (e^2, e*y, y^2), clearing denominators.
    h = 1-f
    mean = f-(1-p)*s
    r = p*f*f+(1-p)*(f-s)**2
    coeffs = (f*f, 2*f*h, h*h, f*mean, h*mean, r)
    base = math.lcm(*(v.denominator for v in coeffs))
    a, b, c, d, j, k = [int(v*base) for v in coeffs]
    x, y, z, den, total = 0, 0, 1, 1, 0
    for _ in range(steps):
        x, y, z = a*x+b*y+c*z, d*y+j*z, k*z
        den *= base
        total = total*base + 2*x-2*y+z
    return max(r, f*f), Q(total, den*steps)


def enumerate_swing(g, p, s):
    # Work directly in the physical angle and velocity coordinates.
    total = Q(0)
    for path in itertools.product((0, 1), repeat=4):
        theta, v, cost, prob = Q(0), Q(1), Q(0), Q(1)
        for hit in path:
            prob *= 1-p if hit else p
            a = -g*g*theta-2*g*v
            theta, v = theta+v/8, v+a/8-hit*s*(v+g*theta)
            cost += (g*theta)**2+v*v
        total += prob*cost
    return total/4


def masks():
    paths = []
    for seed in range(31001, 31021):
        rng = random.Random(seed)
        paths.append([[rng.randrange(8) for _ in range(STEPS)] for _ in range(8)])
    return paths


def energy(paths, rate, f, s, levels):
    total = 0.0
    h = 1-f
    for path in paths:
        e, y = 0.0, 1.0
        for draw in path:
            e = f*e+h*y
            if draw < rate:
                y *= f
            else:
                if levels:
                    code = min(levels, max(-levels, round(y*levels/2)))
                    measured = code*2/levels
                else:
                    measured = HALF.unpack(HALF.pack(y))[0]
                y = f*y-s*measured
            total += e*e+(y-e)**2
    return total/(STEPS*len(paths))


def panel():
    paths = masks()
    check(kron_weight(3, [(1, 2), (2, 3), (1, 3)], [2, 3, 1]) == Q(11, 5),
          "parallel and series reduction")
    groups = {}
    for n, name, seed, g in networks():
        group = groups.setdefault(f"{n}_{name}", {})
        f = 1-g/8
        check(0 < f < 1, "open pole")
        if seed == 7001:
            group["first_g"] = str(g)
        for rate in RATES:
            p = Q(rate, 8)
            row = group.setdefault(str(p), dict(unstable=[0]*3, ideal=[0.0]*3,
                                                measured=[[0.0]*20 for _ in range(9)]))
            for i, s in enumerate((1/(1-p), Q(1), f)):
                rho, cost = ideal(f, p, s)
                if seed == 7001 and rate == 3:
                    check(ideal(f, p, s, 4)[1] == enumerate_swing(g, p, s), "swing paths")
                check(rho >= f*f and (i != 2 or rho == f*f), "minimax")
                if i == 0:
                    check((rho < 1) == (p < (1-(f-1)**2)/(2-(f-1)**2)), "drop threshold")
                row["unstable"][i] += rho >= 1
                row["ideal"][i] += float(cost)/20
                for j, levels in enumerate((0, 127, 7)):
                    column = row["measured"][3*j+i]
                    for m, batch in enumerate(paths):
                        column[m] += energy(batch, rate, float(f), float(s), levels)/20
    for group in groups.values():
        for rate in RATES:
            row = group[str(Q(rate, 8))]
            samples = row.pop("measured")
            row["mean"] = [round(sum(col)/20, 8) for col in samples]
            row["se"] = [round(math.sqrt(sum((x-sum(col)/20)**2 for x in col)/380), 8)
                         for col in samples]
            row["ideal"] = [round(x, 8) for x in row["ideal"]]
            if rate == 0:
                check(all(col[0] == col[1] for col in samples)
                      and all(samples[j] == samples[j+1] for j in (0, 3, 6)), "paired control")
    return groups


if __name__ == "__main__":
    print(json.dumps(panel(), sort_keys=True, separators=(",", ":")))
