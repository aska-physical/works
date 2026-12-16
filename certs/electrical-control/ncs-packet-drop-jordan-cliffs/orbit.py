"""Rational Hill propagation, intermittent state fixes and covariance telemetry."""
import json
import math
import random
import struct
from fractions import Fraction as Q


def check(condition, name):
    if not condition:
        raise RuntimeError(name)


def identity(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return list(zip(*a, strict=True))


def product(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(row, col, strict=True)) for col in cols] for row in a]


def congruence(a, p):
    return product(product(a, p), transpose(a))


def inverse(a, positive=False):
    # An invertible matrix with nonzero leading minors suffices here.
    n = len(a)
    aug = [list(row)+e for row, e in zip(a, identity(n), strict=True)]
    for i, row in enumerate(aug):
        pivot = row[i]
        if positive and pivot <= 0:
            return None
        check(pivot != 0, "zero pivot")
        aug[i] = [x/pivot for x in row]
        for j, other in enumerate(aug):
            if i != j and other[i]:
                aug[j] = [x-other[i]*y for x, y in zip(other, aug[i], strict=True)]
    return [r[n:] for r in aug]


def transition():
    a = [[0, 0, 0, 1, 0, 0], [0, 0, 0, 0, 1, 0], [0, 0, 0, 0, 0, 1],
         [3, 0, 0, 0, 2, 0], [0, 0, 0, -2, 0, 0], [0, 0, -1, 0, 0, 0]]
    def side(sign):
        return [[x+sign*Q(a[i][j], 16) for j, x in enumerate(row)]
                for i, row in enumerate(identity(6))]
    f = product(inverse(side(-1)), side(1))
    check(product(side(-1), f) == side(1), "midpoint")
    jacobi = identity(6)
    jacobi[0][0], jacobi[1][1] = -3, 0
    check(congruence(transpose(f), jacobi) == jacobi, "Hill integral")
    return f


def fix(i):
    v = [i+2, 2*i+5, 7+i % 5]
    scale = (1-Q(1, 2**26))/sum(x*x for x in v)
    c = identity(6)
    for j in range(3):
        for k in range(3):
            c[j][k] -= scale*v[j]*v[k]
        c[3+j][3+j] = Q(1, 64*2**j)
    return c


def axes(c):
    # Symmetric Jacobi rotations in binary64. Only the encoded factor is quantised.
    n = len(c)
    a = [list(map(float, row)) for row in c]
    v = [list(map(float, row)) for row in identity(n)]
    pairs = [(i, j) for i in range(n) for j in range(i)]
    for _ in range(100*n):
        i, j = max(pairs, key=lambda ij: abs(a[ij[0]][ij[1]]))
        b = a[i][j]
        if abs(b) < 1e-19:
            break
        tau = (a[j][j]-a[i][i])/(2*b)
        t = math.copysign(1.0, tau)/(abs(tau)+math.sqrt(1+tau*tau))
        cs = 1/math.sqrt(1+t*t)
        sn = t*cs
        a[i][i] -= t*b
        a[j][j] += t*b
        a[i][j] = a[j][i] = 0.0
        for k in range(n):
            if k not in (i, j):
                x, y = a[k][i], a[k][j]
                a[k][i] = a[i][k] = cs*x-sn*y
                a[k][j] = a[j][k] = sn*x+cs*y
            x, y = v[k][i], v[k][j]
            v[k][i], v[k][j] = cs*x-sn*y, sn*x+cs*y
    root = [[v[i][j]*math.sqrt(a[j][j]) for j in range(n)] for i in range(n)]
    restored = product(root, transpose(root))
    check(max(abs(restored[i][j]-float(c[i][j])) for i in range(n)
              for j in range(n)) < 1e-11, "principal axes residual")
    return root


def encode(a, fmt):
    codec = struct.Struct(">"+fmt)
    return [[Q(codec.unpack(codec.pack(float(x)))[0]) for x in r] for r in a]


def trace_product(a, b):
    return sum(x*y for u, v in zip(a, transpose(b), strict=True) for x, y in zip(u, v, strict=True))


def costs(c):
    n = len(c)
    ref = inverse(c, positive=True)
    check(ref is not None and product(ref, c) == identity(n), "reference positivity")
    root = axes(c)
    for fmt, bits in (("e", 11), ("f", 24)):
        def loss(s, inv):
            result = (trace_product(ref, s)+trace_product(inv, c))/n-2
            check(result >= 0, "relative distortion")
            return float(result)
        raw = encode(c, fmt)
        inv = inverse(raw, positive=True)
        failed = int(inv is None)
        repaired = raw
        # Add a common power of two starting at one ulp of the largest diagonal.
        step = Q(2)**(math.frexp(float(max(c[i][i] for i in range(n))))[1]-bits)
        for _ in range(8):
            if inv is not None:
                break
            repaired = encode([[x+step*(i == j) for j, x in enumerate(r)]
                               for i, r in enumerate(raw)], fmt)
            inv = inverse(repaired, positive=True)
            step *= 2
        factor = encode(root, fmt)
        factored = product(factor, transpose(factor))
        finv = inverse(factored, positive=True)
        check(inv is not None and finv is not None, "storage positivity")
        yield [failed, loss(repaired, inv), loss(factored, finv)]


def check_renewal(f, rates):
    start = fix(0)
    for p in rates:
        mixed = start
        states = [start]
        for t in range(1, 5):
            states.append(congruence(f, states[-1]))
            prior = congruence(f, mixed)
            mixed = [[(1-p)*x+p*y for x, y in zip(a, b, strict=True)]
                     for a, b in zip(start, prior, strict=True)]
            law = [(1-p)*p**a for a in range(t)]+[p**t]
            for i in range(6):
                for j in range(6):
                    check(mixed[i][j] == sum(w*c[i][j] for w, c in zip(law, states, strict=True)),
                          "renewal covariance")


def experiment():
    horizon = 12
    f = transition()
    rates = [Q(i, 8) for i in range(5)]
    check_renewal(f, rates)
    # The final error covariance depends only on the run of losses after the last fix.
    hist = {p: [0]*(horizon+1) for p in rates}
    for seed in range(53001, 53021):
        rng = random.Random(seed)
        for _ in range(512):
            path = [rng.randrange(8) for _ in range(horizon)]
            for p in rates:
                age = 0
                for draw in reversed(path):
                    if draw >= p*8:
                        break
                    age += 1
                hist[p][age] += 1
    result = {}
    for n in (3, 6):
        table = []
        for i in range(20):
            c = fix(i)
            row = []
            for age in range(horizon+1):
                marginal = [r[:n] for r in c[:n]]
                row.append(list(costs(marginal)))
                c = congruence(f, c)
            table.append(row)
        for j, fmt in enumerate(("FP16", "FP32")):
            values = {}
            for p in rates:
                law = [(1-p)*p**a for a in range(horizon)]+[p**horizon]
                check(sum(law) == 1 and sum(hist[p]) == 10240, "age law")
                def average(weights):
                    results = []
                    for k in range(3):
                        total = math.fsum(float(w)*row[a][j][k] for row in table
                                          for a, w in enumerate(weights))
                        results.append(float(f"{total/len(table):.7g}"))
                    return results
                values[str(p)] = [average(law), average([Q(x, 10240) for x in hist[p]])]
            result[f"{n}_{fmt}"] = values
    return result


if __name__ == "__main__":
    print(json.dumps(experiment(), sort_keys=True, indent=2))
