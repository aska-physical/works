"""Forward filtering and backward smoothing by rational Gauss-Jordan solves."""

from fractions import Fraction as F
import json
import sys


def eye(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(col) for col in zip(*a)]


def dot(a, b):
    cols = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def combine(a, b, sign=1):
    return [[x + sign*y for x, y in zip(row, other)] for row, other in zip(a, b)]


def inverse(a):
    n = len(a)
    work = [list(map(F, row)) + unit for row, unit in zip(a, eye(n))]
    for j in range(n):
        i = next(i for i in range(j, n) if work[i][j])
        work[i], work[j] = work[j], work[i]
        work[j] = [v / work[j][j] for v in work[j]]
        for i in range(n):
            if i != j:
                work[i] = [u - work[i][j]*v for u, v in zip(work[i], work[j])]
    return [row[n:] for row in work]


def leading(a):
    # Successive positive pivots multiply to the leading determinants.
    work = [list(map(F, row)) for row in a]
    result, product = [], F(1)
    for j, pivot_row in enumerate(work):
        product *= pivot_row[j]
        result.append(product)
        for i in range(j + 1, len(a)):
            scale = work[i][j] / pivot_row[j]
            work[i] = [x - scale*y for x, y in zip(work[i], pivot_row)]
    return result


def sandwich(b, a):
    return dot(dot(b, a), transpose(b))


def update(p, h, r):
    s = combine(sandwich(h, p), r)
    k = dot(dot(p, transpose(h)), inverse(s))
    post = dot(combine(eye(len(p)), dot(k, h), -1), p)
    return dict(P=p, S=s, K=k, posterior=post)


def covariance(n, seed):
    l = [[F(1 + seed % 3) if i == j else
          F((seed + 3*i + j) % 7 - 3, i+j+1) if i > j else F(0)
          for j in range(n)] for i in range(n)]
    return dot(l, transpose(l))


def measurement_cases():
    for n in range(1, 5):
        for m in range(1, 5):
            h = [[F((i+1)*(j+2) % 7 - 3, 1 + (i+j) % 3)
                  for j in range(n)] for i in range(m)]
            delta = [[F(2*i-j+1, 3+i+j) for j in range(m)] for i in range(n)]
            yield covariance(n, m), h, covariance(m, n), delta
    yield [[2, -1], [-1, 3]], [[0, 0]], [[1]], [[0], [0]]
    yield [[2, 1], [1, 2]], [[1, 2], [2, 4]], [[3, 1], [1, 2]], [[0, 0], [0, 1]]
    yield [[10, 1], [1, 10]], [[F(2049, 2048), 0]], [[F(1, 10**8)]], [[1], [0]]
    yield [[100000, 1], [1, 100000]], [[F(2097153, 2097152), 0]], [[F(1, 10**12)]], [[0], [1]]


def measurements():
    for p, h, r, delta in measurement_cases():
        out = update(p, h, r)
        post = out["posterior"]
        gain = combine(out["K"], delta)
        m = combine(eye(len(p)), dot(gain, h), -1)
        yield dict(out, H=h, R=r, delta=delta, leading=leading(post),
                   precision=inverse(post),
                   trace_drop=sum(p[i][i]-post[i][i] for i in range(len(p))),
                   perturbed=combine(sandwich(m, p), sandwich(gain, r)))


def trajectories():
    # Position/velocity, then constant acceleration, then two coupled axes.
    plants = [
        ([[1, 1], [0, 1]], [[1, 0]], 7),
        ([[1, 1, F(1, 2)], [0, 1, 1], [0, 0, 1]], [[1, 0, 0], [0, 0, 1]], 6),
        ([[1, 1, 0, 0], [-1, 0, F(1, 4), 0], [0, 0, 1, 1], [F(1, 4), 0, -1, 0]],
         [[1, 0, 1, 0], [0, 1, 0, -1]], 5),
    ]
    for a, h, length in plants:
        n, m = len(a), len(h)
        q = [[v / 16 for v in row] for row in covariance(n, 3)]
        r, p = covariance(m, 2), covariance(n, 1)
        x = [[F(i-1, 2)] for i in range(n)]
        steps = []
        for t in range(length):
            z = [[F((t*t+3*i) % 11-4, i+1)] for i in range(m)]
            out = update(p, h, r)
            innovation = combine(z, dot(h, x), -1)
            xf = combine(x, dot(out["K"], innovation))
            steps.append(dict(out, x=x, z=z, residual=innovation, filtered=xf))
            p = combine(sandwich(a, out["posterior"]), q)
            x = dot(a, xf)

        steps[-1].update(smooth=steps[-1]["posterior"], estimate=steps[-1]["filtered"])
        for t in reversed(range(length-1)):
            here, later = steps[t:t+2]
            c = dot(dot(here["posterior"], transpose(a)), inverse(later["P"]))
            diff = combine(later["smooth"], later["P"], -1)
            dx = combine(later["estimate"], later["x"], -1)
            here.update(C=c, smooth=combine(here["posterior"], sandwich(c, diff)),
                        estimate=combine(here["filtered"], dot(c, dx)))
        yield dict(A=a, Q=q, H=h, R=r, steps=steps)


def encode(item):
    if isinstance(item, dict):
        return {k: encode(v) for k, v in item.items()}
    if isinstance(item, list):
        return [encode(v) for v in item]
    return str(item)


if __name__ == "__main__":
    source = {"filter": measurements, "rts": trajectories}[sys.argv[1]]
    for case in source():
        print(json.dumps(encode(case), sort_keys=True, separators=(",", ":")))
