"""Exact rational arithmetic helpers.  Standard library only; shares no code with the
package, so agreement with it is an independent check."""
from fractions import Fraction as Q
from itertools import combinations
from math import comb


def matmul(a, b):
    bt = list(zip(*b))
    return [[sum((x * y for x, y in zip(r, c)), Q(0)) for c in bt] for r in a]


def eye(n):
    return [[Q(int(i == j)) for j in range(n)] for i in range(n)]


def sub(m, rows, cols):
    return [[m[i][j] for j in cols] for i in rows]


def eliminate(a, rhs=None):
    """(det, rank, solution of a x = rhs or None) by fraction Gaussian elimination."""
    n = len(a)
    m = [list(r) + (list(rhs[i]) if rhs else []) for i, r in enumerate(a)]
    det, rank = Q(1), 0
    for c in range(n):
        p = next((r for r in range(rank, n) if m[r][c] != 0), None)
        if p is None:
            det = Q(0)
            continue
        if p != rank:
            m[p], m[rank] = m[rank], m[p]
            det = -det
        det *= m[rank][c]
        inv = 1 / m[rank][c]
        m[rank] = [v * inv for v in m[rank]]
        for r in range(n):
            if r != rank and m[r][c] != 0:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[rank])]
        rank += 1
    if rhs is None or rank < n:
        return det, rank, None
    return det, rank, [r[n:] for r in m]


def det(a):
    return eliminate(a)[0] if a else Q(1)


def solve(a, rhs):
    x = eliminate(a, rhs)[2]
    if x is None:
        raise ZeroDivisionError("singular system")
    return x


def components(n, lines):
    root = list(range(n))

    def find(v):
        while root[v] != v:
            v = root[v]
        return v
    for a, b in lines:
        root[find(a)] = find(b)
    return sum(root[v] == v for v in range(n))


def tree_weight(n, lines, w):
    """Weighted spanning-tree count by listing every (n-1)-line subset."""
    total = Q(0)
    for t in combinations(range(len(lines)), n - 1):
        if components(n, [lines[e] for e in t]) == 1:
            p = Q(1)
            for e in t:
                p *= w[e]
            total += p
    return total


def laplacian(n, lines, w):
    m = [[Q(0)] * n for _ in range(n)]
    for (a, b), c in zip(lines, w):
        m[a][a] += c
        m[b][b] += c
        m[a][b] -= c
        m[b][a] -= c
    return m


class RationalGrid:
    """Grounded-inverse DC model over the rationals."""

    def __init__(self, n, lines, b, p):
        self.n, self.lines, self.b, self.p = n, lines, b, p
        g = solve(sub(laplacian(n, lines, b), range(1, n), range(1, n)), eye(n - 1))
        self.x = [[Q(0)] * n] + [[Q(0)] + r for r in g]
        d = [[self.x[i][v] - self.x[j][v] for v in range(n)] for i, j in lines]
        # t[e][s] = b_e (B^T L^+ B)_es; similar to the projector Pi.
        self.t = [[b[e] * (d[e][i] - d[e][j]) for i, j in lines] for e in range(len(lines))]
        self.f = [b[e] * sum((d[e][v] * p[v] for v in range(n)), Q(0)) for e in range(len(lines))]

    def m_s(self, s):
        return [[Q(int(i == j)) - self.t[i][j] for j in s] for i in s]

    def schur_flows(self, s):
        y = [r[0] for r in solve(self.m_s(s), [[self.f[i]] for i in s])]
        f = [self.f[e] + sum((self.t[e][i] * v for i, v in zip(s, y)), Q(0))
             for e in range(len(self.lines))]
        return [Q(0) if e in s else v for e, v in enumerate(f)]

    def direct_flows(self, s):
        """Rebuild and solve the grid without the lines in s."""
        w = [Q(0) if e in s else c for e, c in enumerate(self.b)]
        lap = sub(laplacian(self.n, self.lines, w), range(1, self.n), range(1, self.n))
        th = [Q(0)] + [r[0] for r in solve(lap, [[v] for v in self.p[1:]])]
        return [w[e] * (th[i] - th[j]) for e, (i, j) in enumerate(self.lines)]


def elementary_by_listing(gram, w, k):
    """Sum over k-subsets of w_S det(gram_SS), by listing them, and per-line shares."""
    total, share = Q(0), [Q(0)] * len(w)
    for s in combinations(range(len(w)), k):
        v = det(sub(gram, s, s))
        for e in s:
            v *= w[e]
        total += v
        for e in s:
            share[e] += v
    return total, share


def charpoly_coeffs(m):
    """e_0..e_n of a square matrix from det(I + x M) at n+1 points (Lagrange)."""
    n = len(m)
    xs = [Q(i) for i in range(n + 1)]
    ys = [det([[Q(int(i == j)) + x * m[i][j] for j in range(n)] for i in range(n)]) for x in xs]
    out = [Q(0)] * (n + 1)
    for i, yi in enumerate(ys):
        poly, den = [Q(1)], Q(1)
        for j, xj in enumerate(xs):
            if j != i:
                poly = [a - xj * b for a, b in zip([Q(0)] + poly, poly + [Q(0)])]
                den *= xs[i] - xj
        out = [o + yi * c / den for o, c in zip(out, poly)]
    return out


binomial = comb


def main():
    """Check the oracle against hand-computed values on a unit-weight triangle."""
    lines = [(0, 1), (1, 2), (0, 2)]
    weights = [Q(1)] * 3
    grid = RationalGrid(3, lines, weights, [Q(1), Q(0), Q(-1)])
    surviving = [Q(1), Q(1), Q(0)]
    checks = {
        "base flows split in a 2:1 ratio": grid.f == [Q(1, 3), Q(1, 3), Q(2, 3)],
        "direct outage solve leaves one path": grid.direct_flows([2]) == surviving,
        "Schur update gives the same exact flows": grid.schur_flows([2]) == surviving,
        "one outage leaves one of three weighted trees":
            det(grid.m_s([2])) == 1 / tree_weight(3, lines, weights) == Q(1, 3),
        "two outages leave a singular Schur complement": det(grid.m_s([0, 2])) == 0,
    }
    for name, ok in checks.items():
        print(f"{'ok' if ok else 'FAIL'}   {name}")
    print(f"{sum(checks.values())} of {len(checks)} checks passed")
    return 0 if all(checks.values()) else 1


if __name__ == "__main__":
    raise SystemExit(main())
