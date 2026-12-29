"""Reproducible numerical observations, separated from algebraic signs."""
from collections import Counter
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from random import Random
from importlib.util import spec_from_file_location, module_from_spec
import json

import numpy as np
import scipy.linalg as la

spec = spec_from_file_location("operators", Path(__file__).with_name("operators.py"))
op = module_from_spec(spec)
spec.loader.exec_module(op)

FORMATS = {11: np.float16, 24: np.float32, 53: np.float64}
TWO = F(2)


def ieee(a, p):
    # All input numbers are already exact lattice points.
    return np.array(a, dtype=FORMATS[p])


def rational(a):
    return [[F(float(y)) for y in row] for row in a]


def potrf(a):
    routine = la.get_lapack_funcs("potrf", (a,))
    return routine(a, lower=True)[1] == 0


def half_chol(a):
    """Unblocked column loop with each scalar operation in binary16."""
    b = a.copy()
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        for j in range(len(a)):
            for i in range(j, len(a)):
                s = a[i, j]
                for k in range(j):
                    s -= b[i, k]*b[j, k]
                if i == j:
                    if not s > 0:
                        return False
                    b[i, j] = np.sqrt(s)
                else:
                    b[i, j] = s/b[j, j]
    return bool(np.isfinite(b).all())


def observe(count, a, physical, stored):
    eig = la.eigvalsh(a.astype(np.result_type(a, np.float32)), driver="evd", lower=True)[0] > 0
    chol = potrf(a)
    count["trials"] += 1
    for label, ok in (("storage", stored), ("chol", chol), ("eig", eig)):
        count[label+"_alarm"] += int(physical and not ok)
        count[label+"_miss"] += int(not physical and ok)
        if label != "storage":
            count[label+"_vs_storage"] += int(ok != stored)
    if a.dtype == np.float16:
        ok = half_chol(a)
        count["half_alarm"] += int(physical and not ok)
        count["half_miss"] += int(not physical and ok)


# Endpoints in MATPOWER case14, case_ieee30, case57 branch order (one based).
EDGES = {int(k): v for k, v in json.loads(Path(__file__).with_name("incidence.json").read_bytes()).items()}


def graph(n, seed):
    g = [[0]*n for _ in range(n)]
    rng = Random(seed)
    for edge in EDGES[n].split():
        i, j = [int(s)-1 for s in edge.split("-")]
        w = rng.randint(1, 7)
        g[i][j] -= w
        g[j][i] -= w
        g[i][i] += w
        g[j][j] += w
    return [row[1:] for row in g[1:]]


def transform(seed, n):
    r = Random(seed)
    q = op.frame([r.randint(-1000, 1000) for _ in range(4)])
    lam = [F(1), F(1, 32), F(0)]
    if n == 6:
        q = [[a*x for a in pair for x in row] for pair in
             [(F(4, 5), F(-3, 5)), (F(3, 5), F(4, 5))] for row in q]
        lam += [F(1, 2), F(1, 8), F(1, 16)]
    return q, lam


def grid_solve(g, p):
    """Store first. Half uses a single-precision solve then rounds the solution.
    Mirror the lower triangle after subtraction, as in lower POTRF.
    """
    m = ieee(g, p)
    a, b = m[:-2, :-2], m[:-2, -2:]
    # Use the LU driver to avoid a Cholesky assumption in assembly.
    _, _, y, info = la.get_lapack_funcs("gesv", (a,))(a, b)
    if info:
        raise ArithmeticError("failed interior solve")
    z = b.T @ y.astype(m.dtype)
    return np.tril(z)+np.tril(z, -1).T


def grids(p):
    counts = {s: Counter() for s in ("full", "reduced", "assembled")}
    data = []
    for n in (14, 30, 57):
        for seed in range(7001, 7021):
            g = graph(n, seed)
            a, b, c = op.kron(g)
            t, fm, fs = op.cuts(a, b, c, p)
            conductance = g[-1][-1]-t
            product = grid_solve(g, p)
            u = TWO**(op.exponent(t)-p)
            if not 0 < u < conductance/2:
                raise ArithmeticError("fold neighbourhood")
            data.append([n, seed, str(t), str(fm-t), str(fs-t)])
            for dx in (-conductance/4, -u/8, F(0), u/8, conductance/4):
                h = t+dx
                m = [row[:] for row in g]
                m[-1][-1] = op.rn(h, p)
                s = op.storage([[a, -b], [-b, h-c]], p)
                physical = dx > 0
                m_ok = m[-1][-1] > t
                s_ok = op.pd(s)
                if h != fm and (h > fm) != m_ok:
                    raise ArithmeticError("full cut")
                if h != fs and (h > fs) != s_ok:
                    raise ArithmeticError("reduced cut")
                z = ieee(m, p)
                y = z[-2:, -2:]-product
                observe(counts["full"], z, physical, m_ok)
                observe(counts["reduced"], ieee(s, p), physical, s_ok)
                observe(counts["assembled"], y, physical, op.pd(rational(y)))
                counts["full"]["only_full_correct"] += int(m_ok == physical != s_ok)
                counts["full"]["only_reduced_correct"] += int(s_ok == physical != m_ok)
    return dict(counts=counts, cuts=data)


def good(a, p):
    arr = ieee(a, p)
    return op.pd(a) and potrf(arr) and (p != 11 or half_chol(arr))


def repair(cov, p):
    """First exact PD shift and first joint PD + solver shift.
    Distinguish the infimum, its inclusion and the least safe machine shift.
    """
    eye = [[int(i == j) for j in range(len(cov))] for i in range(len(cov))]
    exact = joint = None
    for x, tie, after, end in op.cells(cov, eye, p, F(0), 1):
        for included, y in ((1, tie), (0, after)):
            if exact is None and op.pd(y):
                exact = (str(x), included)
            if good(y, p):
                if joint is None:
                    joint = (str(x), included)
                z = op.rn(x, p)
                if included:
                    if z == x:
                        return exact, joint, z, y
                else:
                    if z <= x:
                        z = op.adjacent(z, 1, p)
                    if z < end:
                        return exact, joint, z, y
    raise ArithmeticError("unreachable")


def bias(true, inv_true, model, v, x):
    """Exact ratio on radial probe, rational outward bounds in all directions."""
    inv = op.inverse(model)
    ratio = x*op.mul([v], op.mul(inv, [[s] for s in v]))[0][0]

    def eta(a, b):
        e = op.mul(a, b)
        for i, row in enumerate(e):
            row[i] -= 1
        t = sum(y*e[j][i] for i, row in enumerate(e) for j, y in enumerate(row))
        scale = 10**20
        return F(isqrt(t.numerator*scale**2//t.denominator)+1, scale)

    lo, hi = 1/(1+eta(inv_true, model)), 1+eta(inv, true)
    if not lo <= ratio <= hi:
        raise ArithmeticError("Rayleigh ratio")
    return [str(t) for t in (ratio, lo, hi)]


def orbit(p, n):
    summary = Counter()
    boundaries, rows = [], []
    for seed in range(91001, 91021):
        q, lam = transform(seed, n)
        k, tie, losses, returns = op.onset(q, lam, p)
        boundaries.append([seed, str(k), tie, losses, returns])
        bucket = ("never" if k is None else "early" if k <= 2**p else
                  "window" if k <= 2**(p+1) else "late")
        summary[bucket] += 1
        summary["recoveries"] += returns
        v = [row[2] for row in q]
        frame = op.storage(q, p)
        for x in (F(1, 10**6), F(1, 10**12), TWO**(-p-1), TWO**(-p-5)):
            lam[2] = x
            true = op.covariance(q, lam)
            inv_true = op.covariance(q, [1/t for t in lam])
            raw = op.storage(true, p)
            arr = ieee(raw, p)
            ok = op.pd(raw)
            observe(summary, arr, True, ok)
            # Additional native assembly. Mirror the triangle actually used.
            rot = ieee(frame, p)
            vals = ieee([op.rn(t, p) for t in lam], p)
            prod = (rot*vals) @ rot.T
            native = np.tril(prod)+np.tril(prod, -1).T
            summary["assembly_loss"] += int(not op.pd(rational(native)))
            summary["assembly_chol"] += int(not potrf(native))
            try:
                d2 = op.mul([v], op.mul(op.inverse(raw), [[s] for s in v]))[0][0]
                summary["negative"] += int(d2 < 0)
            except ZeroDivisionError:
                d2 = None
                summary["singular"] += 1
            pure, joint, delta, shifted = repair(true, p)
            check = op.storage([[a+(i == j)*delta for j, a in enumerate(row)]
                                for i, row in enumerate(true)], p)
            if check != shifted or not good(check, p):
                raise ArithmeticError("shift replay")
            summary["joint_later"] += int(pure != joint)
            summary["shifted"] += int(delta > 0)
            # Factor model. The principal frame loses exact orthogonality.
            sigma = [op.root(t, p) for t in lam]
            factored = op.covariance(frame, [s*s for s in sigma])
            if not op.pd(factored):
                raise ArithmeticError("singular retained factor")
            _, _, sol, info = la.get_lapack_funcs("gesv", (rot,))(rot, ieee(v, p))
            if info:
                raise ArithmeticError("frame solve")
            scaled = sol/ieee(sigma, p).astype(sol.dtype)
            if not np.isfinite(scaled @ scaled):
                raise ArithmeticError("factor range")
            rows.append([seed, str(x), int(ok), int(potrf(arr)), str(d2), pure, joint, str(delta),
                         bias(true, inv_true, shifted, v, x), bias(true, inv_true, factored, v, x)])
    return dict(counts=summary, onsets=boundaries, probes=rows)


def native_step(h, d, method, p):
    """Rounded operations for k=1, midpoint used at h=1 only."""
    f = FORMATS[p]
    h, d = f(h), f(d)
    if method == "midpoint":
        den = f(5)+f(2)*d
        return np.array([[f(3)+f(2)*d, f(4)], [-f(4), f(3)-f(2)*d]], dtype=f)/den
    z = h*np.array([[0, 1], [-1, -d]], dtype=f)
    eye = np.eye(2, dtype=f)
    r = eye
    for j in range(4 if method == "rk4" else 1, 0, -1):
        r = eye + (z @ r)/f(j)
    return r


def damping_events(p):
    """All ties of the once-rounded midpoint map in 0 <= d <= 32u."""
    end = 32*TWO**-p
    events = {F(0), end}
    # Three different entries (a + b*d)/(5 + 2*d), including |off-diagonal|.
    for a, b in ((3, 2), (3, -2), (4, 0)):
        left, right = sorted([F(a, 5), (a+b*end)/(5+2*end)])
        v = op.rn(left, p)
        while v <= right:
            w = op.adjacent(v, 1, p)
            m = (v+w)/2
            if left < m < right:
                events.add((a-5*m)/(2*m-b))
            v = w
    cuts = sorted(events, reverse=True)
    changes = []
    previous = True
    for x, y in zip(cuts, cuts[1:]):
        for included, d in ((1, x), (0, (x+y)/2)):
            ok = op.jordan_test(op.storage(op.step(F(1), d, F(1), "midpoint"), p))
            if ok != previous:
                changes.append([str(x), included, int(ok)])
            previous = ok
    return changes


def swings(p):
    u = TWO**-p
    out = dict(midpoint_events=damping_events(p))
    for method in ("euler", "rk4", "midpoint"):
        if method == "midpoint":
            samples = [(F(1), i*u/8) for i in range(1, 257)]
        else:
            # First noncontracting step on the representable real-axis grid.
            low, high = F(1), F(3)
            while op.adjacent(low, 1, p) < high:
                h = op.rn((low+high)/2, p)
                if op.jordan_test(op.step(h, F(2), F(1), method)):
                    low = h
                else:
                    high = h
            out[method+"_bracket"] = [str(low), str(high)]
            h = high
            for _ in range(16):
                h = op.adjacent(h, -1, p)
            samples = []
            for _ in range(33):
                samples.append((h, F(2)))
                h = op.adjacent(h, 1, p)
        results = [[], [], []]
        for h, d in samples:
            ideal = op.step(h, d, F(1), method)
            once = op.storage(ideal, p)
            actual = rational(native_step(h, d, method, p))
            for row, r in zip(results, [ideal, once, actual]):
                row.append("1" if op.jordan_test(r) else "0")
        out[method] = ["".join(row) for row in results]
    return out


def solver_cut(a, offset, t, p):
    """Adjacent failing/passing last diagonals on one fixed POTRF path."""
    y = op.rn(t-offset, p)
    z = ieee(a, p)

    def passed(v):
        z[-1, -1] = float(v)
        return potrf(z)

    initial = passed(y)
    for _ in range(4096):
        w = op.adjacent(y, -1 if initial else 1, p)
        if passed(w) != initial:
            return offset+(y+w)/2
        y = w
    raise ArithmeticError("missing Cholesky bracket")


def solver_ladder(p):
    rows = []
    for n in (14, 30, 57):
        for seed in range(7001, 7021):
            g = graph(n, seed)
            a, b, c = op.kron(g)
            t, fm, fs = op.cuts(a, b, c, p)
            dm = solver_cut(g, F(0), t, p)
            ds = solver_cut(op.storage([[a, -b], [-b, t-c]], p), c, t, p)
            rows.append([n, seed, str(dm-t), str(ds-t), str(dm-fm), str(ds-fs)])
    return rows


def synthetic(p):
    out = []
    for i in (1, 2):
        m = 2*i+1
        a, b, c = op.kron([[5, -i, -i], [-i, m, -1], [-i, -1, 0]])
        t, f, s = op.cuts(a, b, c, p)
        answers = []
        for dx in (-1, 1):
            h = t+dx*TWO**(-p-5)
            for y in ([[5, -i, -i], [-i, m, -1], [-i, -1, h]], [[a, -b], [-b, h-c]]):
                r = op.storage(y, p)
                z = ieee(r, p)
                answers.append([int(op.pd(r)), int(potrf(z)),
                                int(la.eigvalsh(z.astype(np.result_type(z, np.float32)),
                                                driver="evd")[0] > 0)])
        out.append([i, str(t), str((f-t)*2**p), str((s-t)*2**p), answers])
    return out


def main():
    panel = {}
    for p in FORMATS:
        panel[p] = dict(grid=grids(p), ladder=solver_ladder(p), synthetic=synthetic(p),
                        swing=swings(p), pos=orbit(p, 3), state=orbit(p, 6))
    print(json.dumps(panel, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
