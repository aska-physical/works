"""Verification suite.  Exits non-zero on any failed check.

    python3 -I -B tests/verify_all.py                  # everything
    python3 -I -B tests/verify_all.py engine cascade   # selected sections

Standard output is deterministic, so runs in different interpreter modes can be
compared byte for byte.  Checks never use the assert statement and so are unaffected
by python -O.
"""
import os
import sys

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.dirname(HERE), HERE]

import random
import re
from fractions import Fraction as Q
from itertools import combinations
from math import comb, log, log2, prod

import numpy as np
from scipy.stats import chi2, ncx2

import exact
from gridschur_pmu import _native, cascade, contingency, grids, ieee_data
from gridschur_pmu import pmu_placement as pp, pushforward as pf

FAILED, COUNT = [], [0]


def check(name, ok, detail=""):
    COUNT[0] += 1
    if not ok:
        FAILED.append(name)
    print(f"{'ok  ' if ok else 'FAIL'} {name}" + (f"  [{detail}]" if detail else ""))


# -- exact rational oracle ---------------------------------------------------

def random_grid(rng):
    n = rng.randint(4, 6)
    lines = [(rng.randrange(v), v) for v in range(1, n)]
    while len(lines) < n + rng.randint(1, 4):
        a, b = rng.sample(range(n), 2)
        lines.append((a, b))                        # parallel lines allowed
    b = [Q(rng.randint(1, 30), rng.randint(1, 12)) for _ in lines]
    p = [Q(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(n - 1)]
    return exact.RationalGrid(n, lines, b, p + [-sum(p)])


def exact_outages(rng):
    ratio = corank = flows = energy = iff = True
    sets = cut = 0
    for _ in range(40):
        g = random_grid(rng)
        n, E = g.n, len(g.lines)
        trees = exact.tree_weight(n, g.lines, g.b)
        for k in (1, 2, 3):
            for s in combinations(range(E), k):
                sets += 1
                m = g.m_s(s)
                d, rank, _ = exact.eliminate(m)
                left = [e for e in range(E) if e not in s]
                parts = exact.components(n, [g.lines[e] for e in left])
                iff &= (d == 0) == (parts > 1)
                corank &= k - rank == parts - 1
                ratio &= d * trees == exact.tree_weight(n, [g.lines[e] for e in left],
                                                        [g.b[e] for e in left])
                if parts > 1:
                    cut += 1
                    continue
                new = g.schur_flows(s)
                flows &= new == g.direct_flows(s)
                y = exact.solve(m, [[g.f[e]] for e in s])
                rise = sum(v * v / g.b[e] for e, v in enumerate(new)) \
                    - sum(v * v / g.b[e] for e, v in enumerate(g.f))
                energy &= rise == sum(g.f[e] * y[q][0] / g.b[e] for q, e in enumerate(s))
    check("Q: det M_S = 0 exactly when the outage islands the grid", iff, f"{sets} outages, {cut} islanding")
    check("Q: corank M_S = number of islands - 1", corank)
    check("Q: det M_S = ratio of enumerated spanning-tree weights", ratio)
    check("Q: Schur flows = rebuilt-grid flows, zero error", flows)
    check("Q: rise of p^T theta = g_S^T M_S^-1 g_S", energy)
    g = random_grid(rng)
    s = next(s for s in combinations(range(len(g.lines)), 2)
             if exact.det(g.m_s(s)) != 0 and g.t[s[0]][s[1]] != 0 and g.f[s[0]] != 0)
    broken = [[v if i == j else Q(0) for j, v in enumerate(r)] for i, r in enumerate(g.m_s(s))]
    check("control: dropping the line-to-line coupling is detected",
          exact.det(broken) != exact.det(g.m_s(s)))


def exact_ieee14():
    """The compiled engine against the exact rational solution of IEEE-14."""
    grid = grids.ieee(14)
    lines = [(a - 1, b - 1) for a, b, *_ in ieee_data.BRANCH_14]
    # The rational grid uses the engine's own double inputs, converted without rounding.
    b = [Q(float(v)) for v in grid.b]
    p = [Q(float(v)) for v in grid.p]
    p[0] -= sum(p)
    g = exact.RationalGrid(14, lines, b, p)
    eng = contingency.OutageEngine(grid)
    worst, same = 0.0, True
    for k in (1, 2):
        sets = list(combinations(range(20), k))
        flows, sev, _ = eng.flows(sets)
        for q, s in enumerate(sets):
            cut = exact.det(g.m_s(s)) == 0
            same &= cut == (sev[q] < 0)
            if not cut:
                worst = max(worst, max(abs(float(Q(float(v)) - e))
                                       for v, e in zip(flows[q], g.schur_flows(s))))
    direct = all(g.schur_flows(s) == g.direct_flows(s) for s in [(0,), (1, 6), (2, 9), (15, 19)])
    check("Q: IEEE-14 all N-1 and N-2 islanding flags match", same, "210 outages")
    check("Q: IEEE-14 engine flows within 1e-14 pu of the exact rational flows", worst < 1e-14)
    check("Q: IEEE-14 exact Schur flows = exact rebuilt-grid flows", direct)


def exact_pushforward(rng):
    listed = shares = package = vanish = poly = True
    for _ in range(12):
        d, count = rng.randint(2, 4), 7
        u = [[Q(rng.randint(-5, 5), rng.randint(1, 4)) for _ in range(d)] for _ in range(count)]
        w = [Q(rng.randint(0, 7), rng.randint(1, 5)) for _ in range(count)]
        gram = exact.matmul(u, list(zip(*u)))
        wmat = [[sum(w[e] * u[e][i] * u[e][j] for e in range(count)) for j in range(d)] for i in range(d)]
        coeff = exact.charpoly_coeffs(wmat)
        uo, wo = np.array(u, dtype=object), np.array(w, dtype=object)
        for k in range(1, d + 1):
            total, share = exact.elementary_by_listing(gram, w, k)
            e, line = pf.tuple_sums(uo, wo, k)          # package code on Fractions
            poly &= coeff[k] == total
            listed &= e == total
            shares &= line.tolist() == share and sum(share) == k * total
            package &= all(isinstance(v, (Q, int)) for v in line)
        vanish &= exact.elementary_by_listing(gram, w, d + 1)[0] == 0
    check("Q: sum of weighted k-minors = [x^k] det(I + xW)", poly)
    check("Q: Faddeev-LeVerrier e_k(W) = listed sum, zero error", listed and package)
    check("Q: w_e u_e^T B_{k-1} u_e = listed per-line share, zero error", shares)
    check("Q: sums vanish for k > d", vanish)

    constant = loss = energy = True
    for _ in range(8):
        g = random_grid(rng)
        n, E = g.n, len(g.lines)
        ones = [Q(1)] * E
        w = [Q(rng.randint(1, 9), rng.randint(1, 4)) for _ in range(E)]
        m = g.m_s(range(E))
        for k in (1, 2, 3):
            constant &= exact.elementary_by_listing(g.t, ones, k)[0] == comb(n - 1, k)
            constant &= exact.elementary_by_listing(m, ones, k)[0] == comb(E - n + 1, k)
            # Bordering the cycle kernel with the flows adds det(M_S) * (energy rise).
            aug = [[m[i][j] + g.f[i] * g.f[j] / g.b[j] for j in range(E)] for i in range(E)]
            gain = exact.elementary_by_listing(aug, w, k)[0] - exact.elementary_by_listing(m, w, k)[0]
            want = Q(0)
            for s in combinations(range(E), k):
                ms = g.m_s(s)
                d = exact.det(ms)
                ws = Q(1)
                for e in s:
                    ws *= w[e]
                if d != 0:
                    y = exact.solve(ms, [[g.f[e]] for e in s])
                    want += ws * d * sum(g.f[e] * y[q][0] / g.b[e] for q, e in enumerate(s))
                else:
                    bordered = [[ms[i][j] + g.f[a] * g.f[c] / g.b[c] for j, c in enumerate(s)]
                                for i, a in enumerate(s)]
                    want += ws * exact.det(bordered)
            energy &= gain == want
            e = pf.elementary(w, k)
            without = [Q(0)] * E
            for q in range(k):
                without = [e[q] - w[i] * without[i] for i in range(E)]
            loss &= all(without[i] == sum(
                (prod((w[j] for j in s), start=Q(1)) for s in combinations(
                    [j for j in range(E) if j != i], k - 1)), Q(0)) for i in range(E))
    check("Q: unit-weight sums are comb(n-1,k) and comb(E-n+1,k): no ranking information", constant)
    check("Q: energy-bordered sum identity", energy)
    check("Q: leave-one-out elementary polynomials used by islanding_loss", loss)


def exact_noise_witness(rng):
    r = Q(1000)
    c = [[1 + r, r], [r, 1 + r]]
    want = Q(1002001, 2001)
    check("Q: det(diag C)/det C = 1002001/2001", c[0][0] * c[1][1] / exact.det(c) == want)
    inv = exact.solve(c, exact.eye(2))
    alone = 1 / c[0][0]
    check("Q: a second PMU that sees only noise lifts the SNR 1002001/2001 times", inv[0][0] / alone == want)
    family = all((1 + q) ** 2 / (1 + 2 * q) == (1 + q) ** 2 / ((1 + q) ** 2 - q * q)
                 for q in (Q(rng.randint(1, 999), rng.randint(1, 99)) for _ in range(50)))
    check("Q: general ratio (1+r)^2/(1+2r)", family)
    # exp(2 I): 1 for sensor 2 alone, so its later gain is larger: not submodular.
    one, both = 1 + alone, 1 + inv[0][0]
    check("Q: information is not submodular (sensor 2: 0 alone, positive after sensor 1)", both > one > 1)
    prob = pp.Problem(np.array([[1.0], [0.0]]), np.array(c, dtype=float), np.ones(2), 0.999, 0)
    lift = pp.deflections(prob.cov, prob.H)[0][0] * float(c[0][0])
    check("package reproduces 1002001/2001 to 1e-12 relative", abs(lift / float(want) - 1) < 1e-12)

    ceiling = increment = True
    for _ in range(40):
        n, d, m = 5, 2, 3
        a = [[Q(rng.randint(-4, 4)) for _ in range(2)] for _ in range(n)]
        h = [[Q(rng.randint(-4, 4), 3) for _ in range(d)] for _ in range(n)]
        cov = exact.matmul(a, list(zip(*a)))
        for i in range(n):
            cov[i][i] += Q(rng.randint(1, 5), 7)
        tot = [[x + y for x, y in zip(r1, r2)] for r1, r2 in zip(cov, exact.matmul(h, list(zip(*h))))]
        ratio = lambda s: exact.det(exact.sub(tot, s, s)) / exact.det(exact.sub(cov, s, s))  # exp(2I)
        s = list(range(m))
        post = [[Q(rng.randint(-3, 3)) for _ in range(m)] for _ in range(rng.randint(1, m))]
        sandwich = lambda c0: exact.matmul(exact.matmul(post, exact.sub(c0, s, s)), list(zip(*post)))
        den = exact.det(sandwich(cov))
        if den != 0:
            ceiling &= exact.det(sandwich(tot)) / den <= ratio(s)

        def cond(c0, j):
            sol = exact.solve(exact.sub(c0, s, s), [[c0[i][j]] for i in s])
            return c0[j][j] - sum(c0[j][i] * sol[q][0] for q, i in enumerate(s))
        increment &= ratio(s + [3]) == ratio(s) * cond(tot, 3) / cond(cov, 3)
    check("Q: linear post-processing never exceeds exp(2 I(x;y))", ceiling)
    check("Q: adding a sensor multiplies exp(2I) by the ratio of Schur complements", increment)


def finite_information_audit(rng):
    def info(p, a, b, given=()):
        """I(A;B|C) in nats for a joint pmf over tuples; a, b, given are index lists."""
        def marg(ix):
            out = {}
            for key, v in p.items():
                kk = tuple(key[i] for i in ix)
                out[kk] = out.get(kk, Q(0)) + v
            return out
        g = tuple(given)
        ab, ac, bc, c = marg((*a, *b, *g)), marg((*a, *g)), marg((*b, *g)), marg(g)
        tot = 0.0
        for key, v in ab.items():
            x, y, z = key[:len(a)], key[len(a):len(a) + len(b)], key[len(a) + len(b):]
            r = v * c[z] / (ac[(*x, *z)] * bc[(*y, *z)])
            tot += float(v) * log(r)
        return tot
    # Fair X, S; action A1 = S, reading O1 = X xor S, action A2 = S.
    p = {(x, s, x ^ s, s): Q(1, 4) for x in (0, 1) for s in (0, 1)}
    full, partial = info(p, [0], [3], [1, 2]) / log(2), info(p, [0], [3], [2]) / log(2)
    check("complete prefix: a repeated action adds 0 bits; dropping it from the log shows a false 1 bit",
          full == 0 and partial == log2(2))
    budget = ledger = True
    for _ in range(50):
        raw = {(x, y, e): Q(rng.randint(1, 9)) for x in (0, 1) for y in (0, 1) for e in (0, 1)}
        s = sum(raw.values())
        k = {(y, e): Q(rng.randint(0, 4), 4) for y in (0, 1) for e in (0, 1)}
        pz = {(x, y, e, z): v / s * (k[y, e] if z else 1 - k[y, e])
              for (x, y, e), v in raw.items() for z in (0, 1)}
        pz = {a: v for a, v in pz.items() if v}
        gain = info(pz, [0], [3]) - info(pz, [0], [1])
        extra = info(pz, [0], [2], [1])
        budget &= gain <= extra + 1e-12
        ledger &= abs(extra - gain - info(pz, [0], [1, 2], [3])) < 1e-12
    check("finite audit: I(X;Z) - I(X;Y) <= I(X;E|Y)", budget)
    check("finite audit: unused budget = I(X;Y,E|Z)", ledger)


# -- engine against independent solvers ---------------------------------------

def input_checks():
    grid = grids.ieee(14)
    engine = contingency.OutageEngine(grid)
    invalid = [(engine.flows, [[grid.E]]), (engine.flows, [[0, 0]]),
               (engine.screen, 4), (lambda sets: contingency.graph_components(grid, sets), [[grid.E]])]
    if _native.lib() is not None:
        invalid.append((cascade.Refactorizer(grid).run, [[grid.E]]))
    for operation, argument in invalid:
        try:
            operation(argument)
        except ValueError:
            continue
        check("outage interfaces reject invalid sets and unsupported screen sizes", False)
        return
    check("outage interfaces reject invalid sets and unsupported screen sizes", True)


def native_input_checks():
    if _native.lib() is None:
        return
    grid = grids.ieee(14)
    engine = contingency.OutageEngine(grid)
    pairs_only = engine.screen(2)
    truncated = contingency.Screen(3, grid.E, pairs_only.sev, pairs_only.gap)
    rejected = 0
    for screen in (pairs_only, truncated):
        try:
            engine.audit_triples(screen)
        except ValueError:
            rejected += 1
    check("the triple audit rejects the wrong outage size and truncated input", rejected == 2)
    try:
        cascade.Refactorizer(grid).run([[0]], max_rounds=0, want_flows=True)
    except ValueError:
        check("the cascade rejects a zero round limit", True)
    else:
        check("the cascade rejects a zero round limit", False)


def engine_checks():
    rng = np.random.default_rng(2)
    for grid in grids.testbeds():
        size, name = grid.n, grid.name
        eng = contingency.OutageEngine(grid)
        s = grids.sanity(grid)
        check(f"{name}: connected, balanced, no base overload, generation within capacity",
              s["components"] == 1 and s["imbalance_pu"] < 1e-12 and s["max_nodal_residual_pu"] < 1e-12
              and s["max_base_loading"] < 1 and s["generation_within_capacity"],
              f"{s['buses']} buses, {s['lines']} lines, {s['bridges']} bridges")
        check(f"{name}: Pi is a projector of rank n-1",
              np.abs(eng.Pi @ eng.Pi - eng.Pi).max() < 1e-13 and abs(np.trace(eng.Pi) - size + 1) < 1e-11)
        for k in (1, 2, 3):
            total = comb(grid.E, k)
            if k == 1:
                sets = np.arange(grid.E)[:, None]
            elif k == 2:
                sets = contingency.pairs(grid.E)
            else:
                sets = contingency.unrank_triples(grid.E, np.sort(rng.integers(0, total, 1500)))
            if size == 500 and k == 2:
                sets = sets[np.sort(rng.integers(0, total, 1500))]
            flows, sev, _ = eng.flows(sets)
            islands = contingency.graph_components(grid, sets) > 1
            err = max(np.abs(flows[q] - contingency.spsolve_flows(grid, sets[q])).max()
                      for q in np.flatnonzero(~islands))
            what = f"all {len(sets)}" if len(sets) == total else f"{len(sets)} sampled"
            check(f"{name} N-{k}: max |Schur - spsolve| < 1e-11 pu, islanding flags match graph search",
                  err < 1e-11 and np.array_equal(sev < 0, islands), what)
            if k == 2:
                num = eng._flows_numpy(sets)
                check(f"{name} N-2: NumPy fallback matches the C kernel",
                      np.nanmax(np.abs(num[0] - flows)) < 1e-12 and np.array_equal(num[1] < 0, sev < 0))
        if _native.lib() is None:
            continue
        for k in (2, 3):
            scr = eng.screen(k)
            at = np.sort(rng.integers(0, scr.sev.size, 2000))
            _, sev, _ = eng.flows(scr.sets(at), want_flows=False)
            check(f"{name} N-{k}: exhaustive screen matches per-set flows",
                  np.abs(scr.sev[at] - sev).max() < 1e-6 * max(1.0, sev.max()), f"{scr.sev.size} outages")
            check(f"{name} N-{k}: determinant gap", scr.gap[0] < 1e-15 and scr.gap[1] > 1e-7)
        total, cut, bad = eng.audit_triples(scr)
        check(f"{name}: islanding flag of every triple matches graph search", bad == 0 and total == scr.sev.size,
              f"{cut} of {total} island")


def cascade_checks():
    if _native.lib() is None:
        return
    rng = np.random.default_rng(4)
    for grid in (grids.ieee(57), grids.ieee(118), grids.synthetic500()):
        eng, fac = contingency.OutageEngine(grid), cascade.Refactorizer(grid)
        pairs = contingency.pairs(grid.E)
        scr = eng.screen(2)
        need = np.flatnonzero((scr.sev < 0) | (scr.sev > cascade.TRIP))
        at = rng.choice(need, 80, replace=False)
        res = fac.run(pairs[at])
        ok = True
        for q, i in enumerate(at):
            shed, trips, isl = cascade.cascade_reference(grid, pairs[i])
            ok &= abs(shed - res.shed[q]) < 1e-9 and trips == res.tripped[q] and isl == res.islands[q]
        check(f"{grid.name}: compiled cascade matches the NumPy cascade", ok, "80 outages")
        cut = np.flatnonzero(scr.sev < 0)
        cut = cut[rng.permutation(cut.size)[:200]]
        ref = fac.run(pairs[cut], trip=np.inf, max_rounds=1, want_flows=True)
        err = max(np.abs(eng.islanded_flows(pairs[i])[0] - ref.flows[q]).max() for q, i in enumerate(cut))
        check(f"{grid.name}: singular M_S still gives the rebalanced island flows", err < 1e-11)
        quiet = np.setdiff1d(np.arange(scr.sev.size), need)[:3000]
        res = fac.run(pairs[quiet])
        check(f"{grid.name}: outages the screen clears never cascade",
              res.tripped.max() == 0 and res.shed.max() < 1e-12)


def pushforward_checks():
    grid = grids.ieee(30)
    eng = contingency.OutageEngine(grid)
    w = (eng.f / grid.cap) ** 2
    for label, u, gram in (("cut", pf.cut_factor(eng), eng.Pi),
                           ("cycle", pf.cycle_factor(eng), np.eye(grid.E) - eng.Pi)):
        ok = True
        for k in (2, 3):
            s = np.array(list(combinations(range(grid.E), k)))
            terms = w[s].prod(axis=1) * np.linalg.det(gram[s[:, :, None], s[:, None, :]])
            share = np.bincount(s.ravel(), np.repeat(terms, k), grid.E)
            total, line = pf.tuple_sums(u, w, k)
            ok &= abs(total / terms.sum() - 1) < 1e-10 and np.abs(line - share).max() < 1e-10 * total
        check(f"IEEE-30: {label} pushforward matches listing of all pairs and triples", ok)
    s = np.array(list(combinations(range(grid.E), 2)))
    terms = w[s].prod(axis=1) * (1 - np.linalg.det((np.eye(grid.E) - eng.Pi)[s[:, :, None], s[:, None, :]]))
    total, line = pf.islanding_loss(eng, w, 2)
    check("IEEE-30: islanding-loss shares match listing",
          abs(total / terms.sum() - 1) < 1e-10
          and np.abs(line - np.bincount(s.ravel(), np.repeat(terms, 2), grid.E)).max() < 1e-10 * total)
    full = pf.tuple_sums(pf.cut_factor(eng), w, 2)[0]
    parts = [pf.tuple_sums(pf.cut_factor(eng, d), w, 2)[0] for d in (4, 8, 16)]
    check("IEEE-30: truncating modes gives increasing lower bounds", parts[0] < parts[1] < parts[2] < full)


# -- placement and detection --------------------------------------------------

def placement_checks():
    for size, m, fronts in ((14, 5, 2), (30, 8, 3), (57, 10, 4), (118, 16, 5)):
        grid = grids.ieee(size)
        eng = contingency.OutageEngine(grid)
        same = chain = celf0 = bound = floor = True
        for rho in (0.0, 0.5, 0.9, 0.99):
            prob = pp.build_problem(grid, eng, rho, fronts)
            sites, gains = pp.greedy(prob, m)
            lazy = pp.lazy_greedy(prob, m)
            same &= lazy[0] == sites
            chain &= abs(sum(gains) - pp.information(prob, sites)) < 1e-9
            chain &= np.abs(np.array(pp.prefix_audit(prob, sites)) - gains).max() < 1e-9
            if rho == 0.0:
                celf0 &= pp.lazy_greedy(prob, m, False)[0] == sites == pp.diagonal_greedy(prob, m)
            else:
                d = np.sqrt(np.diag(prob.cov))
                low = np.linalg.eigvalsh(prob.cov / d / d[:, None])[0]
                bound &= low >= (1 - rho) * (1 - 1e-12)
            floor &= bool(np.all(1 / np.diag(np.linalg.inv(prob.cov)) >= prob.floor * (1 - 1e-9)))
        check(f"IEEE-{size}: certified lazy greedy = exact greedy at every rho", same)
        check(f"IEEE-{size}: Schur increments sum to I(x;y) over the complete prefix", chain)
        check(f"IEEE-{size}: at rho = 0 Schur, CELF and diagonal-noise placements coincide", celf0)
        check(f"IEEE-{size}: Sigma_N >= (1 - rho) diag(Sigma_N)", bound and floor)
    grid = grids.ieee(30)
    eng = contingency.OutageEngine(grid)
    prob = pp.build_problem(grid, eng, 0.9, 3)
    plain = pp.lazy_greedy(prob, 8, False)[0]
    check("IEEE-30, rho = 0.9: plain CELF picks a worse set than exact greedy",
          pp.information(prob, plain) < pp.information(prob, pp.greedy(prob, 8)[0]) - 1e-3)
    sites = pp.greedy(prob, 8)[0]
    s = np.array(sites)
    cov, sig = prob.cov[np.ix_(s, s)], prob.attacks[s]
    rng = np.random.default_rng(6)
    root, rank = pp.glrt_matrix(cov, sig)
    shift = 1.5 * sig[:, 0]
    y = rng.standard_normal((200_000, s.size)) @ np.linalg.cholesky(cov).T
    level = chi2.isf(0.01, rank)
    far = (((y @ root.T) ** 2).sum(axis=1) > level).mean()
    pd = ((((y + shift) @ root.T) ** 2).sum(axis=1) > level).mean()
    lam, want = pp.glrt_exact(cov, sig, shift)
    check("GLRT: simulated false-alarm rate is 1% and detection matches the closed form",
          abs(far - 0.01) < 0.001 and abs(pd - want) < 0.005 and abs(want - ncx2.sf(level, rank, lam)) < 1e-15)
    a = pp.processed_information(prob, s, rng.standard_normal((8, 8)))
    check("invertible linear processing preserves I(x;y)", abs(a - pp.information(prob, s)) < 1e-8)
    x = rng.standard_normal((200_000, prob.H.shape[1]))
    meas = x @ prob.H[s].T + y
    gain = np.linalg.solve(cov + prob.H[s] @ prob.H[s].T, prob.H[s]).T
    mse = np.mean((x - meas @ gain.T) ** 2, axis=0)
    check("closed-form estimation error matches simulation",
          np.abs(mse / pp.estimation_mse(prob, s) - 1).max() < 0.02)


# -- repository hygiene --------------------------------------------------------

def hygiene():
    root = os.path.dirname(HERE)
    bare, cached, home = [], [], []
    pattern = re.compile(r"^\s*assert\b", re.M)
    for base, dirs, files in os.walk(root):
        dirs.sort()
        cached += [d for d in dirs if d == "__pycache__"]
        for f in sorted(files):
            if f.endswith((".pyc", ".pyo")):
                cached.append(f)
            if f.endswith((".py", ".c", ".md", ".json", "SHA256SUMS")):
                with open(os.path.join(base, f), encoding="utf-8") as fh:
                    text = fh.read()
                if f.endswith(".py") and pattern.search(text):
                    bare.append(f)
                if re.search(r"/(home|Users)/[a-z]", text):
                    home.append(f)
    check("no bare assert statements", not bare, ", ".join(bare))
    check("no bytecode caches", not cached)
    check("no home-directory paths", not home, ", ".join(home))


def seeded(fn, seed):
    return lambda: fn(random.Random(seed))


SECTIONS = {
    "outages": seeded(exact_outages, 20),
    "ieee14": exact_ieee14,
    "pushforward": seeded(exact_pushforward, 21),
    "noise": seeded(exact_noise_witness, 22),
    "audit": seeded(finite_information_audit, 23),
    "inputs": input_checks,
    "native_inputs": native_input_checks,
    "engine": engine_checks,
    "cascade": cascade_checks,
    "shares": pushforward_checks,
    "placement": placement_checks,
    "hygiene": hygiene,
}


def main(names):
    for name in names or SECTIONS:
        SECTIONS[name]()
    print(f"{COUNT[0] - len(FAILED)} of {COUNT[0]} checks passed")
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
