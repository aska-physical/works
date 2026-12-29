# SPDX-License-Identifier: Apache-2.0
"""Unified verification for orbitschur_flight. Synthetic research prototype, not flight software.

    python3 -I -B tests/verify_all.py [--out DIR] [--sums]

Checks raise no bare assertions, so -O removes nothing. Independent groups run in worker
processes. --out writes the regenerated reports, --sums also checks SHA256SUMS.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import math
import random
import sys
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT), str(ROOT / "benchmarks")]

import _common  # noqa: E402
import bench1_attitude_wy as bench1  # noqa: E402
import bench2_conjunction_schur as bench2  # noqa: E402
import bench3_telemetry_horizon as bench3  # noqa: E402
from orbitschur_flight import attitude_wy as att  # noqa: E402
from orbitschur_flight import conjunction_schur as cs  # noqa: E402
from orbitschur_flight import telemetry_horizon as th  # noqa: E402
from orbitschur_flight._linalg import inverse_spd, matmul  # noqa: E402
from orbitschur_flight.exact import GaussQ, LogForm  # noqa: E402

AXES = ((0, 0, 1), (1, 0, 0), (0, -1, 0), (F(3, 5), 0, F(4, 5)), (F(2, 3), F(-1, 3), F(2, 3)),
        (F(2, 7), F(3, 7), F(-6, 7)), (0, 0, -1))


class Checks:
    def __init__(self):
        self.count, self.failures = 0, []

    def __call__(self, condition, label):
        self.count += 1
        if not condition:
            self.failures.append(label)

    def rejects(self, error, call, label):
        try:
            call()
        except error:
            self(True, label)
        else:
            self(False, label + " was accepted")


def circle(t):
    """Rational point (cos, sin) with half-angle tangent t."""
    t = F(t)
    return (1 - t * t) / (1 + t * t), 2 * t / (1 + t * t)


def attitude_exact(ok):
    eye = ((GaussQ(1), GaussQ(0)), (GaussQ(0), GaussQ(1)))
    for axis in AXES:
        p = att.exact_projector(axis)
        ok(att.mat_mul(p, p) == p and att.adjoint(p) == p, "projector")
        ok(att.exact_factor(axis, GaussQ(1)) == eye, "zero step is the identity for every axis")
        for t in (F(1, 2), F(-1, 3), F(5, 7), 3, F(1, 10**6), F(1, 10**30)):
            c, s = circle(t)
            phase, back = GaussQ(c, s), GaussQ(c, -s)
            g = att.exact_factor(axis, back * back)
            ok(att.mat_mul(att.adjoint(g), g) == eye, "rank-one factor is unitary")
            ok(g[0][0] * g[1][1] - g[0][1] * g[1][0] == back * back, "determinant is q")
            x, y, z = (s * F(v) for v in axis)
            su2 = ((GaussQ(c, -z), GaussQ(-y, -x)), (GaussQ(y, -x), GaussQ(c, z)))
            ok(tuple(tuple(phase * v for v in row) for row in g) == su2, "phase times G is SU(2)")
            size = sum(((g[i][j] - eye[i][j]).norm2() for i in (0, 1) for j in (0, 1)), F(0))
            ok(size == (1 - back * back).norm2() and size <= 16 * F(t) ** 2,
               "distance to identity is axis free and vanishes with the angle")
    rng = random.Random(3)
    q = (F(1), F(0), F(0), F(0))
    for _ in range(40):
        q = att.exact_quaternion_step(q, rng.choice(AXES), *circle(F(rng.randint(-9, 9), 11)))
        ok(sum(v * v for v in q) == 1, "exact quaternion norm")
    ok(att.exact_quaternion_step(q, AXES[4], 1, 0) == q, "zero angle leaves the quaternion fixed")
    # Compact WY form with a zero column, a damped factor and a repeated axis.
    keys = [(1, 0), (0, 0), (F(3, 5), GaussQ(0, F(4, 5))), (F(5, 13), F(12, 13)), (1, 0)]
    gates = [GaussQ(F(1, 2)), GaussQ(1), GaussQ(F(8, 5), F(4, 5)), GaussQ(F(1, 3), F(1, 7)), 2]
    direct = eye
    for b, u in zip(gates, keys):
        u = [GaussQ.of(v) for v in u]
        f = tuple(tuple(int(i == j) - GaussQ.of(b) * u[i] * u[j].conjugate() for j in (0, 1))
                  for i in (0, 1))
        direct = att.mat_mul(direct, f)
    cols, t = att.compact_wy(zip(gates, keys))
    big = tuple(tuple(c[i] for c in cols) for i in (0, 1))
    block = att.mat_mul(att.mat_mul(big, t), att.adjoint(big))
    ok(tuple(tuple(int(i == j) - block[i][j] for j in (0, 1)) for i in (0, 1)) == direct,
       "compact WY equals the ordered product")
    ok(all(t[i][j] == 0 for i in range(5) for j in range(i)), "T is upper triangular")
    swapped = att.compact_wy(list(zip(gates, keys))[::-1])[1]
    ok(swapped != t, "order matters (negative control)")
    # Aligned damped factors, with and without rotation, and their polar repair.
    zeta = GaussQ(F(3, 5), F(-4, 5))
    axis = AXES[3]
    proj = att.exact_projector(axis)
    rest = att.exact_factor(axis, GaussQ(0))
    for n in (1, 2, 16, 64):
        plain = damped = unit = eye
        for _ in range(n):
            plain = att.mat_mul(plain, att.exact_factor(axis, GaussQ(F(1, 2))))
            damped = att.mat_mul(damped, att.exact_factor(axis, zeta * F(1, 2)))
            unit = att.mat_mul(unit, att.exact_factor(axis, zeta))
        small = tuple(tuple(v * F(1, 2**n) for v in row) for row in proj)
        ok(att.mat_mul(plain, proj) == small and att.mat_mul(plain, rest) == rest,
           "eigenvalues 2^-n and 1")
        ok(att.aligned_condition(F(1, 2), n) == 2**n, "kappa is 2^n")
        ok(att.mat_mul(unit, plain) == damped and att.mat_mul(att.adjoint(unit), unit) == eye,
           "polar factor of the damped product is the pure rotation")


def sticking(ok):
    slopes = {F(a, b) for b in range(2, 21) for a in range(1, b)}
    for q in sorted(slopes):
        for mode in att.ROUNDING:
            trap = att.sticky_interval(q, mode)
            fixed = [x for x in range(-60, 61) if att.round_exact(q * x, mode) == x]
            ok(fixed == list(range(trap.lo, trap.hi + 1)), f"trap {q} {mode}")
            for start in (-60, 60):
                x = start
                for _ in range(200):
                    x = att.round_exact(q * x, mode)
                ok(x == (trap.lo if start < 0 else trap.hi), f"decay stops at the trap {q} {mode}")
    ok(att.sticky_interval(F(4, 5)) == att.StickyInterval(-2, 2), "4/5 traps five values")
    ok(att.sticky_interval(F(4, 5), "trunc").count == 1, "truncation has no unforced trap")
    ok(att.sticky_interval(F(32767, 32768)).radius == 16384, "unit gain stored as 32767")
    for x0 in (1, 2, -3, 7):
        law = att.stochastic_survival(F(4, 5), x0, 40)
        ok(all(0 < p <= min(1, F(4, 5) ** t * abs(x0)) for t, p in enumerate(law)),
           "dither escapes almost surely, without a deadline")
        ok(abs(x0) != 1 or all(p == F(4, 5) ** t for t, p in enumerate(law)), "sharp at one LSB")
    ok(att.round_exact(F(4, 5) * 1 + 1, "trunc") == 1 and att.round_exact(F(4, 5) * 2 + 1, "trunc")
       == 2, "driven truncation keeps two states apart (negative control)")
    ok(att.q15_rate_deadband() == F(1, 2**15), "rate deadband")
    start, edge = (16384,) * 4, 2.0**-15
    for sign in (1, -1):
        under = [(sign * edge * (1 - 2.0**-12), 0.0, 0.0)] * 1000
        over = [(sign * edge * (1 + 2.0**-12), 0.0, 0.0)] * 1000
        ok(att.propagate_q15(start, under, 1.0, "naive") == start, "below the deadband: stuck")
        ok(att.propagate_q15(start, over, 1.0, "naive") != start, "above the deadband: moves")
        ok(att.propagate_q15(start, under, 1.0, "feedback") != start, "feedback escapes")
        ok(att.propagate_q15(start, under, 1.0, "dither") != start, "dither escapes")
    for bad in (0, 1, F(3, 2), -1):
        ok.rejects(ValueError, lambda: att.sticky_interval(bad), "invalid decay")


def attitude_float(ok):
    rng = random.Random(11)
    scales = (1.0, 1e-3, 1e-5, 1e-9, 1e-160, 5e-324, 0.0)
    rates = [tuple(rng.gauss(0, 1) * scales[i % 7] for _ in range(3)) for i in range(7000)]
    q0 = (0.5, -0.5, 0.5, 0.5)
    ok(att.propagate(q0, rates, 0.125) == att.propagate(q0, rates, 0.125, native=True),
       "C99 equals Python bit for bit")
    start = (16384, -16384, 16384, 16384)
    finals = set()
    for mode in att.Q15_MODES:
        a = att.propagate_q15(start, rates, 0.125, mode)
        ok(a == att.propagate_q15(start, rates, 0.125, mode, native=True), f"Q1.15 parity {mode}")
        finals.add(a)
    ok(len(finals) == 3, "Q1.15 modes differ")
    # Push a component past +-1, which Q1.15 cannot represent, from an over-long state.
    for sign in (1, -1):
        heavy = (sign * 32767, -sign * 6000, 0, 0)
        for mode in att.Q15_MODES:
            q = att.propagate_q15(heavy, [(0.02, 0.0, 0.0)], 1.0, mode)
            ok(q[0] == sign * 32767, f"saturation holds the limit {mode}")
            for n in range(1, 151):
                run = [(0.02, 0.001, 0.0)] * n
                ok(att.propagate_q15(heavy, run, 1.0, mode)
                   == att.propagate_q15(heavy, run, 1.0, mode, native=True), "saturation parity")
    ok(att.propagate_q15(start, rates, 0.125, "dither", seed=5, native=True)
       != att.propagate_q15(start, rates, 0.125, "dither", seed=6, native=True), "seed matters")
    out = (att.ctypes.c_double * 2)()
    for _ in range(500):
        g, th_ = abs(rng.gauss(0, 1)) * 10.0**rng.randint(-20, 0), rng.gauss(0, 1) * 10.0**rng.randint(-20, 0)
        att.library().osf_one_minus_q(g, th_, out)
        ok(complex(*out) == att.one_minus_q(g, th_), "expm1 factor parity")
    for k in range(1, 20):
        t = 10.0**-k
        x = F(t)
        exact = sum((-1) ** (j + 1) * x ** (2 * j) / math.factorial(2 * j) for j in range(1, 9))
        got = att.one_minus_q(0.0, t).real
        ok(abs(F(got) - exact) <= exact * F(1, 2**51), "1 - cos keeps relative accuracy")
    ok(1.0 - math.cos(1e-9) == 0.0, "textbook 1 - cos loses everything (negative control)")
    for w in rates[:700]:
        if math.hypot(*w) < 1e-150:
            continue
        g, p = att.rank1_factor(w, 0.125)
        d = att.half_step(w, 0.125)
        s = att.quaternion_to_su2((1.0 + d[0], *d[1:]))
        ok(max(abs(p * g[i][j] - s[i][j]) for i in (0, 1) for j in (0, 1)) < 1e-15,
           "rank-one factor equals the quaternion step")
    a = ((0.3 + 1j, 0.2 - 0.1j), (0.5j, -0.7 + 0.2j))
    u = att.polar_unitary(a)
    h = [[sum(u[k][i].conjugate() * a[k][j] for k in (0, 1)) for j in (0, 1)] for i in (0, 1)]
    ok(max(abs(h[i][j] - h[j][i].conjugate()) for i in (0, 1) for j in (0, 1)) < 1e-14
       and h[0][0].real > 0 and (h[0][0] * h[1][1] - h[0][1] * h[1][0]).real > 0,
       "polar factor leaves a positive definite remainder")
    ok.rejects(ZeroDivisionError, lambda: att.rodrigues(((1, 0, 0), (0, 1, 0), (0, 0, 1)),
               [(0.0, 0.0, 0.0)], 0.1, guard=False), "unguarded Rodrigues at zero rate")
    for native in (False, True):
        for r, dt in (([(math.nan, 0.0, 0.0)], 0.1), ([(0.0, 0.0, math.inf)], 0.1),
                      ([(0.0, 0.0, 0.0)], 0.0), ([(0.0, 0.0)], 0.1)):
            ok.rejects(ValueError, lambda: att.propagate(q0, r, dt, native=native), "bad input")
        ok.rejects(ValueError, lambda: att.propagate((1.0, 1.0, 0.0, 0.0), [], 0.1, native=native),
                   "nonunit start")
        ok.rejects(ValueError, lambda: att.propagate_q15(start, [(9.0, 0.0, 0.0)], 1.0, "naive",
                   native=native), "step too large for the fixed-point path")
    ok.rejects(ValueError, lambda: att.propagate_q15(start, [], 1.0, "other"), "unknown mode")
    ok.rejects(ValueError, lambda: att.rank1_factor((0.0, 0.0, 0.0), 1.0, 0.1), "damping, no axis")
    ok.rejects(ValueError, lambda: att.polar_unitary(((0j, 0j), (0j, 1 + 0j))), "singular polar")


def rational_problem(rng, stations=4, dim=3):
    n = 2 * stations
    h = [[F(rng.randint(-5, 5), rng.randint(1, 4)) for _ in range(dim)] for _ in range(n)]
    shared = [[F(rng.randint(-3, 3), 2) for _ in range(2)] for _ in range(n)]
    own = [F(rng.randint(1, 9), rng.randint(1, 5)) for _ in range(n)]
    noise = [[sum(a * b for a, b in zip(shared[i], shared[j])) + (own[i] if i == j else 0)
              for j in range(n)] for i in range(n)]
    p0 = [[F(4), F(1), F(0)], [F(1), F(9), F(-1)], [F(0), F(-1), F(5)]]
    m0 = [F(1), F(-2), F(1, 3)]
    y = [F(rng.randint(-20, 20), 3) for _ in range(n)]
    return p0, m0, h, noise, [[2 * s, 2 * s + 1] for s in range(stations)], y, own, shared


def fusion_exact(ok):
    rng = random.Random(21)
    for _ in range(4):
        p0, m0, h, noise, st, y, own, shared = rational_problem(rng)
        prior = inverse_spd(p0)[0]

        def direct(rows):
            hs, ns = [h[i] for i in rows], [[noise[i][j] for j in rows] for i in rows]
            lam, p = cs.direct_fusion(p0, hs, ns)
            rhs = [[sum(a * b for a, b in zip(r, m0))] for r in prior]
            if rows:
                w = matmul(inverse_spd(ns)[0], [[y[i]] for i in rows])
                rhs = [[a[0] + sum(hs[k][i] * w[k][0] for k in range(len(rows)))]
                       for i, a in enumerate(rhs)]
            return lam, p, [v[0] for v in matmul(p, rhs)], ns, hs

        def agree(f, label):
            lam, p, mean, ns, hs = direct(f.rows)
            ok(f.p == p and f.precision == lam, label + " covariance")
            ok(f.mean() == mean, label + " mean")
            ok(f.info_ratio == inverse_spd(p0)[1] / inverse_spd(p)[1], label + " determinant")
            if f.rows:
                ok(f.m == inverse_spd(ns)[0] and f.w == matmul(f.m, hs), label + " noise inverse")

        for order in list(permutations(range(4)))[::5]:
            f = cs.StationFusion(p0, m0, h, noise, st, y)
            for s in order:
                ratio = f.info_ratio * f.gain_ratio(s)
                f.add(s)
                ok(ratio == f.info_ratio, "predicted gain")
                agree(f, "add")
            for gone in [(s,) for s in range(4)] + list(combinations(range(4), 2)):
                rows = [i for i in f.rows if i // 2 not in gone]
                ok(f.blackout_covariance(gone) == direct(rows)[1], "blackout preview")
            f.drop(order[1])
            agree(f, "drop")
            f.drop(order[0], order[3])
            agree(f, "rank-4 drop")
            f.add(order[1])
            agree(f, "re-add")
            f.drop(*f.active)
            ok(f.p == p0 and f.mean() == m0 and f.info_ratio == 1, "empty set returns the prior")
        ok(cs.low_rank_fusion(p0, h, own, shared) == direct(range(8))[1], "structured rebuild")
        diag = [[noise[i][j] if i == j else F(0) for j in range(8)] for i in range(8)]
        ok(cs.direct_fusion(p0, h, diag)[1] != direct(range(8))[1],
           "dropping correlation changes the answer (negative control)")
    base = cs.shared_noise([F(1), F(2)], [(F(3, 5), F(4, 5)), (F(1), F(0))], F(0))
    ok(base == [[1, 0], [0, 4]], "rho = 0 is diagonal")
    ok(cs.shared_noise([F(1), F(2)], [(F(3, 5), F(4, 5)), (F(1), F(0))], F(1, 2))
       == [[1, F(3, 5)], [F(3, 5), 4]], "rho keeps the marginal variances")
    # A drag reference that never sees the target: worthless alone, valuable with station 0.
    h, noise = [[F(1)], [F(0)], [F(1)]], [[F(1), F(9, 10), F(0)], [F(9, 10), F(1), F(0)],
                                         [F(0), F(0), F(9, 10)]]
    make = lambda: cs.StationFusion([[F(1)]], [F(0)], h, noise, [[0], [1], [2]])  # noqa: E731
    f = make()
    alone, first = f.gain_ratio(1), f.gain_ratio(0)
    f.add(1)
    ok(alone == 1 and f.gain_ratio(0) == F(119, 19) > first == 2, "submodularity fails")
    f = make()
    ok(cs.greedy_schedule(f, 2) == [2, 0], "greedy choice")
    best = make()
    best.add(0)
    best.add(1)
    ok(best.info_ratio > f.info_ratio, "greedy is not optimal here (negative control)")
    ok.rejects(ValueError, lambda: f.add(0), "double add")
    ok.rejects(ValueError, lambda: f.drop(1), "drop inactive")
    ok.rejects(ValueError, lambda: f.drop(), "empty drop")
    ok.rejects(ValueError, lambda: cs.greedy_schedule(f, 5), "budget")
    ok.rejects(ValueError, lambda: cs.shared_noise([1.0], [(1.0, 0.0)], 1.0), "rho = 1")
    ok.rejects(ValueError, lambda: cs.shared_noise([1.0], [(1.0, 1.0)], 0.5), "loading norm")
    ok.rejects(ValueError, lambda: cs.direct_fusion([[F(1)]], [[F(1)], [F(1)]],
               [[F(1), F(2)], [F(2), F(1)]]), "indefinite noise")
    ok.rejects(ValueError, lambda: cs.StationFusion([[F(1)]], [F(0)], [[F(1)], [F(1)]],
               [[F(1), F(1, 2)], [F(0), F(1)]], [[0], [1]]), "asymmetric noise")
    for s in (0.5, 2.0, 40.0):
        ok(abs(cs.breach_probability((0.0, 0.0), ((s * s, 0.0), (0.0, s * s)), 3.0)
               - (1 - math.exp(-4.5 / s**2))) < 1e-5, "isotropic breach probability")
    p = cs.breach_probability((3.0, -1.0), ((9.0, 2.0), (2.0, 4.0)), 2.5)
    ok(abs(p - cs.breach_probability((-1.0, 3.0), ((4.0, 2.0), (2.0, 9.0)), 2.5)) < 1e-12,
       "breach probability is symmetric under axis exchange")
    ok(abs(p - cs.breach_probability((3.0, -1.0), ((9.0, 2.0), (2.0, 4.0)), 2.5, 512)) < 1e-6,
       "quadrature converged")


def audit_exact(ok):
    rng = random.Random(5)
    needed = 0
    for _ in range(300):
        w = [rng.choice((0, 0, 1, 2, 3, 5, 7)) for _ in range(24)]
        w[0] += 1
        law = {k: F(v, sum(w)) for k, v in zip(product((0, 1), (0, 1), (0, 1, 2), (0, 1)), w)}
        a = cs.grounding_audit(law)
        ok(a["identity_holds"], "information identity")
        needed += not (a["gain"] == a["channel"] - a["lost"])
        ok(a["lost"].bits() > -1e-12 and a["unexplained"].bits() > -1e-12, "nonnegative terms")
    ok(needed > 200, "the I(X;Z|Y,E) term is needed (negative control)")
    xor = {(y ^ e, y, e, y ^ e): F(1, 4) for y in (0, 1) for e in (0, 1)}
    a = cs.grounding_audit(xor)
    ok(a["score_sufficient"] and a["score_grounded"] and a["gain"].rational_bits() == 1, "parity")
    leak = {(x, 0, 0, x): F(1, 2) for x in (0, 1)}
    ok(cs.grounding_audit(leak)["unexplained"].rational_bits() == 1, "ungrounded score is flagged")
    law, slope, s = cs.fault_residual_law()
    ok(sum(law.values()) == 1 and all(p > 0 for p in law.values()), "fault law")
    mean = [sum(p * (e + slope * y) for (e, y), p in law.items()), sum(p * y for (_, y), p in law.items())]
    second = [sum(p * f(e + slope * y, y) for (e, y), p in law.items())
              for f in (lambda a, b: a * a, lambda a, b: a * b, lambda a, b: b * b)]
    ok(mean == [0, 0] and second == [F(1001, 10), 100, F(1001, 10)], "identical second moments")
    fault = cs.grounding_audit(cs.fault_audit_joint(law, slope))
    ok(fault["identity_holds"] and fault["lost"].rational_bits() == F(2001, 20020) == s / 2,
       "the best linear score loses exactly 2001/20020 bit")
    ok(fault["record_information"].rational_bits() == 1 and fault["score_grounded"], "record is full")
    calm = cs.grounding_audit(cs.fault_audit_joint(law, slope, independent=True))
    ok(calm["identity_holds"] and calm["score_sufficient"], "independent residual loses nothing")
    ok(LogForm.log(F(8, 9)) + LogForm.log(9) == LogForm.log(8), "log arithmetic")
    ok(LogForm.log(3).rational_bits() is None and LogForm.log(4).rational_bits() == 2, "bits")
    ok.rejects(ValueError, lambda: LogForm.log(0), "log of zero")
    ok.rejects(ValueError, lambda: cs.grounding_audit({(0, 0, 0, 0): F(1, 2)}), "mass below one")
    bounds = cs.retention_confidence_bounds(400)
    for n, (lo, hi) in bounds.items():
        ok(0 <= hi - lo < F(1, 10**30), "tight bounds")
        ok(hi < F(95, 100) if n < 384 else lo > F(95, 100), f"calibration floor n={n}")
    ok(cs.calibration_floor() == 384, "384 samples")
    ok(bounds[3][0] <= F(1, 10) <= bounds[3][1], "closed form at n = 3")
    ok.rejects(ValueError, lambda: cs.calibration_floor(limit=383), "383 samples do not suffice")


def horizon_automata(ok):
    ds = [3, 1, 0]
    ok(th.forgetting_sequence(3, F(1, 2)) == ds, "small horizon")
    tables = list(product(range(3), repeat=3))
    for table in product(tables, repeat=2):
        partitions = [th.merge_partition(table, j) for j in range(4)]
        for j, labels in enumerate(partitions):
            images = []
            for word in product((0, 1), repeat=j):
                run = list(range(3))
                for a in word:
                    run = [table[a][s] for s in run]
                images.append(run)
            ok(all((labels[s] == labels[t]) == all(r[s] == r[t] for r in images)
                   for s, t in ((0, 1), (0, 2), (1, 2))), "E_j by direct words")
            ok(th.largest_image(table, j) == max(len(set(r)) for r in images), "largest image")
        # Attain |Q / E_2| with nested indices at scales d_1 = 1 and d_0 = 3.
        def code(s):
            w = []
            for j in (0, 1):
                kids = sorted({partitions[j][t] for t in range(3)
                               if partitions[j + 1][t] == partitions[j + 1][s]})
                i = kids.index(partitions[j][s])
                w += [ds[1 - j] * (i & 1), ds[1 - j] * (i >> 1)]
            return partitions[2][s], w
        good = len({(c, tuple(w)) for c, w in map(code, range(3))}) == 3
        for s, t in combinations(range(3), 2):
            (c, w), (d, v) = code(s), code(t)
            if c != d:
                continue
            for row in table:
                (c2, w2), (d2, v2) = code(row[s]), code(row[t])
                good &= c2 == d2 and 2 * max(abs(a - b) for a, b in zip(w2, v2)) <= max(
                    abs(a - b) for a, b in zip(w, v))
        ok(good, "autonomous minimum is attained")
    # A redundant four-state machine reduces to two states.
    small, out = th.minimize([[1, 0, 3, 2], [2, 3, 0, 1]], [0, 1, 0, 1])
    ok(len(small[0]) == 2 and sorted(out) == [0, 1], "minimisation")
    ok(len(th.minimize([[0, 0]], [0, 1])[0][0]) == 1, "unreachable states are removed")
    ok([len(th.forgetting_sequence(L, F(1, 2))) - 1 for L in (254, 65535)] == [8, 16], "horizons")
    ok.rejects(ValueError, lambda: th.check_table([[0, 2]]), "open table")
    ok.rejects(ValueError, lambda: th.forgetting_sequence(254, 1), "no contraction")


def horizon_walls(ok):
    for n in range(1, 9):
        table = th.delay_table(n)
        for h in range(5):
            size = th.delay_image(n, h)
            ok(size == 2 ** (1 + max(n - h, 0)), "rank formula")
            ok(th.autonomous_minimum(table, h) == size == th.largest_image(table, h), "rank by census")
    for h in range(1, 17):
        for n in range(1, 61):
            k, need = th.protected_bits(n, h), th.delay_image(n, h)
            ok(2 ** ((k - 1) * (h + 1)) < need <= 2 ** (k * (h + 1)), "counting is tight in bits")
            ok(th.largest_delay(k, h) >= n > (th.largest_delay(k - 1, h) if k > 1 else 0), "inverse")
    ok([th.protected_bits(n, 8) for n in (12, 16, 17, 25, 26)] == [1, 1, 2, 2, 3], "walls 17, 26")
    ok(2**9 < th.delay_image(17, 8) and 4**9 < th.delay_image(26, 8), "one tick past each wall fails")
    rng = random.Random(8)
    for n, digital, packed in ((12, 13, 25), (16, 17, 33), (25, 26, 50)):
        d = th.PackedDelay(n)
        ok((d.digital_bits, d.raw_bits) == (digital, packed), f"bit budget {n}")
        ok(d.contraction_holds(), f"contraction {n}")
        # Exhaustive at 12. Beyond that the decoded update is affine over F_2, so zero and
        # the basis decide it. Random states are an additional check.
        probes = range(2**13) if n == 12 else [0] + [1 << j for j in range(n + 1)] + [
            rng.getrandbits(n + 1) for _ in range(3000)]
        seen = set()
        for v in probes:
            line, p = tuple(v >> j & 1 for j in range(n)), v >> n
            state = d.encode(line, p)
            seen.add(state)
            good = d.output(*state) == p ^ line[-1]
            for u, a in product((0, 1), repeat=2):
                good &= d.tick(*state, u, a) == d.encode((a,) + line[:-1], p ^ u)
            ok(good, f"transition {n}")
        ok(len(seen) == len(set(probes)), "code is injective")
        ok(max(w for v in list(seen)[:500] for seg in v[1] for w in seg) <= 254, "words fit 8 bits")
    # Independent route: the protected bit alone, seen through a window, fixes the state.
    d = th.PackedDelay(9)
    emit = [d.encode(tuple(v >> j & 1 for j in range(9)), v >> 9)[0][0] for v in range(2**10)]
    ok(th.window_collisions(th.delay_table(9), emit, 8) == 0, "window decodes the delay state")
    ok(th.window_collisions(th.delay_table(9), emit, 7) > 0, "a shorter window does not")
    ok(th.window_collisions(th.delay_table(9), [v >> 9 for v in range(2**10)], 8) > 0,
       "protecting parity alone fails (negative control)")
    ok(th.light_time_steps(299792458 * 60, 60) == 1 and th.light_time_steps(299792458 * 60 + 1, 60) == 2,
       "light time rounds up")


def horizon_groups(ok):
    for k, l in product((2, 3), range(1, 8)):
        words = product(range(k), repeat=l)
        ok(th.necklace_count(k, l) == len({min(w[j:] + w[:j] for j in range(l)) for w in words}),
           "necklace count")
    cert = th.idle_capacity_certificate()
    ok(cert["disjoint_cycles"] == cert["cut_size"] == th.necklace_count(2, 9) == 60, "N_2(9) = 60")
    ok.rejects(ValueError, lambda: th.idle_capacity_certificate((1,) * 9), "false cut is rejected")
    ok(th.idle_minimum(60, 8) == 2 and th.idle_minimum(61, 8) == th.idle_minimum(64, 8) == 3,
       "64 states need three symbols")
    ok(2**9 >= 64, "plain counting would wrongly allow two symbols (negative control)")
    d32 = th.dihedral_table(32)
    for table in (th.dihedral_table(4), th.cyclic_table(16), d32):
        n = len(table[0])
        ok(all(sorted(row) == list(range(n)) for row in table), "events permute the states")
        ok(table[0] == list(range(n)), "an idle event exists")
        ok(th.autonomous_minimum(table, 8) == n, "autonomous tracker stores the whole group")
    r, flip = 1, 32
    ok(d32[flip][d32[r][flip]] == 31, "s r s is the inverse rotation, so the group is dihedral")
    ok(sum(d32[g][g] == 0 for g in range(1, 64)) == 33, "order 64 dihedral has 33 involutions")
    rng = random.Random(2)
    ok(all(d32[c][d32[b][a]] == d32[d32[c][b]][a] for a, b, c in (
        [rng.randrange(64) for _ in range(3)] for _ in range(2000))), "associativity")
    cases = bench3.symmetry_codes()
    ok(all(v["colliding_window_pairs"] == 0 for v in cases.values()), "window codes decode")
    binary = th.cyclic16_binary_schedule()[:3] + [lambda s: s // 32, lambda s: 1] + [
        (lambda s, i=i: s % 32 >> i & 1) for i in range(4)]
    ok(th.window_collisions(*th.scheduled_code(d32, binary), 8) > 0,
       "a binary code for 64 states collides (negative control)")
    ok(th.window_collisions(*th.scheduled_code(d32, th.dihedral_marker_schedule(5)), 5) > 0,
       "the ternary code needs its full period (negative control)")


def static_rules(ok):
    allowed = {"__future__", "argparse", "ast", "concurrent", "ctypes", "dataclasses", "decimal",
               "fractions", "hashlib", "itertools", "json", "math", "multiprocessing", "operator", "os",
               "pathlib", "platform", "random", "shutil", "statistics", "subprocess", "sys", "tempfile", "time",
               "orbitschur_flight", "_common", "bench1_attitude_wy", "bench2_conjunction_schur",
               "bench3_telemetry_horizon"}
    files = sorted(p for d in ("orbitschur_flight", "benchmarks", "tests")
                   for p in (ROOT / d).rglob("*.py"))
    ok(len(files) >= 12, "source files found")
    for path in files:
        tree = ast.parse(path.read_text())
        nodes = list(ast.walk(tree))
        ok(not any(isinstance(n, ast.Assert) for n in nodes), f"no assert in {path.name}")
        roots = {a.name.split(".")[0] for n in nodes if isinstance(n, ast.Import) for a in n.names}
        roots |= {n.module.split(".")[0] for n in nodes
                  if isinstance(n, ast.ImportFrom) and not n.level}
        ok(roots <= allowed, f"standard library only in {path.name}")
        ok("ynthetic" in (ast.get_docstring(tree) or ""), f"disclaimer in {path.name}")
    tree = ast.parse((ROOT / "orbitschur_flight/telemetry_horizon.py").read_text())
    ok(not any(isinstance(n, ast.Constant) and isinstance(n.value, (float, complex))
               or isinstance(n, ast.Div) or isinstance(n, ast.Name) and n.id in ("float", "complex")
               for n in ast.walk(tree)), "no floating point in telemetry_horizon")
    ok("NOT flight-certified" in (ROOT / "README.md").read_text(), "README disclaimer")
    ok("Apache License" in (ROOT / "LICENSE").read_text(), "licence")
    timing = json.loads((ROOT / "results/timing.json").read_text())
    ok(timing["wy_speedup_c99_over_python"] > 1 and timing["blackout_speedup_vs_dense"] > 1,
       "recorded timings favour the fast paths")


def reports(ok, name, module):
    fresh = _common.encode(module.compute())
    stored = ROOT / "results" / name
    ok(stored.is_file() and stored.read_bytes() == fresh, f"{name} regenerates byte for byte")
    r = json.loads(fresh)
    if module is bench1:
        full, micro = (r["phases"][k]["methods"] for k in ("full", "micro_pointing"))
        ok(r["c99_bit_identical_to_python"], "campaign parity")
        ok(full["householder_wy_c99"]["pointing_error_arcsec"] < 1e-8, "WY error")
        ok(r["q15_naive_deadband"]["state_never_moved_during_micro_pointing"], "naive is stuck")
        ok(micro["q15_feedback"]["pointing_error_arcsec"] < 13
           < micro["q15_dither"]["pointing_error_arcsec"]
           < micro["q15_naive"]["pointing_error_arcsec"], "repair order")
    elif module is bench2:
        ok(r["arms_identical_at_zero_correlation"], "arms coincide without correlation")
        ok(r["blackout_update"]["scaled_covariances_agree_to_1e-9"], "update agrees with rebuild")
        for s in r["scenarios"].values():
            m = s["mean_and_standard_error"]
            ok(abs(m["correlated"]["normalized_error_squared"][0] - 1) < 0.03
               < m["diagonal_pipeline"]["normalized_error_squared"][0] - 1, "calibration")
        power = r["non_gaussian_fault"]["faults"]["4/5"]
        ok(power["power_chi_square_two_sided"] < 0.01 < 0.9 < power["power_kurtosis"], "fault gap")
    else:
        ok(r["idle_capacity"]["N_2(9)"] == 60, "idle capacity report")
        ok({k: (v["protected_bits"], v["digital_bits"], v["packed_bits"])
            for k, v in r["delay_H8"]["feasible"].items()}
           == {"12": (1, 13, 25), "16": (1, 17, 33), "25": (2, 26, 50)}, "delay budgets report")
        ok(set(r["delay_H8"]["walls"]) == {"17", "26"}, "walls report")
    return fresh


GROUPS = {f.__name__: (f,) for f in (
    attitude_exact, sticking, attitude_float, fusion_exact, audit_exact, horizon_automata,
    horizon_walls, horizon_groups, static_rules)}
for _name, _module in (("bench2_conjunction_schur", bench2), ("bench1_attitude_wy", bench1),
                       ("bench3_telemetry_horizon", bench3)):
    GROUPS[_name] = (reports, _name + ".json", _module)


def run_group(name):
    ok = Checks()
    f, *args = GROUPS[name]
    try:
        payload = f(ok, *args)
    except Exception as error:  # a crash is a failure of this group, reported with the rest
        ok(False, f"{type(error).__name__}: {error}")
        payload = None
    return name, ok.count, ok.failures, payload


def check_sums() -> int:
    lines = (ROOT / "SHA256SUMS").read_text().splitlines()
    for line in lines:
        digest, name = line.split("  ", 1)
        if hashlib.sha256((ROOT / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"checksum mismatch: {name}")
    return len(lines)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path)
    parser.add_argument("--sums", action="store_true")
    args = parser.parse_args()
    att.library()  # build the C kernel once, before forking
    order = sorted(GROUPS, key=lambda n: n != "bench2_conjunction_schur")  # longest first
    done = {r[0]: r[1:] for r in _common.pmap(run_group, [(n,) for n in order], workers=3)}
    report = {"checks": {n: done[n][0] for n in GROUPS}, "failures": {
        n: done[n][1][:20] for n in GROUPS if done[n][1]}}
    report["total"] = sum(report["checks"].values())
    text = json.dumps(report, indent=1, sort_keys=True) + "\n"
    if args.out:
        args.out.mkdir(parents=True, exist_ok=True)
        for name, (_, _, payload) in done.items():
            if payload is not None:
                (args.out / f"{name}.json").write_bytes(payload)
        (args.out / "verify_report.json").write_text(text)
    print(text, end="")
    if args.sums:
        print(f"SHA256SUMS: {check_sums()} files match")
    print("FAIL" if report["failures"] else "PASS")
    return 1 if report["failures"] else 0


if __name__ == "__main__":
    sys.exit(main())
