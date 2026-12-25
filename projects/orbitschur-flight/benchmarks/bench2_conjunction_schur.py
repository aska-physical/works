# SPDX-License-Identifier: Apache-2.0
"""Benchmark 2: 500 synthetic LEO conjunctions with shared drag error. Synthetic only.

Every law here is known by construction: positions come from the stated prior and
measurements from the stated correlated noise. The diagonal baseline sees the correct
marginal variances and ignores only the correlation. Rates measure these generative
models, not any real catalog.

Two noise scenarios are reported. ``moderate`` came first and showed no significant
miss-rate difference. ``drag_dominated`` was then added with parameters fixed from drag
growth before its single run. Both stay in the report.
"""
from __future__ import annotations

import math
import random
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from _common import pmap, sig, write  # noqa: E402
from orbitschur_flight import conjunction_schur as cs  # noqa: E402
from orbitschur_flight._linalg import cholesky, matmul, matvec, transpose  # noqa: E402

N_CATALOG = 500
RADAR, OPTICAL, VISIBLE, BUDGET = 7, 5, 8, 4
BREACH_RADIUS = 200.0      # m, "high-risk" means the true miss is below this
MANEUVER_THRESHOLD = 0.10  # maneuver when P(breach | data) exceeds this
TARGET_MISS = 1000.0       # m
MAIN_RHO, REPLICATES = 0.8, 60
SCENARIOS = ("moderate", "drag_dominated")
ARMS = ("correlated", "diagonal_same_stations", "diagonal_pipeline")


def conjunction(rng: random.Random, rho: float, scenario: str):
    """One conjunction: prior, geometry, noise, hidden truth, and measurements."""
    p0 = [[300.0 ** 2, 0.0, 0.0], [0.0, 1500.0 ** 2, 0.0], [0.0, 0.0, 300.0 ** 2]]
    m0 = [rng.gauss(0, 200), rng.gauss(0, 400), rng.gauss(0, 200)]
    h, sigmas, loads, stations = [], [], [], []
    for s in range(RADAR + OPTICAL):
        u = [rng.gauss(0, 1) for _ in range(3)]
        n = math.sqrt(sum(c * c for c in u))
        u = [c / n for c in u]
        v = [rng.gauss(0, 1) for _ in range(3)]
        dot = sum(a * b for a, b in zip(u, v))
        v = [a - dot * b for a, b in zip(v, u)]
        n = math.sqrt(sum(c * c for c in v))
        v = [c / n for c in v]
        lead = rng.uniform(2.0, 24.0)  # h, propagation time to closest approach
        grow = 0.5 + lead / 24.0
        pair = (60.0 * grow, 180.0 * grow) if s < RADAR else (90.0 * grow, 90.0 * grow)
        turn = 0.25 * math.pi * lead / 24.0  # density error early, flux error late
        stations.append([len(h), len(h) + 1])
        for row, sd in zip((u, v), pair):
            reach = row[1]
            if scenario == "drag_dominated":
                # Sensor noise halved, plus an along-track drag error of 600 m at 24 h
                # growing with the square of the propagation time. rho is its shared part.
                own, drag = 0.5 * sd, 600.0 * (lead / 24.0) ** 2 * row[1]
                sd = math.hypot(own, drag)
                reach = drag / sd
            h.append(row)
            sigmas.append(sd)
            loads.append((reach * math.cos(turn), reach * math.sin(turn)))
    noise = cs.shared_noise(sigmas, loads, rho)
    root = cholesky(p0)
    truth = [a + b for a, b in zip(m0, matvec(root, [rng.gauss(0, 1) for _ in range(3)]))]
    shared = [rng.gauss(0, 1), rng.gauss(0, 1)]
    y = []
    for row, sd, c in zip(h, sigmas, loads):
        own = math.sqrt(1.0 - rho * (c[0] ** 2 + c[1] ** 2)) * rng.gauss(0, 1)
        common = math.sqrt(rho) * (c[0] * shared[0] + c[1] * shared[1])
        y.append(sum(a * b for a, b in zip(row, truth)) + sd * (own + common))
    visible = sorted(rng.sample(range(len(stations)), VISIBLE))
    heading = rng.uniform(0.2, 1.3)
    warning = rng.uniform(6.0, 24.0) * 3600.0
    return {"p0": p0, "m0": m0, "h": h, "noise": noise, "stations": stations, "y": y,
            "truth": truth, "visible": visible, "heading": heading, "warning": warning,
            "own": [s * s * (1.0 - rho * (c[0] ** 2 + c[1] ** 2)) for s, c in zip(sigmas, loads)],
            "shared": [[s * math.sqrt(rho) * v for v in c] for s, c in zip(sigmas, loads)]}


def assess(state, truth, heading, warning):
    basis = cs.encounter_basis(heading)
    mean3 = state.mean()
    mean = matvec(basis, mean3)
    cov = matmul(matmul(basis, state.p), transpose(basis))
    risk = cs.breach_probability(mean, cov, BREACH_RADIUS)
    err = [a - b for a, b in zip(truth, mean3)]
    nees = sum(a * b for a, b in zip(err, matvec(state.precision, err))) / 3.0
    # Along-track phasing displaces about 3 dv t (Clohessy-Wiltshire secular term).
    dv = max(0.0, TARGET_MISS - math.hypot(*mean)) / (3.0 * warning)
    return risk, nees, dv


def screen(seed: int, rho: float, scenario: str):
    rng = random.Random(seed)
    rows = []
    for _ in range(N_CATALOG):
        case = conjunction(rng, rho, scenario)
        p0, m0, h, noise, st, y = (case[k] for k in ("p0", "m0", "h", "noise", "stations", "y"))
        truth, heading, warning = case["truth"], case["heading"], case["warning"]
        diag = [[noise[i][j] if i == j else 0.0 for j in range(len(h))] for i in range(len(h))]
        good = cs.StationFusion(p0, m0, h, noise, st, y)
        chosen = cs.greedy_schedule(good, BUDGET, case["visible"])
        same = cs.StationFusion(p0, m0, h, diag, st, y)
        for s in chosen:
            same.add(s)
        naive = cs.StationFusion(p0, m0, h, diag, st, y)
        cs.greedy_schedule(naive, BUDGET, case["visible"])
        plane = matvec(cs.encounter_basis(heading), truth)
        rows.append((math.hypot(*plane) < BREACH_RADIUS,
                     [assess(f, truth, heading, warning) for f in (good, same, naive)],
                     set(chosen) == set(naive.active)))
    return rows


def rates(rows, arm, threshold=MANEUVER_THRESHOLD):
    hot = sum(r[0] for r in rows)
    miss = sum(r[0] and r[1][arm][0] <= threshold for r in rows)
    false = [r[1][arm][2] for r in rows if not r[0] and r[1][arm][0] > threshold]
    return {"high_risk": hot, "missed": miss, "miss_rate": sig(miss / hot, 4),
            "false_maneuvers": len(false),
            "false_maneuver_rate": sig(len(false) / (len(rows) - hot), 4),
            "false_fuel_mm_per_s_per_conjunction": sig(1000 * math.fsum(false) / len(rows), 4),
            "normalized_error_squared": sig(math.fsum(r[1][arm][1] for r in rows) / len(rows), 4)}


def matched_miss(rows, arm, false_budget):
    """Miss rate when the arm's threshold is retuned to the given false-maneuver count."""
    cold = sorted((r[1][arm][0] for r in rows if not r[0]), reverse=True)
    cut = cold[false_budget]
    hot = [r[1][arm][0] for r in rows if r[0]]
    return sum(p <= cut for p in hot) / len(hot)


def mean_se(values):
    m = math.fsum(values) / len(values)
    v = math.fsum((x - m) ** 2 for x in values) / (len(values) - 1)
    return [sig(m, 4), sig(math.sqrt(v / len(values)), 2)]


def catalog_study(runs):
    summary = {}
    for i, a in enumerate(ARMS):
        table = [rates(r, i) for r in runs]
        summary[a] = {k: mean_se([t[k] for t in table]) for k in (
            "miss_rate", "false_maneuver_rate", "false_fuel_mm_per_s_per_conjunction",
            "normalized_error_squared")}
        summary[a]["miss_rate_at_correlated_false_count"] = mean_se(
            [matched_miss(r, i, rates(r, 0)["false_maneuvers"]) for r in runs])

    def paired(value):
        return {a: mean_se([value(r, i) - value(r, 0) for r in runs])
                for i, a in enumerate(ARMS) if i}

    return {
        "rho": MAIN_RHO, "catalogs": REPLICATES, "conjunctions_each": N_CATALOG,
        "high_risk_total": sum(r[0] for rows in runs for r in rows),
        "first_catalog": {a: rates(runs[0], i) for i, a in enumerate(ARMS)},
        "mean_and_standard_error": summary,
        "paired_excess_over_correlated": {
            "miss_rate": paired(lambda r, i: rates(r, i)["miss_rate"]),
            "false_maneuver_rate": paired(lambda r, i: rates(r, i)["false_maneuver_rate"]),
            "false_fuel_mm_per_s_per_conjunction": paired(
                lambda r, i: rates(r, i)["false_fuel_mm_per_s_per_conjunction"]),
            "miss_rate_at_matched_false_count": paired(
                lambda r, i: matched_miss(r, i, rates(r, 0)["false_maneuvers"]))},
        "fraction_of_schedules_unchanged_by_correlation": mean_se(
            [sum(r[2] for r in rows) / len(rows) for rows in runs])}


def independent_noise_control():
    """At rho = 0 the two models coincide, so every arm must give identical decisions."""
    rows = screen(1000, 0.0, "drag_dominated")
    return all(rates(rows, i) == rates(rows, 0) for i in range(len(ARMS)))


class Counted:
    """Float wrapper that counts multiplications and divisions."""

    ops = 0
    __slots__ = ("v",)

    def __init__(self, v):
        self.v = v.v if isinstance(v, Counted) else float(v)

    def _binary(self, o, f, cost):
        Counted.ops += cost
        return Counted(f(self.v, o.v if isinstance(o, Counted) else o))

    def __add__(self, o): return self._binary(o, lambda a, b: a + b, 0)
    __radd__ = __add__
    def __sub__(self, o): return self._binary(o, lambda a, b: a - b, 0)
    def __rsub__(self, o): return self._binary(o, lambda a, b: b - a, 0)
    def __mul__(self, o): return self._binary(o, lambda a, b: a * b, 1)
    __rmul__ = __mul__
    def __truediv__(self, o): return self._binary(o, lambda a, b: a / b, 1)
    def __rtruediv__(self, o): return self._binary(o, lambda a, b: b / a, 1)
    def __neg__(self): return Counted(-self.v)
    def __gt__(self, o): return self.v > (o.v if isinstance(o, Counted) else o)
    def __eq__(self, o): return self.v == (o.v if isinstance(o, Counted) else o)
    def __ne__(self, o): return not self == o
    __hash__ = None


def lift(a, kind):
    return [[kind(v) for v in row] for row in a]


def blackout_case(seed=7, kind=float):
    """All 12 stations active, with everything a rebuild needs."""
    case = conjunction(random.Random(seed), MAIN_RHO, "drag_dominated")
    for k in ("p0", "h", "noise", "shared"):
        case[k] = lift(case[k], kind)
    for k in ("m0", "own"):
        case[k] = [kind(v) for v in case[k]]
    state = cs.StationFusion(case["p0"], case["m0"], case["h"], case["noise"], case["stations"])
    for s in range(len(case["stations"])):
        state.add(s)
    return state, case


def rebuild_dense(case, dropped):
    rows = [i for s, st in enumerate(case["stations"]) if s not in dropped for i in st]
    h = [case["h"][i] for i in rows]
    noise = [[case["noise"][i][j] for j in rows] for i in rows]
    return cs.direct_fusion(case["p0"], h, noise)[1]


def rebuild_structured(case, dropped):
    rows = [i for s, st in enumerate(case["stations"]) if s not in dropped for i in st]
    return cs.low_rank_fusion(case["p0"], [case["h"][i] for i in rows],
                              [case["own"][i] for i in rows], [case["shared"][i] for i in rows])


def operation_counts():
    """Multiplications and divisions for one single-station blackout, 24 active rows."""
    state, case = blackout_case(kind=Counted)
    results, counts = [], []
    for run in (lambda: state.blackout_covariance((3,)), lambda: rebuild_dense(case, (3,)),
                lambda: rebuild_structured(case, (3,))):
        Counted.ops = 0
        results.append([[v.v for v in row] for row in run()])
        counts.append(Counted.ops)
    ref = results[1]
    gap = max(abs(r[i][j] - ref[i][j]) / math.sqrt(ref[i][i] * ref[j][j])
              for r in results for i in range(3) for j in range(3))
    return {"active_rows": len(state.rows), "woodbury_multiplications": counts[0],
            "dense_refactorization_multiplications": counts[1],
            "structured_rebuild_multiplications": counts[2],
            "ratio_vs_dense": sig(counts[1] / counts[0], 4),
            "ratio_vs_structured": sig(counts[2] / counts[0], 4),
            "scaled_covariances_agree_to_1e-9": gap < 1e-9}


def fault_study(window=32, nominal=6000, faulty=3000):
    """Detect a bang-bang thruster fault whose whitened residual keeps unit covariance.

    A share b2 of the unit variance sits in a +-b limit cycle, the rest is Gaussian.
    """
    rng = random.Random(4242)

    def draw(b2):
        b, rest = math.sqrt(b2), math.sqrt(1.0 - b2)
        out = []
        for _ in range(window):
            z = [rng.gauss(0, 1), rng.gauss(0, 1)]
            if b2:
                z = [rest * v + (b if rng.random() < 0.5 else -b) for v in z]
            out.append(z)
        return cs.window_statistics(out)

    base = [draw(0.0) for _ in range(nominal)]
    k = nominal // 100
    means = sorted(s for s, _ in base)
    lo, hi, lo2, hi2 = means[k], means[-k], means[k // 2], means[-(k // 2)]
    # The fourth moment follows scale too, so test the kurtosis m4 / m2^2 from below.
    kurt = sorted(f / s ** 2 for s, f in base)[k]
    out = {"window_residuals": window, "false_alarm_rate": 0.01, "gaussian_fourth_moment": 3,
           "mean_square_nominal": sig(math.fsum(means) / nominal, 3), "faults": {}}
    for share in (F(3, 10), F(1, 2), F(4, 5)):
        bad = [draw(float(share)) for _ in range(faulty)]
        out["faults"][str(share)] = {
            "fourth_moment_exact": str(3 - 2 * share ** 2),
            "mean_square": sig(math.fsum(s for s, _ in bad) / faulty, 3),
            "power_chi_square_upper": sig(sum(s > hi for s, _ in bad) / faulty, 3),
            "power_chi_square_lower": sig(sum(s < lo for s, _ in bad) / faulty, 3),
            "power_chi_square_two_sided": sig(
                sum(s < lo2 or s > hi2 for s, _ in bad) / faulty, 3),
            "power_kurtosis": sig(sum(f / s ** 2 < kurt for s, f in bad) / faulty, 3)}
    return out


def information_audit():
    law, slope, s = cs.fault_residual_law()
    fault = cs.grounding_audit(cs.fault_audit_joint(law, slope))
    control = cs.grounding_audit(cs.fault_audit_joint(law, slope, independent=True))
    bounds = cs.retention_confidence_bounds(384)
    return {
        "same_covariance_fault": {
            "identity_holds": fault["identity_holds"],
            "record_information_bits": sig(fault["record_information"].bits(), 8),
            "score_information_bits": sig(fault["score_information"].bits(), 8),
            "lost_bits_exact": str(fault["lost"].rational_bits())},
        "independent_residual_control": {
            "identity_holds": control["identity_holds"],
            "lost_bits_exact": str(control["lost"].rational_bits())},
        "calibration_floor_99pct_retention_95pct_confidence": {
            "n": cs.calibration_floor(),
            "confidence_at_383": sig(float(bounds[383][1]), 7),
            "confidence_at_384": sig(float(bounds[384][0]), 7)}}


def compute() -> dict:
    runs = pmap(screen, [(1000 + k, MAIN_RHO, name) for name in SCENARIOS
                         for k in range(REPLICATES)])
    studies = {name: catalog_study(runs[i * REPLICATES:(i + 1) * REPLICATES])
               for i, name in enumerate(SCENARIOS)}
    return {"benchmark": "conjunction_schur",
            "settings": {"breach_radius_m": BREACH_RADIUS, "stations": RADAR + OPTICAL,
                         "visible": VISIBLE, "tasked": BUDGET,
                         "maneuver_threshold": MANEUVER_THRESHOLD},
            "scenarios": studies,
            "arms_identical_at_zero_correlation": independent_noise_control(),
            "blackout_update": operation_counts(),
            "non_gaussian_fault": fault_study(), "information_audit": information_audit()}


if __name__ == "__main__":
    write("bench2_conjunction_schur.json", compute())
