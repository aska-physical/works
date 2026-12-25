# SPDX-License-Identifier: Apache-2.0
"""Benchmark 1: 100,000 attitude steps, detumble then micro-pointing. Synthetic only.

Gyro samples are held constant over each step, so the exact answer is the ordered product
of the step rotations. The reference evaluates that product with 50 decimal digits. Errors
from sampling a changing rate are common to every method here and are not measured.
"""
from __future__ import annotations

import math
import sys
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from _common import pmap, sig, write  # noqa: E402
from orbitschur_flight import attitude_wy as att  # noqa: E402

N_PHASE = 50_000
DT = 0.125
GYRO_LSB = 2.0 ** -44  # rad/s, fine enough to represent micro-pointing rates


def campaign():
    """Integer gyro counts, so the input does not depend on the platform libm."""
    def count(x):
        return round(x / GYRO_LSB) * GYRO_LSB

    tumble, micro = [], []
    for k in range(N_PHASE):
        fade = 1.0 - k / N_PHASE
        a = 0.02 * k
        tumble.append((count(0.15 * fade * math.cos(a)), count(0.15 * fade * math.sin(a)),
                       count(0.58 * fade)))
    for k in range(N_PHASE):
        if k % 16 == 0:
            micro.append((0.0, 0.0, 0.0))
        elif k % 16 == 1:
            micro.append((GYRO_LSB, 0.0, -GYRO_LSB))
        else:
            j = 4e-6 * math.sin(0.01 * k)
            micro.append((count(1.6e-5 + j), count(-0.8e-5), count(1.2e-5 - j)))
    return tumble, micro


def reference(q0, rates):
    """50-digit product of the exact held-rate rotations."""
    with localcontext() as ctx:
        ctx.prec = 50
        q = [D(x) for x in q0]
        half = D(DT) / 2
        for w in rates:
            v = [half * D(c) for c in w]
            h2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
            cm1, k, tc, ts, n = D(0), D(1), D(1), D(1), 0
            while True:
                n += 2
                tc = -tc * h2 / (n * (n - 1))
                ts = -ts * h2 / (n * (n + 1))
                cm1 += tc
                k += ts
                if abs(tc) < D("1e-48"):
                    break
            inc = att._increment(q, (cm1, k * v[0], k * v[1], k * v[2]))
            q = [a + b for a, b in zip(q, inc)]
        return tuple(q)


def quat_error(truth, q) -> float:
    """Rotation angle between the reference and q in arcsec, computed without cancellation."""
    with localcontext() as ctx:
        ctx.prec = 50
        t = (truth[0], -truth[1], -truth[2], -truth[3])
        p = [D(x) for x in q]
        r = att._increment(t, p)
        v = float((r[1] * r[1] + r[2] * r[2] + r[3] * r[3]).sqrt())
        return 2.0 * math.atan2(v, abs(float(r[0]))) * att.ARCSEC


def dcm(q):
    w, x, y, z = q
    return ((w*w + x*x - y*y - z*z, 2*(x*y - w*z), 2*(x*z + w*y)),
            (2*(x*y + w*z), w*w - x*x + y*y - z*z, 2*(y*z - w*x)),
            (2*(x*z - w*y), 2*(y*z + w*x), w*w - x*x - y*y + z*z))


def dcm_error(truth, r) -> float:
    with localcontext() as ctx:
        ctx.prec = 50
        a, b = dcm(truth), [[D(x) for x in row] for row in r]
        e = [[sum(a[k][i] * b[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
        v = float(((e[2][1]-e[1][2])**2 + (e[0][2]-e[2][0])**2 + (e[1][0]-e[0][1])**2).sqrt())
        return math.atan2(v, float(e[0][0] + e[1][1] + e[2][2] - 1)) * att.ARCSEC


def norm_drift(q, one=1) -> float:
    n2 = sum((F(x) / one) ** 2 for x in q)
    return abs(float(n2 - 1)) / 2


def ortho_drift(r) -> float:
    m = [[F(x) for x in row] for row in r]
    return math.sqrt(sum(float(sum(m[k][i] * m[k][j] for k in range(3)) - (i == j)) ** 2
                         for i in range(3) for j in range(3)))


def run_phase(q0, rates):
    truth = reference(q0, rates)
    out = {}
    wy = att.propagate(q0, rates, DT)
    out["householder_wy_python"] = [quat_error(truth, wy), norm_drift(wy)]
    c = att.propagate(q0, rates, DT, native=True)
    out["householder_wy_c99"] = [quat_error(truth, c), norm_drift(c)]
    r = att.rodrigues(dcm(q0), rates, DT)
    out["rodrigues_dcm_guarded"] = [dcm_error(truth, r), ortho_drift(r)]
    for normalize in (False, True):
        q = att.rk4(q0, rates, DT, normalize=normalize)
        out["rk4_normalized" if normalize else "rk4_raw"] = [quat_error(truth, q), norm_drift(q)]
    start = tuple(round(x * att.Q15_ONE) for x in q0)
    for mode in att.Q15_MODES:
        q = att.propagate_q15(start, rates, DT, mode, native=True)
        out[f"q15_{mode}"] = [quat_error(truth, q), norm_drift(q, att.Q15_ONE)]
    identical = c == wy
    table = {k: {"pointing_error_arcsec": sig(a, 3), "norm_or_orthogonality_drift": sig(b, 3)}
             for k, (a, b) in out.items()}
    turned = math.fsum(math.hypot(*w) * DT for w in rates)
    return table, identical, turned


def damped_products(n=64, rate=(0.0, 0.0, 0.08), gamma=math.log(2.0)):
    """Accumulate n aligned factors with |q| = 1/2, raw and with a polar step after each."""
    g, _ = att.rank1_factor(rate, DT, gamma)
    ideal, _ = att.rank1_factor((0.0, 0.0, rate[2] * n), DT)

    def mul(a, b):
        return tuple(tuple(a[i][0] * b[0][j] + a[i][1] * b[1][j] for j in (0, 1)) for i in (0, 1))

    raw = safe = ((1 + 0j, 0j), (0j, 1 + 0j))
    for _ in range(n):
        raw, safe = mul(raw, g), att.polar_unitary(mul(safe, g))
    sizes = sorted(abs(raw[i][i]) for i in (0, 1))  # aligned with z, so diagonal
    gap = max(abs(safe[i][j] - ideal[i][j]) for i in (0, 1) for j in (0, 1))
    unit = max(abs(sum(safe[k][i].conjugate() * safe[k][j] for k in (0, 1)) - (i == j))
               for i in (0, 1) for j in (0, 1))
    return sizes[1] / sizes[0], gap, unit


def compute() -> dict:
    tumble, micro = campaign()
    q0 = (0.5, 0.5, 0.5, 0.5)
    phases, same = {}, True
    cases = {"detumble": tumble, "micro_pointing": micro, "full": tumble + micro}
    done = pmap(run_phase, [(q0, rates) for rates in cases.values()])
    for (name, rates), (table, identical, turned) in zip(cases.items(), done):
        same &= identical
        phases[name] = {"steps": len(rates), "path_length_arcsec": sig(turned * att.ARCSEC),
                        "methods": table}

    deadband = float(att.q15_rate_deadband())
    below = sum(all(abs(c) * DT < deadband for c in w) for w in micro)
    unguarded = 0
    for w in micro:
        try:
            att.rodrigues(dcm(q0), [w], DT, guard=False)
        except ZeroDivisionError:
            unguarded += 1
    static = att.propagate_q15((16384,) * 4, micro, DT, "naive", native=True) == (16384,) * 4

    small = {}
    for k in (4, 8, 12, 16):
        th = 10.0 ** -k
        t = F(th)
        exact = t * t / 2 - t ** 4 / 24 + t ** 6 / 720
        small[f"1e-{k}"] = {
            "relative_error_1_minus_cos": sig(abs(float((F(1.0 - math.cos(th)) - exact) / exact)), 2),
            "relative_error_expm1_form": sig(abs(float(
                (F(att.one_minus_q(0.0, th).real) - exact) / exact)), 2)}

    sticky = {}
    for q in (F(1, 2), F(4, 5), F(9, 10), F(15, 16), F(31, 32), F(99, 100), F(255, 256)):
        i = att.sticky_interval(q)
        sticky[str(q)] = {"interval_lsb": [i.lo, i.hi], "values": i.count,
                          "R_stick": i.radius,
                          "attitude_floor_arcsec": sig(2 * i.radius / 32768 * att.ARCSEC)}
    kappa, gap, unit = damped_products()
    return {
        "benchmark": "attitude_wy",
        "dt_s": DT,
        "reference": "50-digit decimal product of held-rate rotations",
        "phases": phases,
        "c99_bit_identical_to_python": same,
        "zero_rate_steps_where_unguarded_rodrigues_divides_by_zero": unguarded,
        "q15_naive_deadband": {
            "per_axis_threshold_arcsec_per_step": sig(deadband * att.ARCSEC),
            "micro_steps_entirely_below_threshold": below,
            "state_never_moved_during_micro_pointing": static},
        "relative_error_of_1_minus_cos_theta": small,
        "sticky_floor_ties_away": sticky,
        "aligned_damped_product_q_half_n64": {
            "exact_condition_number": str(att.aligned_condition(F(1, 2), 64)),
            "accumulated_factor_condition_float64": sig(kappa),
            "small_eigenvalue_if_only_1_minus_q_pow_n_is_stored": 1.0 - (1.0 - 0.5 ** 64),
            "polar_each_step_unitarity_defect": sig(unit, 2),
            "polar_each_step_max_entry_error_vs_pure_rotation": sig(gap, 2)},
    }


if __name__ == "__main__":
    write("bench1_attitude_wy.json", compute())
