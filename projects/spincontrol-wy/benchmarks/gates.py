"""Benchmark 2: single-qubit X and H gates under amplitude and detuning errors.

Error plane: amplitude error -10%..+10%, detuning -10%..+10% of the peak Rabi frequency.
Infidelity is 1 - |tr V* U|^2 / 4 (entanglement infidelity); the average gate infidelity is 2/3 of
it.  Times are in units of 1/Omega_peak, so a plain pi pulse lasts pi.

The composite pulses are rotations about transverse axes.  They realise H as a y rotation by 90
degrees plus a frame change ("virtual Z"), which costs no time and has no error.  The optimised
pulses are reported for that same task and also for the full H without any frame change.
"""
from common import SEED, parallel, random_start

import numpy as np

from spincontrol_wy import baselines
from spincontrol_wy.optimizer import Ensemble, PulseProblem, rotation_quaternion, solve
from spincontrol_wy.propagator import bloch_affine, expm_batch

RANGE = 0.1
TRAIN = Ensemble.grid(np.linspace(0.9, 1.1, 9), np.linspace(-0.1, 0.1, 9))
GATES = {"X": rotation_quaternion([1, 0, 0], np.pi),
         "H_virtual_z": rotation_quaternion([0, 1, 0], np.pi / 2),
         "H_direct": rotation_quaternion([1, 0, 1], np.pi)}
DURATIONS = (4, 5, 6, 7, 8)                                   # multiples of pi / Omega_peak
SLICES = 64
COARSE = 12
STARTS = 7
STARTS_X6 = 21                                             # the scheme comparison needs statistics
RABI = 2 * np.pi * 25e6                                    # rad/s, to convert times to seconds


def error_plane(u, dt, target, points):
    """Infidelity on a grid: rows are amplitude errors, columns are detunings."""
    axis = np.linspace(-RANGE, RANGE, points)
    grid = Ensemble.grid(1 + axis, axis)
    return (1 - PulseProblem(grid, dt, len(u), target, 1.0).fidelity(u)).reshape(points, points)


def area_below(infidelity, threshold):
    """Fraction of the error plane below ``threshold``.

    Along each row the crossings are located by linear interpolation, then rows are integrated by
    the trapezoidal rule, so the result converges with the square of the grid spacing.
    """
    v = infidelity - threshold
    a, b = v[:, :-1], v[:, 1:]
    with np.errstate(divide="ignore", invalid="ignore"):
        partial = np.where(a <= 0, a / (a - b), b / (b - a))
    cell = np.where((a <= 0) & (b <= 0), 1.0, np.where((a > 0) & (b > 0), 0.0, partial))
    row = np.mean(cell, axis=1)
    return float((np.sum(row) - 0.5 * (row[0] + row[-1])) / (len(row) - 1))


def design(job):
    gate, scheme, n, length, start = job
    dt = length * np.pi / n
    u = random_start((2, list(GATES).index(gate), start), n, 1.0)
    for p, rounds in ((1, 2), (4, 2), (12, 4)):
        problem = PulseProblem(TRAIN, dt, n, GATES[gate], 1.0, scheme=scheme, p=p)
        u = solve(problem, u, maxiter=250, rounds=rounds).u
    return u, problem.loss_and_grad(u)[0], float(np.max(np.abs(1 - problem.fidelity(u))))


def relaxed_infidelity(u, dt, target, t1, t2, amplitude=0.0, detuning=0.0):
    """Entanglement infidelity including T1/T2, all in units of 1/Omega_peak."""
    dt = np.broadcast_to(np.asarray(dt, dtype=float), (len(u),))
    field = np.column_stack([(1 + amplitude) * u, np.full(len(u), detuning)])
    total = np.eye(4)
    for step in expm_batch(bloch_affine(field, 1 / t1, 1 / t2) * dt[:, None, None]):
        total = step @ total
    q, v = target[0], target[1:]
    cross = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    ideal = (q * q - v @ v) * np.eye(3) + 2 * np.outer(v, v) + 2 * q * cross
    return float(0.75 - 0.25 * np.sum(ideal * total[:3, :3]))


def coherence_needed(u, dt, target, threshold=1e-4):
    """Smallest T1 = T2 (in 1/Omega_peak) giving ``threshold`` for a perfectly calibrated pulse."""
    if relaxed_infidelity(u, dt, target, 1e12, 1e12) >= threshold:
        return None
    low, high = 1.0, 1e12
    for _ in range(80):
        mid = np.sqrt(low * high)
        low, high = (mid, high) if relaxed_infidelity(u, dt, target, mid, mid) > threshold \
            else (low, mid)
    return high


def score(job):
    gate, u, dt = job
    target = GATES[gate]
    dt = np.broadcast_to(np.asarray(dt, dtype=float), (len(u),))
    coarse, fine = error_plane(u, dt, target, 101), error_plane(u, dt, target, 201)
    length = float(np.sum(dt))
    need = coherence_needed(u, dt, target)
    corners = [relaxed_infidelity(u, dt, target, 100e-6 * RABI, 100e-6 * RABI, a, d)
               for a in (-RANGE, 0, RANGE) for d in (-RANGE, 0, RANGE)]
    return {"duration_pi": length / np.pi,
            "energy_pi": float(np.sum(np.sum(u * u, axis=1) * dt) / np.pi),
            "peak_rabi": float(np.max(np.hypot(u[:, 0], u[:, 1]))),
            "area_1e-4": area_below(fine, 1e-4), "area_1e-3": area_below(fine, 1e-3),
            "area_change_on_refinement": max(abs(area_below(fine, t) - area_below(coarse, t))
                                             for t in (1e-4, 1e-3)),
            "worst": float(np.max(fine)), "mean": float(np.mean(fine)),
            "nominal": float(fine[100, 100]),
            "duration_ns_at_25MHz": length / RABI * 1e9,
            "T1_T2_us_needed_for_1e-4": None if need is None else need / RABI * 1e6,
            "worst_with_T1_T2_100us": max(corners)}


def run():
    jobs = [(g, "exact", SLICES, d, s) for g in GATES for d in DURATIONS for s in range(STARTS)
            if (g, d) != ("X", 6)]
    jobs += [("X", scheme, n, 6, s) for scheme in ("rk4_spinor", "cayley_spinor", "exact")
             for n, starts in ((COARSE, STARTS), (SLICES, STARTS_X6)) for s in range(starts)]
    jobs.sort(key=lambda j: -j[2] * j[3])
    designs = {}
    for job, out in zip(jobs, parallel(design, jobs)):
        designs.setdefault(job[:4], []).append(out)
    items, extra = [], []
    for (gate, scheme, n, length), runs in sorted(designs.items()):
        u, _, believed = min(runs, key=lambda r: r[1])
        items.append((gate, u, np.full(n, length * np.pi / n)))
        extra.append({"name": f"{scheme}_{length}pi_N{n}", "believed_worst": believed,
                      "starts": len(runs), "median_believed_worst": float(np.median([r[2] for r in runs])),
                      "starts_below_1e-4": sum(r[2] < 1e-4 for r in runs)})
    for gate, theta, phase in (("X", np.pi, 0.0), ("H_virtual_z", np.pi / 2, np.pi / 2)):
        for name in ("hard", "sk1", "bb1", "corpse", "corpse_in_bb1"):
            u, dt = getattr(baselines, name)(theta, 1.0, phase)
            items.append((gate, u, dt))
            extra.append({"name": name})
    gates, pulses = {g: {} for g in GATES}, {}
    for (gate, u, dt), info, row in zip(items, extra, parallel(score, items)):
        name = info.pop("name")
        gates[gate][name] = {**row, **info}
        pulses[f"gate_{gate}_{name}"] = (u, dt)
    settings = {"amplitude_error": RANGE, "detuning_over_peak_rabi": RANGE, "starts": STARTS,
                "starts_X_6pi": STARTS_X6, "seed": SEED, "infidelity": "1 - |tr V* U|^2 / 4"}
    return {"settings": settings, "gates": gates}, pulses


if __name__ == "__main__":
    import time

    begin = time.perf_counter()
    for gate, rows in run()[0]["gates"].items():
        print(gate)
        for key, r in sorted(rows.items(), key=lambda kv: kv[1]["area_1e-4"]):
            need = r["T1_T2_us_needed_for_1e-4"]
            print(f"  {key:26s} T={r['duration_pi']:.2f}pi E={r['energy_pi']:.2f} A4={r['area_1e-4']:.4f} "
                  f"A3={r['area_1e-3']:.4f} (+-{r['area_change_on_refinement']:.0e}) worst={r['worst']:.2e} "
                  f"nom={r['nominal']:.1e} believed={r.get('believed_worst', float('nan')):.1e} "
                  f"hits={r.get('starts_below_1e-4')}/{r.get('starts')} med={r.get('median_believed_worst', float('nan')):.1e} need={need and round(need)}us w100us={r['worst_with_T1_T2_100us']:.1e}")
    print(time.perf_counter() - begin, "s")
