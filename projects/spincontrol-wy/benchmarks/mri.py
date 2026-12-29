"""Benchmark 1: broadband, B1-tolerant MRI pulses.

Coil: peak B1 20 uT (852 Hz for protons).  Ensemble: B1 scale 0.8..1.2 and offset -500..+500 Hz.
Tissue: white matter at 3 T, T1 = 832 ms, T2 = 79.6 ms.  Pulses are optimised on a coarse grid and
scored on a denser one, always with the exact propagator, whatever scheme designed them.

Three tasks, because the reference pulses are built for different ones:
  excite   z -> x                     90 degree excitation with defined phase
  refocus  rotation by 180 about x    refocusing of any transverse phase (no crushers needed)
  invert   z -> -z                    inversion; also the crushed spin-echo amplitude
"""
from common import SEED, parallel, random_start

import numpy as np
from scipy.optimize import minimize

from spincontrol_wy import baselines
from spincontrol_wy.optimizer import (Ensemble, PulseProblem, rk4_bloch, rotation_quaternion,
                                      solve)
from spincontrol_wy.propagator import (bloch_affine, bloch_propagate, expm_batch,
                                       llg_propagate, propagate_quaternions, quaternion_rotate)

GAMMA = 2 * np.pi * 42.577478518e6                         # rad/s/T, proton
B1_PEAK = 20e-6
PEAK = GAMMA * B1_PEAK
T1, T2 = 0.832, 0.0796
HZ = 2 * np.pi
TRAIN = Ensemble.grid(np.linspace(0.8, 1.2, 7), HZ * np.linspace(-500, 500, 21))
TEST = Ensemble.grid(np.linspace(0.8, 1.2, 21), HZ * np.linspace(-500, 500, 81))
RELAX = Ensemble.grid(np.linspace(0.8, 1.2, 9), HZ * np.linspace(-500, 500, 21))
Z, X = np.array([0.0, 0, 1]), np.array([1.0, 0, 0])
LEVITT_TIME = 2 * np.pi / PEAK
TASKS = {
    "excite": {"target": (Z, X), "duration": 2e-3},
    "refocus": {"target": rotation_quaternion(X, np.pi), "duration": 4e-3},
    "invert": {"target": (Z, -Z), "duration": LEVITT_TIME},
}
SCHEMES = {"exact": "exact", "rk4": "rk4_bloch", "cayley": "cayley_bloch"}
STARTS = 7
SAR_WEIGHTS = (0.0, 0.01, 0.03, 0.1, 0.3, 1.0)
WALL_SLICES = (4, 8, 16)


def scheme_for(name, task):
    """RK4 integrates the Bloch vector for state transfer and the Schroedinger equation for gates."""
    return "rk4_spinor" if name == "rk4" and task == "refocus" else SCHEMES[name]


def energy(u, dt):
    """Integral of |B1|^2 in uT^2 ms."""
    return float(np.sum(np.sum(u * u, axis=1) * dt) / GAMMA ** 2 * 1e15)


def bloch_map(u, dt, ensemble, t1, t2):
    """Affine 4x4 map of the whole pulse for every member."""
    out = np.broadcast_to(np.eye(4), (len(ensemble.b1), 4, 4))
    for k in range(len(u)):
        h = np.column_stack([ensemble.b1 * u[k, 0], ensemble.b1 * u[k, 1], ensemble.off])
        out = expm_batch(bloch_affine(h, 1 / t1, 1 / t2) * dt[k]) @ out
    return out


def score(task, u, dt):
    """Fidelity on the test grid without and with relaxation."""
    dt = np.broadcast_to(np.asarray(dt, dtype=float), (len(u),))
    target = TASKS[task]["target"]
    coherent = PulseProblem(TEST, dt, len(u), target, PEAK).fidelity(u)
    affine = bloch_map(u, dt, RELAX, T1, T2)
    if task == "refocus":
        ideal = np.diag([1.0, -1.0, -1.0])
        relaxed = 0.25 * (1 + np.einsum("ab,mab->m", ideal, affine[:, :3, :3]))
    else:
        start, goal = target
        relaxed = 0.5 * (1 + (affine[:, :3, :3] @ start + affine[:, :3, 3]) @ goal)
    q, _ = propagate_quaternions(u, dt, TEST.b1, TEST.off)
    final = quaternion_rotate(q[-1], Z)
    out = {"duration_ms": float(np.sum(dt) * 1e3), "energy_uT2ms": energy(u, dt),
           "peak_uT": float(np.max(np.hypot(u[:, 0], u[:, 1])) / GAMMA * 1e6),
           "mean": float(np.mean(coherent)), "worst": float(np.min(coherent)),
           "mean_relaxed": float(np.mean(relaxed)), "worst_relaxed": float(np.min(relaxed))}
    if task == "excite":
        out["worst_transverse_magnitude"] = float(np.min(np.hypot(final[0], final[1])))
    else:
        out["worst_crushed_echo"] = float(np.min(0.5 * (1 - final[2])))
    return out


def _score_job(item):
    task, _, u, dt = item
    return score(task, u, dt)


def rotate_phase(u, phase):
    c, s = np.cos(phase), np.sin(phase)
    return np.column_stack([c * u[:, 0] - s * u[:, 1], s * u[:, 0] + c * u[:, 1]])


def best_phase(task, u, dt, ensemble):
    """Give a reference pulse the constant RF phase that suits the target best."""
    q, _ = propagate_quaternions(u, dt, ensemble.b1, ensemble.off)
    if task == "invert":
        return u
    if task == "excite":
        mean = quaternion_rotate(q[-1], Z).mean(axis=1)
        return rotate_phase(u, -np.arctan2(mean[1], mean[0]))
    second = np.einsum("im,jm->ij", q[-1][1:3], q[-1][1:3])  # maximise the mean of (n.q)^2
    axis = np.linalg.eigh(second)[1][:, -1]
    return rotate_phase(u, -np.arctan2(axis[1], axis[0]))


def tune_bir4(job):
    """Best BIR-4 for one duration: grid search, then a simplex refinement of the worst case."""
    task, duration = job
    theta = np.pi / 2 if task == "excite" else np.pi
    target = TASKS[task]["target"]

    def pulse(x, n):
        sweep, beta, kappa = np.exp(x[0]), np.exp(x[1]), np.pi / 2 / (1 + np.exp(-x[2]))
        u, dt = baselines.bir4(theta, PEAK, duration, HZ * sweep, beta, kappa, n)
        return best_phase(task, u, dt, TRAIN), dt

    def worst(x):
        u, dt = pulse(x, 256)
        return 1 - float(np.min(PulseProblem(TRAIN, dt, 256, target, PEAK).fidelity(u)))

    grid = [(np.log(s), np.log(b), k) for s in (1e3, 2e3, 4e3, 8e3, 16e3) for b in (3, 6, 10)
            for k in (-0.5, 1.0, 3.0)]
    seeds = sorted(grid, key=worst)[:3]
    fits = [minimize(worst, s, method="Nelder-Mead", options={"maxfev": 200, "xatol": 1e-3,
                                                             "fatol": 1e-6}) for s in seeds]
    fit = min(fits, key=lambda f: f.fun)
    u, dt = pulse(fit.x, 1024)
    return u, dt, float(fit.fun)


def design(job):
    """One optimisation from one random start.  Returns the waveform and what the designer sees."""
    task, scheme, n, sar, start = job
    spec = TASKS[task]
    dt = spec["duration"] / n
    u = random_start((1, list(TASKS).index(task), start), n, PEAK)
    kind = scheme_for(scheme, task)
    for p, rounds in ((1, 2), (4, 1), (12, 2)):
        problem = PulseProblem(TRAIN, dt, n, spec["target"], PEAK, scheme=kind, p=p, sar=sar)
        u = solve(problem, u, maxiter=250, rounds=rounds).u
    believed = problem.fidelity(u)
    objective = problem.loss_and_grad(u)[0]
    return u, objective, float(np.mean(believed)), float(np.min(believed))


INTEGRATORS = ("euler", "rk4", "rk4_quarter_step", "explicit_cayley", "implicit_midpoint", "exact",
               "explicit_cayley_q15_truncated", "explicit_cayley_q15_nearest")
DAMPING = {"strong_damping": (0.5, 0.5), "weak_damping": (0.5, 0.005)}
DRIFT_STEPS = 4096


def norm_drift(job):
    """Loss of |s| over 4096 LLG steps, |H| = 1, dt = 1, field axis cycling among three directions.

    The fixed-point rows repeat the Cayley step in 16-bit arithmetic, where truncation (but not
    rounding to nearest) does destroy the norm.
    """
    (gamma, alpha), name = DAMPING[job[0]], job[1]
    axes = np.array([[1, 2, 2], [2, -2, 1], [-2, -1, 2]]) / 3.0
    s, scale = np.array([0.6, 0.0, 0.8]), 2.0 ** 15
    field = axes[np.arange(DRIFT_STEPS) % 3]
    if name == "exact":
        s = llg_propagate(s, field, 1.0, gamma, alpha)[-1]
    for h in field if name != "exact" else ():
        if name == "euler":
            s = s + baselines.llg_rhs(s, h, gamma, alpha)
        elif name == "rk4":
            s = baselines.llg_rk4(s, h, 1.0, gamma, alpha)
        elif name == "rk4_quarter_step":
            for _ in range(4):
                s = baselines.llg_rk4(s, h, 0.25, gamma, alpha)
        elif name == "implicit_midpoint":
            s = baselines.llg_implicit_midpoint(s, h, 1.0, gamma, alpha)
        else:
            s = baselines.llg_explicit_cayley(s, h, 1.0, gamma, alpha)
        if name.endswith("truncated"):
            s = np.trunc(s * scale) / scale
        elif name.endswith("nearest"):
            s = np.round(s * scale) / scale
        if np.max(np.abs(s)) > 1e3:
            return "diverged"
    return abs(float(np.linalg.norm(s)) - 1)


def substeps_for_accuracy(u, dt):
    """Substeps per slice that RK4 and Cayley need to reach a given error in the final Bloch vector.

    Error is the largest over the training ensemble, against the exact propagator.
    """
    n = len(u)
    q, _ = propagate_quaternions(u, dt, TRAIN.b1, TRAIN.off)
    exact = quaternion_rotate(q[-1], Z)
    out = {}
    for name in ("rk4_bloch", "cayley_bloch"):
        errors = {}
        for parts in (1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 512, 1024):
            v, step = baselines.split(u, dt, parts)
            if name == "rk4_bloch":
                final = rk4_bloch(v, step, TRAIN.b1, TRAIN.off, Z)[0][-1]
            else:
                q, _ = propagate_quaternions(v, step, TRAIN.b1, TRAIN.off, name)
                final = quaternion_rotate(q[-1], Z)
            errors[parts] = float(np.max(np.linalg.norm(final - exact, axis=0)))
        out[name] = {"slices": n, "error_one_step_per_slice": errors[1],
                     "substeps": {f"{tol:g}": next((k for k, e in errors.items() if e <= tol), None)
                                  for tol in (1e-2, 1e-4, 1e-6, 1e-8, 1e-10)}}
    return out


def run():
    """Return (deterministic results, waveforms)."""
    jobs = [(task, scheme, n, 0.0, s) for task in TASKS for scheme in SCHEMES for n in (32, 256)
            for s in range(STARTS)]
    jobs += [("excite", scheme, n, 0.0, s) for scheme in SCHEMES for n in WALL_SLICES
             for s in range(STARTS)]
    jobs += [("excite", "exact", 64, w, s) for w in SAR_WEIGHTS for s in range(STARTS)]
    jobs.sort(key=lambda j: -j[2])
    designs = {}
    for job, out in zip(jobs, parallel(design, jobs)):
        designs.setdefault(job[:4], []).append(out)
    pulses, tasks, wall, frontier = {}, {task: {} for task in TASKS}, [], []
    picked = []                                             # (task, name, u, dt, extra columns)
    for (task, scheme, n, sar), runs in sorted(designs.items()):
        u, _, mean, worst = min(runs, key=lambda r: r[1])   # chosen by the designer's own loss
        dt = np.full(n, TASKS[task]["duration"] / n)
        extra = {"believed_mean": mean, "believed_worst": worst, "scheme": scheme, "slices": n,
                 "sar_weight": sar, "radians_per_slice": float(np.max(TRAIN.b1) * PEAK * dt[0])}
        picked.append((task, f"{scheme}_N{n}" + (f"_sar{sar:g}" if n == 64 else ""), u, dt, extra))
    tuned = parallel(tune_bir4, [(t, d) for t in TASKS for d in (2e-3, 4e-3, 8e-3)])
    for i, task in enumerate(TASKS):
        theta = np.pi / 2 if task == "excite" else np.pi
        reference = {"hard": baselines.hard(theta, PEAK),
                     "corpse_in_bb1": baselines.corpse_in_bb1(theta, PEAK),
                     "bir4_tuned": min(tuned[3 * i:3 * i + 3], key=lambda r: r[2])[:2]}
        if task != "excite":
            reference["composite_90x180y90x"] = baselines.levitt_180(PEAK)
        for name, (u, dt) in reference.items():
            picked.append((task, name, best_phase(task, u, dt, TRAIN), dt, {}))
    drift_jobs = [(d, name) for d in DAMPING for name in INTEGRATORS]
    drift = parallel(norm_drift, drift_jobs)
    scores = parallel(_score_job, [item[:4] for item in picked])
    for (task, name, u, dt, extra), row in zip(picked, scores):
        row = {**row, **extra}
        pulses[f"mri_{task}_{name}"] = (u, dt)
        n = extra.get("slices")
        if n == 64:
            frontier.append(row)
        elif n is None or n in (32, 256):
            tasks[task][name] = row
        if task == "excite" and n not in (None, 64):
            wall.append(row)
    frontier.sort(key=lambda r: r["sar_weight"])
    wall.sort(key=lambda r: (r["scheme"], r["slices"]))
    accuracy = {f"N{n}": substeps_for_accuracy(*pulses[f"mri_excite_exact_N{n}"]) for n in (8, 32)}
    result = {
        "substeps_for_accuracy": accuracy,
        "settings": {"peak_B1_uT": B1_PEAK * 1e6, "b1_scale": [0.8, 1.2], "offset_Hz": [-500, 500],
                     "T1_ms": T1 * 1e3, "T2_ms": T2 * 1e3, "starts": STARTS, "seed": SEED},
        "tasks": tasks, "step_size_wall": wall, "sar_frontier": frontier,
        "norm_drift_4096_steps": {d: {name: v for (dd, name), v in zip(drift_jobs, drift) if dd == d}
                                  for d in DAMPING},
    }
    return result, pulses


if __name__ == "__main__":
    import json
    import time

    begin = time.perf_counter()
    res, _ = run()
    for name, rows in res["tasks"].items():
        print(name)
        for key, r in sorted(rows.items(), key=lambda kv: kv[1]["worst"]):
            print(f"  {key:22s} T={r['duration_ms']:.2f} E={r['energy_uT2ms']:6.0f} mean={r['mean']:.5f} "
                  f"worst={r['worst']:.5f} relaxed={r['mean_relaxed']:.5f}/{r['worst_relaxed']:.5f} "
                  f"believed={r.get('believed_mean', float('nan')):.5f}/{r.get('believed_worst', float('nan')):.5f}",
                  {k: round(v, 4) for k, v in r.items() if k.startswith("worst_t") or k.startswith("worst_c")})
    for r in res["step_size_wall"]:
        print(r["scheme"], r["slices"], f"{r['radians_per_slice']:.2f} true {r['mean']:.4f}/{r['worst']:.4f} "
              f"believed {r['believed_mean']:.4f}/{r['believed_worst']:.4f}")
    for r in res["sar_frontier"]:
        print(r["sar_weight"], f"E={r['energy_uT2ms']:.0f} {r['mean']:.4f}/{r['worst']:.4f}")
    print(json.dumps(res["norm_drift_4096_steps"], indent=1), time.perf_counter() - begin, "s")
