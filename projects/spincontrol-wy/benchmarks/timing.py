"""Wall-clock measurements, single thread.  Not deterministic; kept apart from the other results.

Competing variants are timed in alternation and the fastest repeat of each is kept, which is the
estimate least disturbed by other load on the machine.

All native schemes share one vectorised C kernel design, so their ratios compare the mathematics.
The NumPy rows compare the closed-form gradient with the general-purpose route (batched matrix
exponential plus its block-triangular Frechet derivative) in the same language.
"""
from common import RESULTS, random_start

import json
import time

import numpy as np

import mri
from spincontrol_wy import native
from spincontrol_wy.optimizer import BlochProblem, PulseProblem, solve
from spincontrol_wy.propagator import llg_sl2, prefix_scan, sequential_scan


def fastest(functions, repeats):
    """Fastest single call in seconds for every named function, measured round robin."""
    best = dict.fromkeys(functions, np.inf)
    for _ in range(repeats + 1):
        for name, function in functions.items():
            begin = time.perf_counter()
            function()
            best[name] = min(best[name], time.perf_counter() - begin)
    return best


def run():
    if native.load() is None:
        raise RuntimeError("The timing benchmark requires the compiled C kernel")
    target, duration = mri.TASKS["excite"]["target"], mri.TASKS["excite"]["duration"]
    n, out = 256, {}
    u = random_start((9,), n, mri.PEAK)
    calls = {}
    for scheme in ("exact", "rk4_bloch", "cayley_bloch"):
        problem = PulseProblem(mri.TRAIN, duration / n, n, target, mri.PEAK, scheme=scheme)
        calls[f"native_{scheme}"] = lambda problem=problem: problem.loss_and_grad(u)
    kernels = {k: v * 1e3 for k, v in fastest(calls, 1500).items()}
    plain = PulseProblem(mri.TRAIN, duration / n, n, target, mri.PEAK, use_native=False)
    general = BlochProblem(mri.TRAIN, duration / n, n, *target, mri.PEAK, t1=1e9, t2=1e9)
    slow = fastest({"numpy_exact": lambda: plain.loss_and_grad(u),
                    "numpy_expm_frechet": lambda: general.loss_and_grad(u)}, 4)
    kernels.update({k: v * 1e3 for k, v in slow.items()})
    out["loss_and_gradient_ms"] = {"members": len(mri.TRAIN.b1), "slices": n, **kernels}
    ratio = {s: kernels[f"native_{s}"] / kernels["native_exact"] for s in ("rk4_bloch", "cayley_bloch")}
    matched = {}
    accuracy = json.loads((RESULTS / "mri.json").read_text())["substeps_for_accuracy"]
    for label, steps in accuracy.items():
        matched[label] = {s: {tol: None if k is None else k * ratio[s]
                                     for tol, k in steps[s]["substeps"].items()} for s in ratio}
    out["cost_relative_to_exact_at_matched_accuracy"] = matched
    fits, calls = {}, {}
    for scheme, slices in (("exact", 8), ("exact", 32), ("rk4", 32), ("cayley", 32), ("exact", 256),
                           ("rk4", 256)):
        problem = PulseProblem(mri.TRAIN, duration / slices, slices, target, mri.PEAK,
                               scheme=mri.scheme_for(scheme, "excite"))

        def one_design(key=(scheme, slices), problem=problem):
            fits[key] = solve(problem, random_start((1, 0, 0), key[1], mri.PEAK), maxiter=250, rounds=1)
        calls[scheme, slices] = one_design
    out["one_design_mean_fidelity"] = [
        {"scheme": key[0], "slices": key[1], "seconds": seconds, "evaluations": fits[key].evaluations}
        for key, seconds in fastest(calls, 5).items()]
    rng = np.random.default_rng(0)
    scans = []
    for length in (256, 4096):
        mats = llg_sl2(rng.normal(size=(length, 3)), 0.3, 1.0, 0.0)
        tree = prefix_scan(mats)
        scans.append({"slices": length, "tree_depth": tree[1], "tree_multiplications": tree[2],
                      "sequential_depth": length - 1,
                      **{f"{k}_ms": v * 1e3 for k, v in fastest(
                          {"tree": lambda: prefix_scan(mats),
                           "sequential": lambda: sequential_scan(mats)}, 20).items()}})
    out["prefix_scan_numpy"] = scans
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
