"""Benchmarks for gridschur_pmu.  Each part writes one JSON file to results/.

    python3 -I -B benchmarks/run_benchmarks.py accuracy 118
    python3 -I -B benchmarks/run_benchmarks.py throughput 500      # run alone
    python3 -I -B benchmarks/run_benchmarks.py cascade3 500        # run alone
    python3 -I -B benchmarks/run_benchmarks.py recall 118 3
    python3 -I -B benchmarks/run_benchmarks.py pmu 57
    python3 -I -B benchmarks/run_benchmarks.py report

accuracy, recall and pmu do not measure time and can run side by side.
"""
import os
import sys

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"            # every reference solver runs on one thread

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

import hashlib
import json
import platform
import tempfile
import time
from itertools import combinations
from math import comb

import numpy as np
import scipy
from scipy.optimize import brentq

from gridschur_pmu import _native, cascade, contingency, grids, pmu_placement as pp
from gridschur_pmu import pushforward as pf

RESULTS = os.path.join(ROOT, "results")
RHOS = (0.0, 0.5, 0.9, 0.99)
PMU_SETUP = {14: (5, 2), 30: (8, 3), 57: (10, 4), 118: (16, 5), 500: (40, 10)}


def load(size):
    return grids.synthetic500() if size == 500 else grids.ieee(size)


def save(name, data):
    payload = json.dumps(data, indent=1, sort_keys=True, allow_nan=False) + "\n"
    path = os.path.join(RESULTS, name + ".json")
    with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=RESULTS, delete=False) as fh:
        temporary = fh.name
        try:
            fh.write(payload)
            fh.close()
            os.replace(temporary, path)
        finally:
            if os.path.exists(temporary):
                os.unlink(temporary)
    print("wrote", name)


def sample_sets(grid, k, count, rng):
    """All k-line outages, or `count` distinct random ones."""
    total = comb(grid.E, k)
    index = np.arange(total) if total <= count else np.sort(rng.choice(total, count, replace=False))
    if k == 1:
        return index[:, None].astype(np.int32)
    return contingency.pairs(grid.E)[index] if k == 2 else contingency.unrank_triples(grid.E, index)


# -- numerical agreement -----------------------------------------------------

def accuracy(size):
    grid = load(size)
    eng = contingency.OutageEngine(grid)
    rng = np.random.default_rng(7)
    rows = []
    for k in (1, 2, 3):
        limit = {1: 10**9, 2: 10**9 if size < 500 else 5000, 3: 5000}[k]
        sets = sample_sets(grid, k, limit, rng)
        flows, sev, det = eng.flows(sets)
        islands = contingency.graph_components(grid, sets) > 1
        alive = np.flatnonzero(~islands)
        err = max(np.abs(flows[q] - contingency.spsolve_flows(grid, sets[q])).max() for q in alive)
        few = alive if alive.size < 1500 else rng.choice(alive, 1500, replace=False)
        ref = max(np.abs(flows[q] - contingency.spsolve_flows(grid, sets[q], True)).max()
                  for q in few)
        rows.append({"k": k, "sets": len(sets), "exhaustive": len(sets) == comb(grid.E, k),
                     "islanding": int(islands.sum()),
                     "islanding_mismatches": int(((sev < 0) != islands).sum()),
                     "max_err_vs_spsolve": float(err), "max_err_vs_refined": float(ref),
                     "max_abs_flow": float(np.nanmax(np.abs(flows))),
                     "largest_islanding_det": float(np.abs(det[islands]).max(initial=0)),
                     "smallest_connected_det": float(np.abs(det[~islands]).min())})
    triple = eng.screen(3)
    total, isl, bad = eng.audit_triples(triple)
    save(f"accuracy_{size}", {"grid": grids.sanity(grid), "agreement": rows, "all_triples": {
        "sets": total, "islanding": isl, "mismatches": bad, "det_gap": triple.gap}})


# -- wall clock --------------------------------------------------------------

def best_times(jobs, rounds):
    """Best per-call average over interleaved rounds of at least 20 ms.

    Timing the whole batch avoids treating individual clock ticks as measurements.
    Single-thread jobs use thread CPU time and the parallel job uses elapsed time.
    """
    best = dict.fromkeys(jobs, float("inf"))
    for _ in range(rounds):
        for name, fn in jobs.items():
            clock = time.perf_counter_ns if name == "many" else time.thread_time_ns
            started = clock()
            calls = 0
            deadline = time.perf_counter_ns() + 20_000_000
            while True:
                fn()
                calls += 1
                if time.perf_counter_ns() >= deadline and clock() > started:
                    break
            best[name] = min(best[name], (clock() - started) * 1e-9 / calls)
    return best


def throughput(size):
    """Repeated invocations keep the best time seen so far for every job, provided the
    kernels and the host are unchanged, because other work on the machine slows some
    runs several times over."""
    grid = load(size)
    with open(os.path.join(ROOT, "gridschur_pmu", "_kernels.c"), "rb") as fh:
        source = hashlib.sha256(fh.read()).hexdigest()
    with open(__file__, "rb") as fh:
        benchmark = hashlib.sha256(fh.read()).hexdigest()
    machine = host()
    path = os.path.join(RESULTS, f"throughput_{size}.json")
    known = {"best_s": {}, "runs": 0, "load_average": []}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            try:
                old = json.load(fh)
            except json.JSONDecodeError:
                print("Rebuilding an incomplete timing record:", path)
                old = {}
        if (old.get("kernel_sha256") == source and old.get("benchmark_sha256") == benchmark
                and old["host"] == machine):
            known = old
    rng = np.random.default_rng(3)
    cores = _native.threads()
    eng, fac = contingency.OutageEngine(grid), cascade.Refactorizer(grid)
    best = best_times({"build": lambda: contingency.OutageEngine(grid)}, 3)
    build = best["build"] = min(best["build"], known["best_s"].get("build", np.inf))
    loads = [*known["load_average"], os.getloadavg()[0]]
    rows = []
    for k in (1, 2, 3):
        total = comb(grid.E, k)
        sets = sample_sets(grid, k, 10000, rng)
        alive = sets[contingency.graph_components(grid, sets) == 1]
        probe = alive[rng.permutation(len(alive))[:100]]
        few = probe[:20]
        big = np.repeat(sets, max(1, 5000 // len(sets)), axis=0)
        now = best_times({
            "sp": lambda: [contingency.spsolve_flows(grid, s) for s in probe],
            "dense": lambda: [contingency.dense_flows(grid, s) for s in few],
            "ldl": lambda: fac.screen_once(big, threads=1),
            "one": lambda: eng.screen(k, threads=1),
            "many": lambda: eng.screen(k),
        }, 1 if total > 1e7 else 9)
        for job, took in now.items():
            best[f"{job}{k}"] = min(took, known["best_s"].get(f"{job}{k}", np.inf))
        sp_t, de_t = best[f"sp{k}"] / len(probe), best[f"dense{k}"] / len(few)
        ld_t = best[f"ldl{k}"] / len(big)
        one, many = best[f"one{k}"], best[f"many{k}"]
        rows.append({
            "k": k, "contingencies": total,
            "spsolve_us": sp_t * 1e6, "dense_us": de_t * 1e6, "compiled_ldl_us": ld_t * 1e6,
            "schur_1t_s": one, "schur_1t_per_s": total / one,
            "schur_mt_s": many, "schur_mt_per_s": total / many,
            "speedup_vs_spsolve_1t": sp_t * total / one,
            "speedup_vs_dense_1t": de_t * total / one,
            "speedup_vs_compiled_ldl_1t": ld_t * total / one,
            "end_to_end_speedup_vs_spsolve_1t": sp_t * total / (one + build),
            "spsolve_projected_s": sp_t * total})
        print(grid.name, k, f"{one:.6f}s 1t, {many:.6f}s up to {cores}t")
    save(f"throughput_{size}", {"grid": grid.name, "engine_build_s": build, "threads": cores,
                                "rows": rows, "host": machine, "kernel_sha256": source,
                                "benchmark_sha256": benchmark,
                                "best_s": best, "runs": known["runs"] + 1, "load_average": loads})


def host():
    cpu = platform.processor() or platform.machine()
    try:
        with open("/proc/cpuinfo", encoding="utf-8") as fh:
            cpu = next(ln.split(":", 1)[1].strip() for ln in fh if ln.startswith("model name"))
    except (OSError, StopIteration):
        pass
    return {"architecture": platform.machine(), "logical_cpus": os.cpu_count(),
            "cpu_sha256": hashlib.sha256(cpu.encode()).hexdigest(),
            "python": platform.python_version(), "numpy": np.__version__,
            "scipy": scipy.__version__, "cflags": _native.flags()}


def cascade3(size):
    """Screen and, where needed, cascade every triple outage."""
    grid = load(size)
    eng, fac = contingency.OutageEngine(grid), cascade.Refactorizer(grid)
    t0 = time.perf_counter()
    scr = eng.screen(3)
    t1 = time.perf_counter()
    need = np.flatnonzero((scr.sev < 0) | (scr.sev > cascade.TRIP))
    shed, worst, spread = np.zeros(need.size, dtype=np.float32), 0, 0
    for lo in range(0, need.size, 2_000_000):
        part = fac.run(contingency.unrank_triples(grid.E, need[lo:lo + 2_000_000]))
        shed[lo:lo + 2_000_000] = part.shed
        worst = max(worst, int(part.tripped.max()))
        spread += int((part.tripped > 0).sum())
    t2 = time.perf_counter()
    top = contingency.unrank_triples(grid.E, need[[int(np.argmax(shed))]])[0]
    save(f"cascade3_{size}", {
        "grid": grid.name, "triples": int(scr.sev.size), "screen_s": t1 - t0,
        "cascades_run": int(need.size), "cascade_s": t2 - t1, "threads": _native.threads(),
        "with_overload_trips": spread, "max_lines_tripped": worst,
        "worst_shed": float(shed.max()), "worst_triple_lines": top.tolist(),
        "shed_over_10pct": int((shed > 0.10).sum())})


# -- ranking recall ----------------------------------------------------------

def line_scores(grid, eng, fac, k):
    """Per-line scores.  The first group are pushforward shares, the rest baselines."""
    stress = (np.abs(eng.f) / grid.cap) ** 2
    ones = np.ones(grid.E)
    single = np.arange(grid.E)[:, None]
    n1 = np.maximum(eng.flows(single, want_flows=False)[1], 0.0)
    energy = (pf.tuple_sums(pf.energy_factor(eng), ones, k)[1]
              - pf.tuple_sums(pf.cycle_factor(eng), ones, k)[1])
    return {
        "pushforward: cut, d=8, w=loading^2": pf.tuple_sums(pf.cut_factor(eng, 8), stress, k)[1],
        "pushforward: cut, d=32, w=loading^2": pf.tuple_sums(pf.cut_factor(eng, 32), stress, k)[1],
        "pushforward: cut, all modes, w=loading^2": pf.tuple_sums(pf.cut_factor(eng), stress, k)[1],
        "pushforward: cut, all modes, w=1": pf.tuple_sums(pf.cut_factor(eng), ones, k)[1],
        "pushforward: islanding loss, w=loading^2": pf.islanding_loss(eng, stress, k)[1],
        "pushforward: energy rise, w=1": energy,
        "baseline: base-case loading": np.sqrt(stress),
        "baseline: base-case MW flow": np.abs(eng.f),
        "baseline: exact N-1 worst loading": n1,
        "baseline: exact N-1 cascade shed": fac.run(single).shed + 1e-6 * n1,
    }


def rank_quality(score, truth):
    """Tie-aware quality of a ranking against the true top 1%.

    recall1: share of the K = 1% highest-ranked sets whose true severity reaches the
    K-th largest true severity.  capture10: share of all such sets found in the top
    10% of the ranking.  ndcg1: NDCG at K with gain equal to true severity.
    """
    m = truth.size
    size = max(1, m // 100)
    cut = np.partition(truth, m - size)[m - size]
    good = truth >= cut * (1 - 1e-6)
    ten = np.argpartition(-score, 10 * size - 1)[:10 * size]
    head = ten[np.argsort(-score[ten], kind="stable")][:size]
    disc = 1.0 / np.log2(np.arange(2, size + 2))
    ideal = -np.sort(-truth[np.argpartition(-truth, size - 1)[:size]])
    return {"recall1": float(good[head].mean()), "capture10": float(good[ten].sum() / good.sum()),
            "ndcg1": float((truth[head] * disc).sum() / (ideal * disc).sum())}


def recall(size, k):
    grid = load(size)
    eng, fac = contingency.OutageEngine(grid), cascade.Refactorizer(grid)
    rng = np.random.default_rng(11)
    sets = sample_sets(grid, k, 1_100_000 if size < 500 else 1_000_000, rng)
    _, sev, det = eng.flows(sets, want_flows=False, threads=2)
    need = (sev < 0) | (sev > cascade.TRIP)
    shed = np.zeros(len(sets))
    shed[need] = fac.run(sets[need], threads=2).shed
    scores = line_scores(grid, eng, fac, k)
    stress = (eng.f / grid.cap) ** 2
    pi = eng.Pi[sets[:, :, None], sets[:, None, :]]
    alive = sev >= 0
    out = {"grid": grid.name, "k": k, "sets": len(sets),
           "exhaustive": len(sets) == comb(grid.E, k), "targets": {}}
    for target, mask, truth in (("loading", alive, sev), ("cascade", np.ones(len(sets), bool), shed)):
        t = truth[mask] + (1e-12 if target == "cascade" else 0.0)
        draws = [rank_quality(rng.random(t.size), t) for _ in range(20)]
        table = {"baseline: random order (mean of 20)": {
            "sum": {key: float(np.mean([d[key] for d in draws])) for key in draws[0]}}}
        for name, line in scores.items():
            x = line[sets[mask]]
            table[name] = {"sum": rank_quality(x.sum(axis=1), t),
                           "product": rank_quality(np.log(np.maximum(x, 1e-300)).sum(axis=1), t),
                           "max": rank_quality(x.max(axis=1) + 1e-9 * x.sum(axis=1), t)}
        own = stress[sets].prod(axis=1) * np.linalg.det(pi)
        table["own minor (not summed): cut, w=loading^2"] = {"sum": rank_quality(own[mask], t)}
        cut = np.sort(t)[-max(1, t.size // 100)]
        out["targets"][target] = {
            "population": int(t.size), "threshold": float(cut),
            "sets_at_or_above_threshold": int((t >= cut * (1 - 1e-6)).sum()), "scores": table}
    save(f"recall_{size}_k{k}", out)


# -- PMU placement and detection ---------------------------------------------

def mean_detection(prob, sites, size):
    """Closed-form detection rate at 1% false alarms, averaged over target lines."""
    s = np.asarray(sites, dtype=int)
    cov, sig = prob.cov[np.ix_(s, s)], prob.attacks[s]
    return float(np.mean([pp.glrt_exact(cov, sig, size * c)[1] for c in sig.T]))


def pmu(size):
    grid = load(size)
    eng = contingency.OutageEngine(grid)
    m, fronts = PMU_SETUP[size]
    between = pp.betweenness(grid)
    sig = pp.outage_signatures(grid, eng)[1]
    base = pp.build_problem(grid, eng, 0.0, fronts)
    # Neutral attack size: 50% detection at rho = 0, where both planners coincide.
    attack = brentq(lambda a: mean_detection(base, pp.diagonal_greedy(base, m), a) - 0.5, 1e-3, 1e3)
    out = {"grid": grid.name, "sensors": m, "fronts": fronts, "attack_size_prior_std": attack,
           "rho": {}}
    trials = 20000
    for rho in RHOS:
        prob = pp.build_problem(grid, eng, rho, fronts)
        rng = np.random.default_rng(5)
        sites, gains = pp.greedy(prob, m)
        cert, celf = pp.lazy_greedy(prob, m, True), pp.lazy_greedy(prob, m, False)
        swapped = pp.exchange(prob, sites)[1]
        rand = [rng.choice(grid.n, m, replace=False) for _ in range(200)]
        plans = {"schur": sites, "diagonal": pp.diagonal_greedy(prob, m),
                 "degree": pp.central_sites(grid.degree(), m),
                 "betweenness": pp.central_sites(between, m)}
        table = {}
        for name, plan in plans.items():
            s = np.asarray(plan)
            white, naive = pp.deflections(prob.cov[np.ix_(s, s)], prob.H[s])
            w = pp.detect_attacks(prob, s, attack, trials, rng)
            d = pp.detect_attacks(prob, s, attack, trials, rng, True)
            ow = pp.detect_outages(prob, sig, s, trials // 2, rng)
            od = pp.detect_outages(prob, sig, s, trials // 2, rng, True)
            table[name] = {
                "information_nats": pp.information(prob, s),
                "mse_whitened": float(pp.estimation_mse(prob, s).mean()),
                "mse_diagonal": float(pp.estimation_mse(prob, s, True).mean()),
                "mse_modes_whitened": float(pp.estimation_mse(prob, s)[:prob.modes].mean()),
                "snr_whitened_geomean": float(np.exp(np.log(white).mean())),
                "snr_diagonal_geomean": float(np.exp(np.log(naive).mean())),
                "snr_filter_gain_max": float((white / naive).max()),
                "fdi_auc_whitened": w[0], "fdi_pd1_whitened": mean_detection(prob, s, attack),
                "fdi_auc_diagonal": d[0], "fdi_pd1_diagonal": d[1],
                "fdi_false_alarm_diagonal_nominal1pct": d[2],
                "outage_auc_whitened": ow[0], "outage_pd1_whitened": ow[1],
                "outage_named_whitened": ow[2],
                "outage_auc_diagonal": od[0], "outage_pd1_diagonal": od[1]}
        info = [pp.information(prob, r) for r in rand]
        some = rand[:40]
        table["random"] = {
            "information_nats": float(np.mean(info)), "information_sd": float(np.std(info)),
            "mse_whitened": float(np.mean([pp.estimation_mse(prob, r).mean() for r in some])),
            "mse_diagonal": float(np.mean([pp.estimation_mse(prob, r, True).mean() for r in some])),
            "snr_whitened_geomean": float(np.exp(np.mean([np.log(pp.deflections(
                prob.cov[np.ix_(r, r)], prob.H[r])[0]).mean() for r in some]))),
            "fdi_auc_whitened": float(np.mean([pp.detect_attacks(prob, r, attack, 4000, rng)[0]
                                               for r in some])),
            "fdi_pd1_whitened": float(np.mean([mean_detection(prob, r, attack) for r in some])),
            "outage_auc_whitened": float(np.mean([pp.detect_outages(prob, sig, r, 2000, rng)[0]
                                                  for r in some[:20]]))}
        out["rho"][str(rho)] = {
            "median_ambient_deg": float(np.rad2deg(np.sqrt(np.median(
                np.diag(prob.cov) - pp.SENSOR_STD ** 2)))),
            "plans": table,
            "greedy": {
                "evaluations_full": grid.n * m, "steps_with_rising_gain": int((np.diff(gains) > 1e-12).sum()),
                "certified_matches": cert[0] == sites, "certified_evaluations": cert[2],
                "celf_matches": celf[0] == sites, "celf_evaluations": celf[2],
                "celf_information": pp.information(prob, celf[0]),
                "exchange_information": swapped}}
    if size == 30:
        out["exhaustive_optimum"] = optimum(grid, eng, fronts)
    out["audit"] = audit(pp.build_problem(grid, eng, 0.9, fronts), m)
    save(f"pmu_{size}", out)


def optimum(grid, eng, fronts, m=5):
    """Greedy against the true optimum over every m-sensor subset."""
    subsets = np.array(list(combinations(range(grid.n), m)))
    rows = {}
    for rho in RHOS:
        prob = pp.build_problem(grid, eng, rho, fronts)
        tot = prob.cov + prob.H @ prob.H.T
        pick = lambda c: c[subsets[:, :, None], subsets[:, None, :]]
        info = 0.5 * (np.linalg.slogdet(pick(tot))[1] - np.linalg.slogdet(pick(prob.cov))[1])
        sites = pp.greedy(prob, m)[0]
        rows[str(rho)] = {"optimum": float(info.max()), "greedy": pp.information(prob, sites),
                          "greedy_with_swaps": pp.exchange(prob, sites)[1],
                          "diagonal": pp.information(prob, pp.diagonal_greedy(prob, m))}
    return {"sensors": m, "subsets": len(subsets), "rho": rows}


def audit(prob, m, samples=200_000):
    """Information ceiling of a fixed sensor set versus one added sensor.

    Post-processors of y are trained to predict the target that gains most from the
    added sensor and are scored on fresh data.  1/2 log(var x / MSE) lower-bounds the
    information they retain; its standard error comes from the per-sample errors.
    """
    rng = np.random.default_rng(17)
    s = np.asarray(pp.diagonal_greedy(prob, m)[: m // 2])
    noise, total = pp._Schur(prob.cov, m), pp._Schur(prob.cov + prob.H @ prob.H.T, m)
    for j in s:
        noise.add(j)
        total.add(j)
    with np.errstate(divide="ignore", invalid="ignore"):
        gain = 0.5 * np.log(total.var / noise.var)
    gain[s] = -np.inf
    extra = int(np.argmax(gain))
    ceiling, raised = pp.information(prob, s), pp.information(prob, [*s, extra])
    linear = max(pp.processed_information(prob, s, rng.standard_normal((r, s.size)))
                 for r in rng.integers(1, s.size + 1, 500))
    x = rng.standard_normal((samples, prob.H.shape[1]))
    used = np.array([*s, extra])
    cov = prob.cov[np.ix_(used, used)]
    y = x @ prob.H[used].T + rng.standard_normal((samples, used.size)) @ np.linalg.cholesky(cov).T
    half = samples // 2
    before = pp.estimation_mse(prob, s)
    aim = int(np.argmax(before / pp.estimation_mse(prob, [*s, extra])))
    target = x[:, aim]

    def certified(count):                       # use the first `count` of `used`
        z = y[:, :count] / y[:half, :count].std(axis=0)
        w = rng.standard_normal((z.shape[1], 300)) * 0.3
        feats = {"linear": z, "quadratic": np.column_stack(
            [z] + [z[:, [i]] * z[:, i:] for i in range(z.shape[1])]),
            "random features": np.column_stack([z, np.tanh(z @ w)])}
        res = {}
        for name, f in feats.items():
            f = np.column_stack([np.ones(samples), f])
            coef = np.linalg.solve(f[:half].T @ f[:half] + 1e-3 * np.eye(f.shape[1]),
                                   f[:half].T @ target[:half])
            miss, var = (target[half:] - f[half:] @ coef) ** 2, target[half:] ** 2
            spread = np.std(miss / miss.mean() - var / var.mean()) / np.sqrt(half)
            res[name] = {"nats": float(0.5 * np.log(var.mean() / miss.mean())),
                         "standard_error": float(0.5 * spread)}
        exact = -0.5 * np.log(pp.estimation_mse(prob, used[:count])[aim])
        return {"ceiling": float(exact), "processors": res}

    return {"sites": s.tolist(), "added_site": extra, "ceiling_nats": ceiling,
            "best_of_500_linear_processors": linear, "with_added_sensor_nats": raised,
            "increment_nats": raised - ceiling, "schur_increment_nats": float(gain[extra]),
            "one_target_before": certified(s.size), "one_target_after": certified(used.size)}


if __name__ == "__main__":
    os.makedirs(RESULTS, exist_ok=True)
    part, rest = sys.argv[1], [int(a) for a in sys.argv[2:]]
    if part == "report":
        sys.path.insert(0, os.path.join(ROOT, "benchmarks"))
        import report
        report.write(RESULTS)
    else:
        {"accuracy": accuracy, "throughput": throughput, "cascade3": cascade3,
         "recall": recall, "pmu": pmu}[part](*rest)
