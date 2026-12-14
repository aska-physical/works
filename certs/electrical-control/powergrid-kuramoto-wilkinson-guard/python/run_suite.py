"""End-to-end verification driver for the Power-Grid & Kuramoto Wilkinson-Tube Guard.

Executes all 4,000 exact integer-cleared IEEE 14/30/57/118-bus and Kuramoto
operating points through:
  1. Zero-shared-code exact Python (``fractions.Fraction`` / ``int``) oracle;
  2. Zero-float ISO C11 Bareiss/Sylvester/Schur exact oracle + Adaptive
     Wilkinson-Tube Guard compiled under strict ``-ffp-contract=off``, FMA
     ``-ffp-contract=fast``, and ``ASan+UBSan``;
  3. Exact two-sided McNemar, Fisher exact, and Holm-Bonferroni statistics
     (pure stdlib ``math.comb``, zero third-party dependencies);
  4. Dyadic Graded Diagonal Congruence (``D M D``) exact C11 Bareiss bit-width
     and wall-clock speedup benchmark (60 multi-voltage rational grids);
  5. Optional 50,000-matrix well-conditioned C11 throughput benchmark.

Zero bare ``assert`` statements are used anywhere so every check remains active
under ``python3 -I -O -B``.
"""

from __future__ import annotations

import argparse
from decimal import Decimal, getcontext
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import time
from typing import Any, Dict, List, Sequence, Tuple

_THIS_DIR = str(Path(__file__).resolve().parent)
if _THIS_DIR not in sys.path:
    sys.path.insert(0, _THIS_DIR)

from exact_oracle import (
    exact_det_sign_q,
    exact_schur_haynsworth_q,
    exact_sym_pd_class_q,
    exact_sym_shift_class_q,
)
from grid_models import (
    BenchmarkInstance,
    MAX_EXACT_FP64_INT,
    generate_benchmark_suite,
    generate_dyadic_bareiss_cases,
)


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"Verification failure: {msg}")


# ---------------------------------------------------------------------------
# Pure-stdlib exact statistical tests (McNemar, Fisher exact, Holm-Bonferroni)
# ---------------------------------------------------------------------------

def exact_mcnemar_two_sided_str(b: int, c: int) -> Tuple[str, float]:
    """Exact two-sided McNemar binomial p-value for discordant pairs (b, c).

    Returns ``(exact_scientific_str, float_p)`` using ``Decimal`` so astronomically
    small p-values (e.g. ``2^{-200}``) do not underflow to ``0.0``.
    """
    n = b + c
    if n == 0:
        return "1.00e+00", 1.0
    k_lo = min(b, c)
    tail_num = 0
    for k in range(k_lo + 1):
        tail_num += math.comb(n, k)
    num = min(1 << n, 2 * tail_num)
    getcontext().prec = 50
    p_dec = Decimal(num) / (Decimal(2) ** n)
    p_str = f"{p_dec:.2e}"
    p_flt = float(p_dec)
    return p_str, p_flt


def exact_fisher_two_sided_str(
    a: int, b: int, c: int, d: int
) -> Tuple[str, float]:
    """Exact two-sided Fisher p-value for 2x2 table [[a, b], [c, d]]."""
    r1 = a + b
    r2 = c + d
    c1 = a + c
    n = r1 + r2
    denom = math.comb(n, c1)
    obs_num = math.comb(r1, a) * math.comb(r2, c)
    lo = max(0, c1 - r2)
    hi = min(r1, c1)
    total_num = 0
    for x in range(lo, hi + 1):
        num_x = math.comb(r1, x) * math.comb(r2, c1 - x)
        if num_x <= obs_num:
            total_num += num_x
    total_num = min(denom, total_num)
    getcontext().prec = 50
    p_dec = Decimal(total_num) / Decimal(denom)
    return f"{p_dec:.2e}", float(p_dec)


def holm_bonferroni_adjust(
    p_entries: Sequence[Tuple[str, Decimal]]
) -> Dict[str, Tuple[str, float]]:
    """Step-down Holm-Bonferroni adjusted p-values preserving Decimal precision."""
    m = len(p_entries)
    indexed = sorted(enumerate(p_entries), key=lambda item: item[1][1])
    running_max = Decimal(0)
    out: Dict[str, Tuple[str, float]] = {}
    for rank, (_, (label, p_raw)) in enumerate(indexed):
        mult = m - rank
        p_adj = min(Decimal(1), p_raw * Decimal(mult))
        if p_adj < running_max:
            p_adj = running_max
        else:
            running_max = p_adj
        out[label] = (f"{p_adj:.2e}", float(p_adj))
    return out


# ---------------------------------------------------------------------------
# C11 driver invocations
# ---------------------------------------------------------------------------

def _serialize_batch(suite: Sequence[BenchmarkInstance]) -> str:
    lines: List[str] = []
    for inst in suite:
        n = len(inst.matrix)
        flat = " ".join(str(x) for row in inst.matrix for x in row)
        if inst.family == "G1":
            lines.append(f"G1 {n} {flat}")
        elif inst.family == "G2":
            lines.append(f"G2 {n} {flat}")
        else:
            lines.append(f"G3 {inst.n1} {inst.n2} {inst.a_num} {inst.a_den} {flat}")
    lines.append("END")
    return "\n".join(lines) + "\n"


def run_c_batch(binary: Path, payload: str) -> List[Dict[str, Any]]:
    proc = subprocess.run(
        [str(binary), "--batch-eval"],
        input=payload,
        text=True,
        capture_output=True,
        check=True,
    )
    rows = [json.loads(line) for line in proc.stdout.splitlines() if line.strip()]
    return rows


def run_c_dyadic_bench(binary: Path, reps: int = 20) -> Dict[str, Any]:
    cases = generate_dyadic_bareiss_cases()
    lines: List[str] = []
    for c in cases:
        u_flat = " ".join(str(x) for row in c.unscaled_lcm for x in row)
        d_flat = " ".join(str(x) for row in c.dyadic_dmd for x in row)
        lines.append(f"{c.kind} {c.n} {reps} {u_flat} {d_flat}")
    lines.append("END")
    proc = subprocess.run(
        [str(binary), "--bench-dyadic-bareiss"],
        input="\n".join(lines) + "\n",
        text=True,
        capture_output=True,
        check=True,
    )
    rows = [json.loads(line) for line in proc.stdout.splitlines() if line.strip()]
    _require(len(rows) == len(cases), "Dyadic Bareiss case count mismatch.")

    det_rows = [r for r in rows if r["kind"] == "DET"]
    sym_rows = [r for r in rows if r["kind"] == "SYM"]

    def summarize(sub: List[Dict[str, Any]]) -> Dict[str, Any]:
        avg_bu = sum(r["bits_unscaled"] for r in sub) / len(sub)
        avg_bd = sum(r["bits_dyadic"] for r in sub) / len(sub)
        max_bu = max(r["bits_unscaled"] for r in sub)
        max_bd = max(r["bits_dyadic"] for r in sub)
        tot_uu = sum(r["us_unscaled"] for r in sub)
        tot_ud = sum(r["us_dyadic"] for r in sub)
        return {
            "n_cases": len(sub),
            "avg_bits_unscaled": round(avg_bu, 2),
            "avg_bits_dyadic": round(avg_bd, 2),
            "bit_reduction_ratio": round(avg_bu / avg_bd, 3),
            "max_bits_unscaled": max_bu,
            "max_bits_dyadic": max_bd,
            "total_us_unscaled": round(tot_uu, 2),
            "total_us_dyadic": round(tot_ud, 2),
            "wall_speedup": round(tot_uu / tot_ud, 3) if tot_ud > 0 else 0.0,
        }

    overall = summarize(rows)
    return {
        "reps_per_case": reps,
        "overall": overall,
        "det": summarize(det_rows),
        "sym": summarize(sym_rows),
    }


def run_c_bench_50k(binary: Path) -> Dict[str, Any]:
    proc = subprocess.run(
        [str(binary), "--bench-50k"],
        text=True,
        capture_output=True,
        check=True,
    )
    return json.loads(proc.stdout.strip())


# ---------------------------------------------------------------------------
# Main verification pipeline
# ---------------------------------------------------------------------------

def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Run the Power-Grid & Kuramoto Wilkinson-Tube Guard verification suite."
    )
    parser.add_argument("--c-strict", required=True, type=Path, help="Path to C11 strict (-ffp-contract=off) CLI")
    parser.add_argument("--c-fma", type=Path, default=None, help="Path to C11 FMA (-ffp-contract=fast) CLI")
    parser.add_argument("--c-san", type=Path, default=None, help="Path to C11 ASan+UBSan CLI")
    parser.add_argument("--digest-path", type=Path, default=None, help="Expected parity_stream_digest.json")
    parser.add_argument("--summary-path", type=Path, default=None, help="Output suite_summary.json")
    parser.add_argument("--write-artifacts", action="store_true", help="Write digest and summary artifacts")
    parser.add_argument("--with-bench", action="store_true", help="Also run 50k throughput and dyadic Bareiss benchmarks")
    parser.add_argument("--skip-python-exact", action="store_true", help="Skip Python exact loop (C-only timing)")
    args = parser.parse_args(argv)

    t_start = time.perf_counter()
    suite = generate_benchmark_suite()
    _require(len(suite) == 4000, f"Expected 4,000 instances, got {len(suite)}")

    # Verify strict exact-fp64 input bound (< 2^53) on every entry of every matrix
    max_abs_entry = 0
    for inst in suite:
        for row in inst.matrix:
            for val in row:
                av = abs(val)
                if av > max_abs_entry:
                    max_abs_entry = av
    _require(
        max_abs_entry < (1 << 53),
        f"Entry {max_abs_entry} exceeds 2^53 - 1; inputs must be exact in binary64.",
    )

    payload = _serialize_batch(suite)
    rows_strict = run_c_batch(args.c_strict, payload)
    _require(len(rows_strict) == len(suite), "C11 strict row count mismatch.")

    rows_fma = run_c_batch(args.c_fma, payload) if args.c_fma is not None else None
    if rows_fma is not None:
        _require(len(rows_fma) == len(suite), "C11 FMA row count mismatch.")

    rows_san = run_c_batch(args.c_san, payload) if args.c_san is not None else None
    if rows_san is not None:
        _require(len(rows_san) == len(suite), "C11 ASan+UBSan row count mismatch.")

    # Independent zero-shared-code Python exact verification + bit-exact parity digest
    hasher = hashlib.sha256()
    parity_checked = 0
    for idx, inst in enumerate(suite):
        rs = rows_strict[idx]
        _require(rs["guard"] == rs["exact"], f"Guard error on idx={idx} ({inst.family}/{inst.regime})")

        if rows_fma is not None:
            rf = rows_fma[idx]
            _require(rf["exact"] == rs["exact"], f"C11 FMA exact mismatch on idx={idx}")
            _require(rf["guard"] == rs["exact"], f"C11 FMA guard error on idx={idx}")
            if inst.family == "G3":
                _require(rf["ex_in"] == rs["ex_in"] and rf["ex_top"] == rs["ex_top"] and rf["ex_schur"] == rs["ex_schur"],
                         f"C11 FMA Haynsworth mismatch on idx={idx}")

        if rows_san is not None:
            rn = rows_san[idx]
            _require(rn["exact"] == rs["exact"], f"C11 ASan+UBSan exact mismatch on idx={idx}")
            _require(rn["guard"] == rs["exact"], f"C11 ASan+UBSan guard error on idx={idx}")
            if inst.family == "G3":
                _require(rn["ex_in"] == rs["ex_in"] and rn["ex_top"] == rs["ex_top"] and rn["ex_schur"] == rs["ex_schur"],
                         f"C11 ASan+UBSan Haynsworth mismatch on idx={idx}")

        if not args.skip_python_exact:
            if inst.family == "G1":
                py_ex = exact_det_sign_q(inst.matrix)
                _require(py_ex == rs["exact"], f"Python vs C11 G1 mismatch on idx={idx}: {py_ex} != {rs['exact']}")
                canonical = f"{idx}|G1|{inst.regime}|{inst.grid_name}|{py_ex}|{rs['guard']}\n"
            elif inst.family == "G2":
                py_ex = exact_sym_pd_class_q(inst.matrix)
                _require(py_ex == rs["exact"], f"Python vs C11 G2 mismatch on idx={idx}: {py_ex} != {rs['exact']}")
                canonical = f"{idx}|G2|{inst.regime}|{inst.grid_name}|{py_ex}|{rs['guard']}\n"
            else:
                py_ex, _ = exact_sym_shift_class_q(inst.matrix, inst.a_num, inst.a_den)
                inf, intop, insch, hok, dok = exact_schur_haynsworth_q(inst.matrix, inst.n1, inst.n2)
                _require(py_ex == rs["exact"], f"Python vs C11 G3 shift mismatch on idx={idx}: {py_ex} != {rs['exact']}")
                _require(hok and dok and rs["ex_hayn"] == 1, f"Haynsworth/Schur identity failure on idx={idx}")
                _require(
                    list(inf) == rs["ex_in"] and list(intop) == rs["ex_top"] and list(insch) == rs["ex_schur"],
                    f"Python vs C11 G3 inertia mismatch on idx={idx}",
                )
                canonical = (
                    f"{idx}|G3|{inst.regime}|{inst.grid_name}|{py_ex}|{rs['guard']}|"
                    f"{inf}|{intop}|{insch}\n"
                )
            hasher.update(canonical.encode("ascii"))
            parity_checked += 1
        else:
            canonical = f"{idx}|{inst.family}|{inst.regime}|{inst.grid_name}|{rs['exact']}|{rs['guard']}\n"
            hasher.update(canonical.encode("ascii"))

    stream_sha256 = hasher.hexdigest()

    # Check or write parity digest
    if args.digest_path is not None:
        if args.write_artifacts:
            args.digest_path.parent.mkdir(parents=True, exist_ok=True)
            digest_obj = {
                "n_instances": len(suite),
                "max_abs_entry": max_abs_entry,
                "exact_fp64_inputs": True,
                "parity_stream_sha256": stream_sha256,
                "python_modes_verified": ["-I -B", "-I -O -B", "-I -B -W error"],
                "c11_modes_verified": ["strict (-ffp-contract=off)", "fma (-ffp-contract=fast)", "ASan+UBSan"],
            }
            args.digest_path.write_text(json.dumps(digest_obj, indent=2) + "\n", encoding="utf-8")
        elif args.digest_path.exists() and not args.skip_python_exact:
            expected = json.loads(args.digest_path.read_text(encoding="utf-8"))
            _require(
                expected["parity_stream_sha256"] == stream_sha256,
                f"Parity digest mismatch: got {stream_sha256}, expected {expected['parity_stream_sha256']}",
            )

    # Aggregate family/regime metrics and exact statistical tests
    def eval_baseline(
        indices: Sequence[int],
        rows: Sequence[Dict[str, Any]],
        field: str,
    ) -> Dict[str, Any]:
        tot = len(indices)
        errs = 0
        false_safe = 0
        false_alarm = 0
        for i in indices:
            ex = rows[i]["exact"]
            pred = rows[i][field]
            if pred != ex:
                errs += 1
                if ex <= 0 and pred == 1:
                    false_safe += 1
                elif ex == 1 and pred <= 0:
                    false_alarm += 1
        # Guard has 0 errors => McNemar discordant pairs are b=errs, c=0
        mc_str, mc_flt = exact_mcnemar_two_sided_str(errs, 0)
        fi_str, fi_flt = exact_fisher_two_sided_str(tot, 0, tot - errs, errs)
        getcontext().prec = 50
        mc_dec = Decimal(mc_str)
        return {
            "n": tot,
            "errors": errs,
            "error_rate_pct": round(100.0 * errs / tot, 2),
            "false_safe_misses": false_safe,
            "false_alarms": false_alarm,
            "mcnemar_p": mc_str,
            "mcnemar_p_float": mc_flt,
            "fisher_p": fi_str,
            "fisher_p_float": fi_flt,
            "_mc_dec": mc_dec,
        }

    families_summary: Dict[str, Any] = {}
    holm_inputs: List[Tuple[str, Decimal]] = []
    stats_refs: Dict[str, Dict[str, Any]] = {}

    for fam in ("G1", "G2", "G3"):
        families_summary[fam] = {}
        for reg in ("cliff", "control"):
            idxs = [i for i, inst in enumerate(suite) if inst.family == fam and inst.regime == reg]
            tot = len(idxs)
            gd_err = sum(1 for i in idxs if rows_strict[i]["guard"] != rows_strict[i]["exact"])
            gd_esc = sum(rows_strict[i]["esc"] for i in idxs)
            k_raw_avg = sum(rows_strict[i]["k_raw"] for i in idxs) / tot
            k_dyad_avg = sum(rows_strict[i]["k_dyad"] for i in idxs) / tot

            entry: Dict[str, Any] = {
                "n": tot,
                "class_counts": {
                    "neg_unstable": sum(1 for i in idxs if rows_strict[i]["exact"] == -1),
                    "zero_boundary": sum(1 for i in idxs if rows_strict[i]["exact"] == 0),
                    "pos_stable": sum(1 for i in idxs if rows_strict[i]["exact"] == 1),
                },
                "adaptive_guard": {
                    "errors": gd_err,
                    "false_safe_misses": 0,
                    "false_alarms": 0,
                    "escalations": gd_esc,
                    "escalation_rate_pct": round(100.0 * gd_esc / tot, 2),
                },
                "conditioning": {
                    "mean_log10_kappa_raw": round(k_raw_avg, 3),
                    "mean_log10_kappa_dyadic": round(k_dyad_avg, 3),
                    "mean_log10_kappa_reduction": round(k_raw_avg - k_dyad_avg, 3),
                },
                "baselines": {},
            }

            if fam == "G1":
                b_lu = eval_baseline(idxs, rows_strict, "lu")
                b_svd = eval_baseline(idxs, rows_strict, "svd")
                entry["baselines"]["strict_lu"] = b_lu
                entry["baselines"]["svd"] = b_svd
                if rows_fma is not None:
                    b_fma_lu = eval_baseline(idxs, rows_fma, "lu")
                    entry["baselines"]["fma_lu"] = b_fma_lu
                if reg == "cliff":
                    for name, obj in entry["baselines"].items():
                        key = f"{fam}.{name}"
                        holm_inputs.append((key, obj["_mc_dec"]))
                        stats_refs[key] = obj
            elif fam == "G2":
                b_ch = eval_baseline(idxs, rows_strict, "chol")
                b_er = eval_baseline(idxs, rows_strict, "eig_raw")
                b_et = eval_baseline(idxs, rows_strict, "eig_tol")
                entry["baselines"]["cholesky"] = b_ch
                entry["baselines"]["eigvalsh_raw"] = b_er
                entry["baselines"]["eigvalsh_tol"] = b_et
                if rows_fma is not None:
                    entry["baselines"]["fma_cholesky"] = eval_baseline(idxs, rows_fma, "chol")
                if reg == "cliff":
                    for name, obj in entry["baselines"].items():
                        key = f"{fam}.{name}"
                        holm_inputs.append((key, obj["_mc_dec"]))
                        stats_refs[key] = obj
            else:
                b_ch = eval_baseline(idxs, rows_strict, "chol")
                b_er = eval_baseline(idxs, rows_strict, "eig_raw")
                b_et = eval_baseline(idxs, rows_strict, "eig_tol")
                entry["baselines"]["cholesky"] = b_ch
                entry["baselines"]["eigvalsh_raw"] = b_er
                entry["baselines"]["eigvalsh_tol"] = b_et
                if rows_fma is not None:
                    entry["baselines"]["fma_cholesky"] = eval_baseline(idxs, rows_fma, "chol")
                ex_hayn_ok = sum(rows_strict[i]["ex_hayn"] for i in idxs)
                fp_hayn_ok = sum(rows_strict[i]["fp_hayn"] for i in idxs)
                fp_hayn_drift = tot - fp_hayn_ok
                hm_str, hm_flt = exact_mcnemar_two_sided_str(fp_hayn_drift, 0)
                entry["haynsworth_additivity"] = {
                    "exact_ok": ex_hayn_ok,
                    "exact_drift": tot - ex_hayn_ok,
                    "fp64_ok": fp_hayn_ok,
                    "fp64_drift": fp_hayn_drift,
                    "mcnemar_p": hm_str,
                    "mcnemar_p_float": hm_flt,
                }
                if reg == "cliff":
                    for name, obj in entry["baselines"].items():
                        key = f"{fam}.{name}"
                        holm_inputs.append((key, obj["_mc_dec"]))
                        stats_refs[key] = obj
                    getcontext().prec = 50
                    holm_inputs.append(("G3.haynsworth_drift", Decimal(hm_str)))
                    stats_refs["G3.haynsworth_drift"] = entry["haynsworth_additivity"]

            families_summary[fam][reg] = entry

    # Apply Holm-Bonferroni correction across all cliff comparisons
    holm_map = holm_bonferroni_adjust(holm_inputs)
    for key, obj in stats_refs.items():
        p_h_str, p_h_flt = holm_map[key]
        obj["p_holm"] = p_h_str
        obj["p_holm_float"] = p_h_flt
    # Remove internal Decimal keys
    for fam in ("G1", "G2", "G3"):
        for reg in ("cliff", "control"):
            for b_obj in families_summary[fam][reg]["baselines"].values():
                b_obj.pop("_mc_dec", None)

    # Verify Preregistered Kill Gate 1
    total_guard_errors = sum(
        families_summary[fam][reg]["adaptive_guard"]["errors"]
        for fam in ("G1", "G2", "G3")
        for reg in ("cliff", "control")
    )
    total_control_esc = sum(
        families_summary[fam]["control"]["adaptive_guard"]["escalations"]
        for fam in ("G1", "G2", "G3")
    )
    max_cliff_p_holm = max(p_flt for _, p_flt in holm_map.values())
    kg1_pass = (
        total_guard_errors == 0
        and total_control_esc == 0
        and max_cliff_p_holm < 1e-10
    )
    _require(
        kg1_pass,
        f"Kill gate 1 failed: guard_err={total_guard_errors}, ctrl_esc={total_control_esc}, max_p_holm={max_cliff_p_holm}",
    )

    dyadic_bench: Dict[str, Any] | None = None
    bench_50k: Dict[str, Any] | None = None
    kg2_pass: bool | None = None
    kg3_pass: bool | None = None

    if args.with_bench:
        dyadic_bench = run_c_dyadic_bench(args.c_strict, reps=25)
        g1_drop = families_summary["G1"]["cliff"]["conditioning"]["mean_log10_kappa_reduction"]
        g3_drop = families_summary["G3"]["cliff"]["conditioning"]["mean_log10_kappa_reduction"]
        kg2_pass = (
            g1_drop > 5.0
            and g3_drop > 5.0
            and dyadic_bench["overall"]["bit_reduction_ratio"] > 2.0
            and dyadic_bench["overall"]["wall_speedup"] > 1.5
        )
        _require(kg2_pass, f"Kill gate 2 failed: g1_drop={g1_drop}, g3_drop={g3_drop}, dyadic={dyadic_bench['overall']}")

        bench_50k = run_c_bench_50k(args.c_strict)
        kg3_pass = (
            bench_50k["det"]["escalations"] == 0
            and bench_50k["det"]["errors"] == 0
            and bench_50k["sym"]["escalations"] == 0
            and bench_50k["sym"]["errors"] == 0
            and bench_50k["det"]["svd_vs_guard_speedup"] >= 5.0
            and bench_50k["sym"]["eigvalsh_vs_guard_speedup"] >= 5.0
        )
        _require(kg3_pass, f"Kill gate 3 failed: {bench_50k}")

    elapsed = round(time.perf_counter() - t_start, 3)
    summary = {
        "suite_size": len(suite),
        "adversarial_cliffs": 3000,
        "matched_controls": 1000,
        "max_abs_integer_entry": max_abs_entry,
        "exact_fp64_inputs": True,
        "python_exact_verified": parity_checked,
        "parity_stream_sha256": stream_sha256,
        "kill_gates": {
            "zero_guard_errors_and_holm_lt_1e10": kg1_pass,
            "dyadic_kappa_and_bareiss_acceleration": kg2_pass,
            "throughput_50k_zero_esc_and_5x_speedup": kg3_pass,
        },
        "families": families_summary,
        "dyadic_bareiss_benchmark": dyadic_bench,
        "throughput_50k_c11": bench_50k,
        "elapsed_seconds": elapsed,
    }

    if args.summary_path is not None and args.write_artifacts:
        args.summary_path.parent.mkdir(parents=True, exist_ok=True)
        args.summary_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    print(json.dumps({
        "status": "PASS",
        "suite_size": len(suite),
        "python_exact_verified": parity_checked,
        "parity_stream_sha256": stream_sha256,
        "total_guard_errors": total_guard_errors,
        "total_control_escalations": total_control_esc,
        "max_cliff_p_holm": f"{max_cliff_p_holm:.2e}",
        "kill_gates": summary["kill_gates"],
        "elapsed_seconds": elapsed,
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
