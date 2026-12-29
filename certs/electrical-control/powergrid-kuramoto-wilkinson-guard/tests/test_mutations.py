"""Strict source-mutation killer suite and algebraic edge-case verifier.

Injects 20 targeted faults across ISO C11 (``c/exact_oracle.c``,
``c/wilkinson_guard.c``) and Python (``python/exact_oracle.py``) inside an
isolated temporary workspace, compiles/loads each mutant, and verifies that
every single mutant is killed by a deterministic witness battery. Also verifies
12 algebraic edge cases (zero-diagonal hyperbolic matrices, >2^53 int64 inputs,
indefinite-A Haynsworth Schur complements, asymmetry/invalid-input guards,
Braess critical triangles, and exact statistical routines).

Uses zero bare ``assert`` statements so every check executes identically under
``python3 -I -B``, ``python3 -I -O -B``, and ``python3 -I -B -W error``.
"""

from __future__ import annotations

import argparse
from decimal import Decimal
from fractions import Fraction
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from typing import Any, Callable, Dict, List, Sequence, Tuple

_PKG_ROOT = Path(__file__).resolve().parent.parent
_PY_DIR = str(_PKG_ROOT / "python")
if _PY_DIR not in sys.path:
    sys.path.insert(0, _PY_DIR)

from exact_oracle import (
    ExactOracleError,
    clear_dyadic_congruence,
    clear_global_lcm,
    exact_det_q,
    exact_det_sign_q,
    exact_schur_haynsworth_q,
    exact_sym_inertia_q,
    exact_sym_pd_class_q,
    exact_sym_shift_class_q,
)
from grid_models import generate_benchmark_suite
from run_suite import (
    exact_fisher_two_sided_str,
    exact_mcnemar_two_sided_str,
    holm_bonferroni_adjust,
)


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"Test failure: {msg}")


def _scratch_parent() -> str | None:
    var_tmp = Path("/var/tmp")
    if var_tmp.is_dir() and os.access(var_tmp, os.W_OK):
        return str(var_tmp)
    return None


def _run_c_lines(binary: Path, lines: Sequence[str]) -> Tuple[int, List[Dict[str, Any]]]:
    payload = "\n".join(list(lines) + ["END"]) + "\n"
    proc = subprocess.run(
        [str(binary), "--batch-eval"],
        input=payload,
        text=True,
        capture_output=True,
        check=False,
    )
    if proc.returncode != 0:
        return proc.returncode, []
    rows = [json.loads(line) for line in proc.stdout.splitlines() if line.strip()]
    return 0, rows


# ---------------------------------------------------------------------------
# 1. Algebraic edge-case verification battery (12 targeted tests)
# ---------------------------------------------------------------------------

def run_edge_case_battery(c_binary: Path) -> int:
    passed = 0

    # E01: Zero matrices (det = 0, inertia = (0, n, 0), guard = 0)
    z4 = [[0] * 4 for _ in range(4)]
    _require(exact_det_sign_q(z4) == 0, "E01: zero det")
    _require(exact_sym_inertia_q(z4) == (0, 4, 0), "E01: zero inertia")
    _require(exact_sym_pd_class_q(z4) == 0, "E01: zero pd class")
    rc, rows = _run_c_lines(c_binary, ["G1 4 " + " ".join(["0"] * 16), "G2 4 " + " ".join(["0"] * 16)])
    _require(rc == 0 and rows[0]["exact"] == 0 and rows[0]["guard"] == 0, "E01: C11 G1 zero")
    _require(rows[1]["exact"] == 0 and rows[1]["guard"] == 0, "E01: C11 G2 zero")
    passed += 1

    # E02: Pure zero-diagonal hyperbolic matrices (2x2, 4x4, 6x6) — exercises C11 unimodular
    #      congruence pivot AND Python 2x2 Bunch-Kaufman pivot simultaneously!
    h4 = [
        [0, 3, 0, 5],
        [3, 0, 7, 0],
        [0, 7, 0, 11],
        [5, 0, 11, 0],
    ]
    _require(exact_sym_inertia_q(h4) == (2, 0, 2), "E02: 4x4 hyperbolic inertia")
    _require(exact_sym_pd_class_q(h4) == -1, "E02: 4x4 hyperbolic class")
    flat_h4 = " ".join(str(x) for row in h4 for x in row)
    rc, rows = _run_c_lines(c_binary, [f"G2 4 {flat_h4}", f"G3 2 2 1 1 {flat_h4}"])
    _require(rc == 0 and rows[0]["exact"] == -1 and rows[0]["guard"] == -1, "E02: C11 G2 hyperbolic")
    _require(rows[1]["ex_hayn"] == 1 and rows[1]["ex_in"] == [2, 0, 2] and rows[1]["ex_top"] == [1, 0, 1],
             "E02: C11 Haynsworth on zero-diagonal leading block")
    passed += 1

    # E03: Exact int64 entries strictly > 2^53 (forces exact precision-loss escalation!)
    big = (1 << 55) + 7
    m_big_pos = [[big, big - 1], [big - 1, big]]  # det = 2*big - 1 > 0
    m_big_neg = [[big, big + 1], [big + 1, big]]  # det = -(2*big + 1) < 0
    m_big_zero = [[big, big], [big, big]]
    _require(exact_det_sign_q(m_big_pos) == 1 and exact_det_sign_q(m_big_neg) == -1 and exact_det_sign_q(m_big_zero) == 0,
             "E03: Python >2^53 det")
    rc, rows = _run_c_lines(c_binary, [
        f"G1 2 {big} {big - 1} {big - 1} {big}",
        f"G1 2 {big} {big + 1} {big + 1} {big}",
        f"G1 2 {big} {big} {big} {big}",
        f"G2 2 {big} {big - 1} {big - 1} {big}",
        f"G2 2 {big} {big + 1} {big + 1} {big}",
    ])
    _require(rc == 0, "E03: C11 >2^53 run")
    _require([r["exact"] for r in rows] == [1, -1, 0, 1, -1], "E03: C11 >2^53 exact")
    _require([r["guard"] for r in rows] == [1, -1, 0, 1, -1], "E03: C11 >2^53 guard")
    _require(all(r["esc"] == 1 for r in rows), "E03: C11 >2^53 must escalate")
    passed += 1

    # E04: Indefinite leading block A with det(A) < 0 in Haynsworth Schur complement
    #      (explicitly exercises prev.sign < 0 sign correction in C11 exact_schur_haynsworth_i64!)
    j_indef = [
        [-5, 2, 1, 3],
        [2, 7, 4, -1],
        [1, 4, 9, 2],
        [3, -1, 2, 11],
    ]
    inf, intop, insch, hok, dok = exact_schur_haynsworth_q(j_indef, 2, 2)
    _require(hok and dok and intop == (1, 0, 1), "E04: Python indefinite-A Haynsworth")
    flat_ji = " ".join(str(x) for row in j_indef for x in row)
    rc, rows = _run_c_lines(c_binary, [f"G3 2 2 1 2 {flat_ji}"])
    _require(rc == 0 and rows[0]["ex_hayn"] == 1, "E04: C11 indefinite-A Haynsworth")
    _require(rows[0]["ex_in"] == list(inf) and rows[0]["ex_top"] == list(intop) and rows[0]["ex_schur"] == list(insch),
             "E04: Python vs C11 indefinite-A inertia parity")
    passed += 1

    # E05: Asymmetric matrix rejection in Python and C11 symmetric routines
    asym = [[4, 1], [2, 4]]
    raised = False
    try:
        exact_sym_inertia_q(asym)
    except ExactOracleError:
        raised = True
    _require(raised, "E05: Python asymmetric rejection")
    rc, _ = _run_c_lines(c_binary, ["G2 2 4 1 2 4"])
    _require(rc != 0, "E05: C11 asymmetric rejection")
    passed += 1

    # E06: Non-positive shift denominator rejection in Python and C11
    raised = False
    try:
        exact_sym_shift_class_q([[2, 0], [0, 2]], 1, 0)
    except ExactOracleError:
        raised = True
    _require(raised, "E06: Python a_den=0 rejection")
    rc, _ = _run_c_lines(c_binary, ["G3 1 1 1 0 2 0 0 2"])
    _require(rc != 0, "E06: C11 a_den=0 rejection")
    passed += 1

    # E07: Singular leading block A rejection in Schur/Haynsworth
    sing_top = [[1, 1, 2], [1, 1, 3], [2, 3, 5]]
    raised = False
    try:
        exact_schur_haynsworth_q(sing_top, 2, 1)
    except ExactOracleError:
        raised = True
    _require(raised, "E07: Python singular leading block rejection")
    rc, _ = _run_c_lines(c_binary, ["G3 2 1 1 1 1 1 2 1 1 3 2 3 5"])
    _require(rc != 0, "E07: C11 singular leading block rejection")
    passed += 1

    # E08: Exact 3-bus Kuramoto Braess critical triangle (2M, 2M, -M + delta)
    M = 1 << 46
    for delta, exp_cls in [(-1, -1), (0, 0), (1, 1)]:
        w12 = -M + delta
        # Reduced 2x2 swing Hessian: [[2M + w12, -w12], [-w12, 2M + w12]]
        mat_b = [[2 * M + w12, -w12], [-w12, 2 * M + w12]]
        _require(exact_sym_pd_class_q(mat_b) == exp_cls, f"E08: Python Braess delta={delta}")
        flat_b = f"{mat_b[0][0]} {mat_b[0][1]} {mat_b[1][0]} {mat_b[1][1]}"
        rc, rows = _run_c_lines(c_binary, [f"G2 2 {flat_b}"])
        _require(rc == 0 and rows[0]["exact"] == exp_cls and rows[0]["guard"] == exp_cls,
                 f"E08: C11 Braess delta={delta}")
    passed += 1

    # E09: Exact shunt-damping ejection boundary H_a = H + (a_num/a_den) I at a* = 7/4
    # H = [[4, 0], [0, -7]] -> H + (a_num/a_den)*I crosses 0 at a* = 7!
    # Wait: use 2x2 [[16, 4], [4, -6]] -> min eigenvalue exact rational?
    # Use H = [[-7, 0], [0, 12]] with denominator 4 -> H*4 => a* = 7/1;
    # Use H = [[3, -5], [-5, 3]] -> eigenvalues are -2 and +8, exact a* = 2 = 8/4!
    h_sh = [[3, -5], [-5, 3]]
    for a_num, a_den, exp_cls in [(7, 4, -1), (8, 4, 0), (9, 4, 1)]:
        cls_q, _ = exact_sym_shift_class_q(h_sh, a_num, a_den)
        _require(cls_q == exp_cls, f"E09: Python shift {a_num}/{a_den}")
        rc, rows = _run_c_lines(c_binary, [f"G3 1 1 {a_num} {a_den} 3 -5 -5 3"])
        _require(rc == 0 and rows[0]["exact"] == exp_cls and rows[0]["guard"] == exp_cls,
                 f"E09: C11 shift {a_num}/{a_den}")
    passed += 1

    # E10: Dyadic congruence D M D preserves det sign and inertia identically
    qmat = [
        [Fraction(5, 1 << 20), Fraction(-1, 1 << 8), Fraction(0)],
        [Fraction(-1, 1 << 8), Fraction(9, 1 << 4), Fraction(-3, 1)],
        [Fraction(0), Fraction(-3, 1), Fraction(11 << 12, 1)],
    ]
    un_m, _ = clear_global_lcm(qmat)
    dy_m, _ = clear_dyadic_congruence(qmat)
    _require(exact_det_sign_q(un_m) == exact_det_sign_q(dy_m) == exact_det_sign_q(qmat), "E10: det sign")
    _require(exact_sym_inertia_q(un_m) == exact_sym_inertia_q(dy_m) == exact_sym_inertia_q(qmat), "E10: inertia")
    _require(max(abs(x) for r in dy_m for x in r) < max(abs(x) for r in un_m for x in r), "E10: bit shrink")
    passed += 1

    # E11: Exact non-symmetric 3x3 Schur complement det(J) = det(A) * det(J_R)
    ns3 = [
        [5, 2, -1],
        [-3, 7, 4],
        [2, -5, 11],
    ]
    det_ns3 = exact_det_q(ns3)
    A2 = [[5, 2], [-3, 7]]
    det_a2 = exact_det_q(A2)
    # Exact Schur complement scalar: 11 - [2, -5] * A2^{-1} * [-1, 4]^T
    from exact_oracle import exact_schur_complement_q
    jr1 = exact_schur_complement_q(ns3, 2, 1)
    _require(det_ns3 == det_a2 * jr1[0][0], "E11: non-symmetric Schur determinant identity")
    passed += 1

    # E12: Exact statistical routines against exact hand-computed values
    mc_str, mc_flt = exact_mcnemar_two_sided_str(10, 0)
    # 2 * 2^{-10} = 2^{-9} = 1/512 = 0.001953125
    _require(abs(mc_flt - (1.0 / 512.0)) < 1e-12, f"E12: McNemar(10,0)={mc_str}")
    fi_str, fi_flt = exact_fisher_two_sided_str(4, 0, 0, 4)
    # 2 / C(8,4) = 2 / 70 = 1/35
    _require(abs(fi_flt - (1.0 / 35.0)) < 1e-12, f"E12: Fisher(4,0,0,4)={fi_str}")
    hm = holm_bonferroni_adjust([("a", Decimal("0.01")), ("b", Decimal("0.04"))])
    _require(abs(hm["a"][1] - 0.02) < 1e-12 and abs(hm["b"][1] - 0.04) < 1e-12, "E12: Holm adjust")
    passed += 1

    return passed


# ---------------------------------------------------------------------------
# 2. Strict Source-Mutation Killer Suite (20 mutations across C11 + Python)
# ---------------------------------------------------------------------------

def _build_witness_batch() -> Tuple[str, List[Dict[str, Any]], List[Any]]:
    """Build a compact high-leverage witness battery for killing C11 & Python mutants."""
    suite = generate_benchmark_suite()
    # Select 60 high-signal cliff + control instances (20 G1, 20 G2, 20 G3) plus synthetic edge witnesses
    chosen = (
        suite[0:15] + suite[1000:1005]       # G1 cliff + control
        + suite[1334:1349] + suite[2334:2339] # G2 cliff + control
        + suite[2667:2682] + suite[3667:3672] # G3 cliff + control
    )
    lines: List[str] = []
    for inst in chosen:
        n = len(inst.matrix)
        flat = " ".join(str(x) for row in inst.matrix for x in row)
        if inst.family == "G1":
            lines.append(f"G1 {n} {flat}")
        elif inst.family == "G2":
            lines.append(f"G2 {n} {flat}")
        else:
            lines.append(f"G3 {inst.n1} {inst.n2} {inst.a_num} {inst.a_den} {flat}")

    # Add edge witnesses: zero-diagonal hyperbolic, >2^53, indefinite-A Haynsworth,
    # exact shift boundary, and row-swap determinant witness
    big = (1 << 55) + 7
    lines.extend([
        "G1 2 0 3 2 0",  # forces row swap in det (det = -6 => sign = -1)
        f"G1 2 {big} {big + 1} {big + 1} {big}",
        "G2 4 0 3 0 5 3 0 7 0 0 7 0 11 5 0 11 0",  # zero-diagonal hyperbolic
        "G3 2 2 1 2 -5 2 1 3 2 7 4 -1 1 4 9 2 3 -1 2 11",  # det(A) < 0 Haynsworth
        "G3 1 1 7 4 3 -5 -5 3",
        "G3 1 1 9 4 3 -5 -5 3",
        "END",
    ])
    return "\n".join(lines) + "\n", [], chosen


def _verify_c_mutant_is_killed(
    tmp_dir: Path,
    c_dir: Path,
    rel_file: str,
    old_snip: str,
    new_snip: str,
    witness_payload: str,
    gold_rows: Sequence[Dict[str, Any]],
    extra_check: Callable[[Path], bool] | None = None,
) -> bool:
    """Apply a single C11 source mutation, recompile, and check that tests kill it."""
    work = tmp_dir / "c_mut"
    if work.exists():
        shutil.rmtree(work)
    shutil.copytree(c_dir, work)

    target = work / rel_file
    src = target.read_text(encoding="utf-8")
    if src.count(old_snip) != 1:
        raise RuntimeError(f"Mutation target in {rel_file} matched {src.count(old_snip)} times (expected 1): {old_snip!r}")
    target.write_text(src.replace(old_snip, new_snip, 1), encoding="utf-8")

    bin_path = work / "mutant_cli"
    comp = subprocess.run(
        [
            "gcc", "-std=c11", "-O2", "-ffp-contract=off",
            str(work / "exact_oracle.c"),
            str(work / "wilkinson_guard.c"),
            str(work / "powergrid_cli.c"),
            "-lm", "-o", str(bin_path),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    if comp.returncode != 0:
        raise RuntimeError(f"Mutant in {rel_file} failed to compile:\n{comp.stderr}")

    proc = subprocess.run(
        [str(bin_path), "--batch-eval"],
        input=witness_payload,
        text=True,
        capture_output=True,
        check=False,
    )
    if proc.returncode != 0:
        return True

    mut_rows = [json.loads(line) for line in proc.stdout.splitlines() if line.strip()]
    if len(mut_rows) != len(gold_rows):
        return True
    for g, m in zip(gold_rows, mut_rows):
        if m["exact"] != g["exact"] or m["guard"] != g["exact"]:
            return True
        if g["fam"] == "G3":
            if (
                m["ex_hayn"] != 1
                or m["ex_in"] != g["ex_in"]
                or m["ex_top"] != g["ex_top"]
                or m["ex_schur"] != g["ex_schur"]
            ):
                return True

    if extra_check is not None:
        return extra_check(bin_path)
    return False


def _verify_py_mutant_is_killed(
    tmp_dir: Path,
    py_file: Path,
    old_snip: str,
    new_snip: str,
    chosen_instances: Sequence[Any],
) -> bool:
    """Apply a single Python source mutation in exact_oracle.py and verify it is killed."""
    src = py_file.read_text(encoding="utf-8")
    if src.count(old_snip) != 1:
        raise RuntimeError(f"Python mutation target matched {src.count(old_snip)} times: {old_snip!r}")
    mut_path = tmp_dir / "mut_exact_oracle.py"
    mut_path.write_text(src.replace(old_snip, new_snip, 1), encoding="utf-8")

    spec = importlib.util.spec_from_file_location("mut_exact_oracle", mut_path)
    if spec is None or spec.loader is None:
        raise RuntimeError("Failed to load mutant module spec.")
    mod = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(mod)
    except Exception:
        return True

    try:
        # 1. Row-swap det test
        if mod.exact_det_sign_q([[0, 3], [2, 0]]) != -1:
            return True
        # 2. Zero-diagonal 4x4 hyperbolic inertia test
        h4 = [[0, 3, 0, 5], [3, 0, 7, 0], [0, 7, 0, 11], [5, 0, 11, 0]]
        if mod.exact_sym_inertia_q(h4) != (2, 0, 2):
            return True
        # 3. Indefinite-A Haynsworth & Schur test
        j_indef = [[-5, 2, 1, 3], [2, 7, 4, -1], [1, 4, 9, 2], [3, -1, 2, 11]]
        inf, intop, insch, hok, dok = mod.exact_schur_haynsworth_q(j_indef, 2, 2)
        if not (hok and dok and inf == (3, 0, 1) and intop == (1, 0, 1) and insch == (2, 0, 0)):
            return True
        # 4. Exact shift boundary test
        cls_m, _ = mod.exact_sym_shift_class_q([[3, -5], [-5, 3]], 7, 4)
        cls_p, _ = mod.exact_sym_shift_class_q([[3, -5], [-5, 3]], 9, 4)
        if cls_m != -1 or cls_p != 1:
            return True
        # 5. Dyadic congruence test (both denominator clearing and greedy 2-adic stripping)
        qmat = [
            [Fraction(5, 1 << 20), Fraction(-1, 1 << 8)],
            [Fraction(-1, 1 << 8), Fraction(9 << 8, 1)],
        ]
        dy_m, _ = mod.clear_dyadic_congruence(qmat)
        if exact_det_sign_q(dy_m) != exact_det_sign_q(qmat):
            return True
        if max(abs(x) for r in dy_m for x in r) >= (1 << 22):
            return True
        # Off-diagonal 2-adic stripping witness (exercises greedy reduction loop:
        # e=[0, 10] before drop -> e=[-10, 10] after drop, shrinking off-diag 1024 -> 1)
        q_strip = [
            [Fraction(0), Fraction(1)],
            [Fraction(1), Fraction(1, 1 << 20)],
        ]
        dy_s, _ = mod.clear_dyadic_congruence(q_strip)
        if exact_det_sign_q(dy_s) != exact_det_sign_q(q_strip):
            return True
        if max(abs(x) for r in dy_s for x in r) > 4:
            return True
        # 6. Check subset of grid suite instances against golden exact oracle
        for inst in chosen_instances[:12]:
            if inst.family == "G1":
                if mod.exact_det_sign_q(inst.matrix) != exact_det_sign_q(inst.matrix):
                    return True
            elif inst.family == "G2":
                if mod.exact_sym_pd_class_q(inst.matrix) != exact_sym_pd_class_q(inst.matrix):
                    return True
    except Exception:
        return True
    return False


def run_mutation_suite(c_binary: Path) -> Tuple[int, int, List[str]]:
    witness_payload, _, chosen = _build_witness_batch()
    gold_proc = subprocess.run(
        [str(c_binary), "--batch-eval"],
        input=witness_payload,
        text=True,
        capture_output=True,
        check=True,
    )
    gold_rows = [json.loads(line) for line in gold_proc.stdout.splitlines() if line.strip()]

    def check_asym_rejected(bin_path: Path) -> bool:
        # Exercise exact_sym_inertia_bi directly via --bench-dyadic-bareiss
        proc = subprocess.run(
            [str(bin_path), "--bench-dyadic-bareiss"],
            input="SYM 2 1 4 1 2 4 4 1 2 4\nEND\n",
            text=True,
            capture_output=True,
            check=False,
        )
        return proc.returncode == 0  # Killed if mutant failed to reject asymmetric matrix!

    def check_neg_diag_fastpath(bin_path: Path) -> bool:
        rc, rows = _run_c_lines(bin_path, ["G2 2 10 1 1 10", "G2 2 -5 1 1 10"])
        if rc != 0:
            return True
        return rows[0]["guard"] != 1 or rows[1]["guard"] != -1

    c_mutations: List[Tuple[str, str, str, str, Callable[[Path], bool] | None]] = [
        # --- 7 mutations in c/exact_oracle.c ---
        (
            "M01_c_bareiss_det_swap_sign",
            "exact_oracle.c",
            "parity = -parity;\n        }",
            "/* parity = -parity; */\n        }",
            None,
        ),
        (
            "M02_c_bareiss_det_div_prev",
            "exact_oracle.c",
            "rc = bi_div_exact(&q, &num, &prev);\n                if (rc != BI_OK) { return rc; }\n                bi_copy(&M[i][j], &q);\n                track_bits(&M[i][j], &max_b);\n            }\n        }\n        bi_copy(&prev, &M[k][k]);\n    }\n\n    *out_sign = parity * M[n - 1][n - 1].sign;",
            "bi_copy(&q, &num); rc = BI_OK;\n                if (rc != BI_OK) { return rc; }\n                bi_copy(&M[i][j], &q);\n                track_bits(&M[i][j], &max_b);\n            }\n        }\n        bi_copy(&prev, &M[k][k]);\n    }\n\n    *out_sign = parity * M[n - 1][n - 1].sign;",
            None,
        ),
        (
            "M03_c_sym_inertia_sign_flip",
            "exact_oracle.c",
            "if (M[k][k].sign * prev.sign > 0) {\n            pos++;\n        } else {\n            neg++;\n        }",
            "if (M[k][k].sign * prev.sign < 0) {\n            pos++;\n        } else {\n            neg++;\n        }",
            None,
        ),
        (
            "M04_c_sym_zero_diag_pivot",
            "exact_oracle.c",
            "/* Unimodular congruence creates nonzero diagonal 2 * M[off_p][off_q]. */\n            {\n                int rc = sym_add_rc_active(n, k, M, off_p, off_q, &max_b);\n                if (rc != EXACT_OK) { return rc; }\n            }\n            piv = off_p;",
            "zero += (n - k); break; /* bypassed hyperbolic pivot */",
            None,
        ),
        (
            "M05_c_haynsworth_neg_prev_sign",
            "exact_oracle.c",
            "if (prev.sign < 0) {\n                bi_negate(&g_work_schur[i][j]);\n            }",
            "if (prev.sign > 0) {\n                bi_negate(&g_work_schur[i][j]);\n            }",
            None,
        ),
        (
            "M06_c_shift_add_num_broken",
            "exact_oracle.c",
            "rc = bi_add(&g_work_a[i][j], &scaled, &b_num);",
            "rc = bi_sub(&g_work_a[i][j], &scaled, &b_num);",
            None,
        ),
        (
            "M07_c_asym_guard_removed",
            "exact_oracle.c",
            "if (M[i][j].sign != M[j][i].sign || bi_cmp_abs(&M[i][j], &M[j][i]) != 0) {\n                return EXACT_ERR_ASYM;\n            }",
            "if (0 && (M[i][j].sign != M[j][i].sign || bi_cmp_abs(&M[i][j], &M[j][i]) != 0)) {\n                return EXACT_ERR_ASYM;\n            }",
            check_asym_rejected,
        ),
        # --- 7 mutations in c/wilkinson_guard.c ---
        (
            "M08_c_guard_det_tube_bypass",
            "wilkinson_guard.c",
            "if (ok && isfinite(eta) && eta < 0.25) {\n            *out_sign = parity * u_sign;\n            *out_escalated = 0;\n            return EXACT_OK;\n        }",
            "if (ok && isfinite(eta)) {\n            *out_sign = parity * u_sign;\n            *out_escalated = 0;\n            return EXACT_OK;\n        }",
            None,
        ),
        (
            "M09_c_guard_det_lu_swap_sign",
            "wilkinson_guard.c",
            "parity = -parity;\n        }\n\n        {\n            double diag = lu[k * n + k];",
            "/* parity = -parity; */\n        }\n\n        {\n            double diag = lu[k * n + k];",
            None,
        ),
        (
            "M10_c_guard_neg_diag_fastpath_flipped",
            "wilkinson_guard.c",
            "if (H[i * n + i] < 0) {\n            *out_class = -1;\n            *out_escalated = 0;\n            return EXACT_OK;\n        }",
            "if (H[i * n + i] > 0) {\n            *out_class = -1;\n            *out_escalated = 0;\n            return EXACT_OK;\n        }",
            check_neg_diag_fastpath,
        ),
        (
            "M11_c_guard_rump_shift_zeroed",
            "wilkinson_guard.c",
            "double shift_i = alpha + 4.0 * UNIT_ROUNDOFF * fabs(H_eq[i * n + i]);",
            "double shift_i = 0.0; (void)alpha;",
            None,
        ),
        (
            "M12_c_guard_sym_no_exact_fallback",
            "wilkinson_guard.c",
            "*out_escalated = 1;\n    return exact_sym_pd_class_i64(n, H, out_class, out_max_bits);",
            "*out_escalated = 1;\n    *out_class = 1; (void)out_max_bits; return EXACT_OK;",
            None,
        ),
        (
            "M13_c_guard_rayleigh_witness_sign",
            "wilkinson_guard.c",
            "if (isfinite(q) && isfinite(err_bound) && (q + err_bound < 0.0)) {\n            return -1;\n        }",
            "if (isfinite(q) && isfinite(err_bound) && (q + err_bound < 0.0)) {\n            return 1;\n        }",
            None,
        ),
        (
            "M14_c_guard_shift_fallback_bypass",
            "wilkinson_guard.c",
            "*out_escalated = 1;\n    return exact_sym_shift_class_i64(n, H, a_num, a_den, out_class, NULL, out_max_bits);",
            "*out_escalated = 1;\n    *out_class = 1; (void)a_num; (void)a_den; (void)out_max_bits; return EXACT_OK;",
            None,
        ),
    ]

    py_mutations: List[Tuple[str, str, str]] = [
        # --- 6 mutations in python/exact_oracle.py ---
        (
            "M15_py_det_swap_sign",
            "A[k], A[piv] = A[piv], A[k]\n            sign = -sign",
            "A[k], A[piv] = A[piv], A[k]\n            sign = sign",
        ),
        (
            "M16_py_sym_1x1_sign",
            "if d > 0:\n                pos += 1\n            else:\n                neg += 1",
            "if d < 0:\n                pos += 1\n            else:\n                neg += 1",
        ),
        (
            "M17_py_sym_2x2_hyperbolic",
            "pos += 1\n        neg += 1\n        u_vec = [A[r][k] for r in range(n)]",
            "pos += 2\n        u_vec = [A[r][k] for r in range(n)]",
        ),
        (
            "M18_py_schur_sign",
            "acc -= B21[i][k] * X[k][j]",
            "acc += B21[i][k] * X[k][j]",
        ),
        (
            "M19_py_shift_sign",
            "A[i][i] += shift",
            "A[i][i] -= shift",
        ),
        (
            "M20_py_dyadic_drop_disabled",
            "if max_drop is not None and max_drop > 0:\n                e[i] -= max_drop",
            "if False and max_drop is not None and max_drop > 0:\n                e[i] -= max_drop",
        ),
    ]

    killed = 0
    survived: List[str] = []
    c_dir = _PKG_ROOT / "c"
    py_file = _PKG_ROOT / "python" / "exact_oracle.py"

    with tempfile.TemporaryDirectory(prefix="pg_mut_", dir=_scratch_parent()) as tmp_s:
        tmp_dir = Path(tmp_s)
        for name, rel, old_s, new_s, extra in c_mutations:
            if _verify_c_mutant_is_killed(tmp_dir, c_dir, rel, old_s, new_s, witness_payload, gold_rows, extra):
                killed += 1
            else:
                survived.append(name)

        for name, old_s, new_s in py_mutations:
            if _verify_py_mutant_is_killed(tmp_dir, py_file, old_s, new_s, chosen):
                killed += 1
            else:
                survived.append(name)

    total = len(c_mutations) + len(py_mutations)
    return killed, total, survived


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run edge-case and mutation test suite.")
    parser.add_argument("--c-strict", required=True, type=Path, help="Path to compiled C11 strict CLI")
    args = parser.parse_args(argv)

    edge_passed = run_edge_case_battery(args.c_strict)
    killed, total, survived = run_mutation_suite(args.c_strict)

    report = {
        "status": "PASS" if (edge_passed == 12 and killed == total) else "FAIL",
        "edge_cases_passed": f"{edge_passed}/12",
        "mutations_killed": f"{killed}/{total}",
        "survived": survived,
    }
    print(json.dumps(report, indent=2))
    _require(edge_passed == 12, f"Expected 12/12 edge cases, got {edge_passed}")
    _require(killed == total, f"Mutants survived: {survived}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
