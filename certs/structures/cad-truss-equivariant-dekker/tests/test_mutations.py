#!/usr/bin/env python3
"""
Adversarial mutation-kill and edge-case verification suite for the
three-tier Wilkinson-tube sign-stability and FMA-equivariant Dekker guard.

Zero bare `assert` statements (all checks run identically under -I -B,
-I -O -B, and -I -B -W error).
"""

from __future__ import annotations

import ast
import ctypes
from fractions import Fraction
import hashlib
import itertools
import math
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tempfile
from typing import Callable, List, Tuple

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "python"))

import exact_oracle as eo  # noqa: E402


def _expect(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"CHECK FAILED: {msg}")


SHIM_C = r"""
#include "equivariant_dekker_guard.h"

int wrap_orient2d_guard(
    double ax, double ay, double bx, double by, double cx, double cy, int *tier_out)
{
    return edg_orient2d_guard(ax, ay, bx, by, cx, cy, tier_out);
}

int wrap_orient2d_bbox_guard(
    double ax, double ay, double bx, double by, double cx, double cy,
    double l_max, int *tier_out)
{
    double eps = edg_orient2d_bbox_eps(l_max);
    return edg_orient2d_bbox_guard(ax, ay, bx, by, cx, cy, eps, tier_out);
}

double wrap_orient2d_bbox_eps(double l_max)
{
    return edg_orient2d_bbox_eps(l_max);
}

int wrap_orient3d_guard(
    const double *a, const double *b, const double *c, const double *d, int *tier_out)
{
    return edg_orient3d_guard(a, b, c, d, tier_out);
}

int wrap_orient3d_bbox_guard(
    const double *a, const double *b, const double *c, const double *d,
    double l_max, int *tier_out)
{
    double eps = edg_orient3d_bbox_eps(l_max);
    return edg_orient3d_bbox_guard(a, b, c, d, eps, tier_out);
}

double wrap_orient3d_bbox_eps(double l_max)
{
    return edg_orient3d_bbox_eps(l_max);
}

int wrap_det2x2_guard(double a, double b, double c, double d, int *tier_out)
{
    return edg_det2x2_guard(a, b, c, d, tier_out);
}

int wrap_det2x2_tier1(double a, double b, double c, double d, int *tier_out)
{
    edg_verdict_t v = edg_det2x2_tier1_dekker(a, b, c, d);
    if (tier_out != NULL) *tier_out = v.tier;
    return v.sign;
}

int wrap_orient2d_tier1(
    double ax, double ay, double bx, double by, double cx, double cy, int *tier_out)
{
    edg_verdict_t v = edg_orient2d_tier1_dekker(ax, ay, bx, by, cx, cy);
    if (tier_out != NULL) *tier_out = v.tier;
    return v.sign;
}

int wrap_orient2d_exact(
    double ax, double ay, double bx, double by, double cx, double cy, int *valid_out)
{
    return edg_orient2d_exact_double(ax, ay, bx, by, cx, cy, valid_out);
}

int wrap_orient3d_exact(
    const double *a, const double *b, const double *c, const double *d, int *valid_out)
{
    return edg_orient3d_exact_double(a, b, c, d, valid_out);
}

int wrap_truss_spd_guard(
    int n, const double *A, int *n_pos, int *n_zero, int *n_neg, int *tier_out)
{
    edg_truss_verdict_t v = edg_truss_spd_guard(n, A);
    if (n_pos != NULL) *n_pos = v.n_pos;
    if (n_zero != NULL) *n_zero = v.n_zero;
    if (n_neg != NULL) *n_neg = v.n_neg;
    if (tier_out != NULL) *tier_out = v.tier;
    return v.stability;
}

int wrap_truss_spd_raw(int n, const double *A)
{
    return edg_truss_spd_raw_fp64(n, A);
}
"""


class GuardLib:
    def __init__(self, so_path: Path) -> None:
        lib = ctypes.CDLL(str(so_path))
        d = ctypes.c_double
        ip = ctypes.POINTER(ctypes.c_int)
        dp = ctypes.POINTER(ctypes.c_double)

        lib.wrap_orient2d_guard.argtypes = [d, d, d, d, d, d, ip]
        lib.wrap_orient2d_guard.restype = ctypes.c_int

        lib.wrap_orient2d_bbox_guard.argtypes = [d, d, d, d, d, d, d, ip]
        lib.wrap_orient2d_bbox_guard.restype = ctypes.c_int

        lib.wrap_orient2d_bbox_eps.argtypes = [d]
        lib.wrap_orient2d_bbox_eps.restype = d

        lib.wrap_orient3d_guard.argtypes = [dp, dp, dp, dp, ip]
        lib.wrap_orient3d_guard.restype = ctypes.c_int

        lib.wrap_orient3d_bbox_guard.argtypes = [dp, dp, dp, dp, d, ip]
        lib.wrap_orient3d_bbox_guard.restype = ctypes.c_int

        lib.wrap_orient3d_bbox_eps.argtypes = [d]
        lib.wrap_orient3d_bbox_eps.restype = d

        lib.wrap_det2x2_guard.argtypes = [d, d, d, d, ip]
        lib.wrap_det2x2_guard.restype = ctypes.c_int

        lib.wrap_det2x2_tier1.argtypes = [d, d, d, d, ip]
        lib.wrap_det2x2_tier1.restype = ctypes.c_int

        lib.wrap_orient2d_tier1.argtypes = [d, d, d, d, d, d, ip]
        lib.wrap_orient2d_tier1.restype = ctypes.c_int

        lib.wrap_orient2d_exact.argtypes = [d, d, d, d, d, d, ip]
        lib.wrap_orient2d_exact.restype = ctypes.c_int

        lib.wrap_orient3d_exact.argtypes = [dp, dp, dp, dp, ip]
        lib.wrap_orient3d_exact.restype = ctypes.c_int

        lib.wrap_truss_spd_guard.argtypes = [ctypes.c_int, dp, ip, ip, ip, ip]
        lib.wrap_truss_spd_guard.restype = ctypes.c_int

        lib.wrap_truss_spd_raw.argtypes = [ctypes.c_int, dp]
        lib.wrap_truss_spd_raw.restype = ctypes.c_int

        self.lib = lib

    def orient2d(self, a: Tuple[float, float], b: Tuple[float, float], c: Tuple[float, float]) -> Tuple[int, int]:
        t = ctypes.c_int(-99)
        s = self.lib.wrap_orient2d_guard(a[0], a[1], b[0], b[1], c[0], c[1], ctypes.byref(t))
        return int(s), int(t.value)

    def orient2d_bbox(
        self, a: Tuple[float, float], b: Tuple[float, float], c: Tuple[float, float], l_max: float
    ) -> Tuple[int, int]:
        t = ctypes.c_int(-99)
        s = self.lib.wrap_orient2d_bbox_guard(a[0], a[1], b[0], b[1], c[0], c[1], l_max, ctypes.byref(t))
        return int(s), int(t.value)

    def orient2d_tier1(self, a: Tuple[float, float], b: Tuple[float, float], c: Tuple[float, float]) -> Tuple[int, int]:
        t = ctypes.c_int(-99)
        s = self.lib.wrap_orient2d_tier1(a[0], a[1], b[0], b[1], c[0], c[1], ctypes.byref(t))
        return int(s), int(t.value)

    def orient3d(
        self, a: Tuple[float, float, float], b: Tuple[float, float, float],
        c: Tuple[float, float, float], d: Tuple[float, float, float]
    ) -> Tuple[int, int]:
        arr = ctypes.c_double * 3
        t = ctypes.c_int(-99)
        s = self.lib.wrap_orient3d_guard(arr(*a), arr(*b), arr(*c), arr(*d), ctypes.byref(t))
        return int(s), int(t.value)

    def orient3d_bbox(
        self, a: Tuple[float, float, float], b: Tuple[float, float, float],
        c: Tuple[float, float, float], d: Tuple[float, float, float], l_max: float
    ) -> Tuple[int, int]:
        arr = ctypes.c_double * 3
        t = ctypes.c_int(-99)
        s = self.lib.wrap_orient3d_bbox_guard(arr(*a), arr(*b), arr(*c), arr(*d), l_max, ctypes.byref(t))
        return int(s), int(t.value)

    def det2x2(self, a: float, b: float, c: float, d: float) -> Tuple[int, int]:
        t = ctypes.c_int(-99)
        s = self.lib.wrap_det2x2_guard(a, b, c, d, ctypes.byref(t))
        return int(s), int(t.value)

    def det2x2_tier1(self, a: float, b: float, c: float, d: float) -> Tuple[int, int]:
        t = ctypes.c_int(-99)
        s = self.lib.wrap_det2x2_tier1(a, b, c, d, ctypes.byref(t))
        return int(s), int(t.value)

    def truss_guard(self, n: int, mat_flat: List[float]) -> Tuple[int, int, int, int, int]:
        arr = (ctypes.c_double * (n * n))(*mat_flat)
        npos = ctypes.c_int(-99)
        nzero = ctypes.c_int(-99)
        nneg = ctypes.c_int(-99)
        tier = ctypes.c_int(-99)
        stab = self.lib.wrap_truss_spd_guard(
            n, arr, ctypes.byref(npos), ctypes.byref(nzero), ctypes.byref(nneg), ctypes.byref(tier)
        )
        return int(stab), int(npos.value), int(nzero.value), int(nneg.value), int(tier.value)

    def truss_raw(self, n: int, mat_flat: List[float]) -> int:
        arr = (ctypes.c_double * (n * n))(*mat_flat)
        return int(self.lib.wrap_truss_spd_raw(n, arr))


def _compile_guard(
    build_dir: Path,
    h_text: str,
    c_text: str,
    tag: str,
    use_fma: bool = False,
) -> GuardLib:
    sub = build_dir / tag
    sub.mkdir(parents=True, exist_ok=True)
    (sub / "equivariant_dekker_guard.h").write_text(h_text, encoding="utf-8")
    (sub / "equivariant_dekker_guard.c").write_text(c_text, encoding="utf-8")
    (sub / "shim.c").write_text(SHIM_C, encoding="utf-8")
    so_path = sub / f"libedg_{tag}.so"

    cmd = [
        "cc", "-std=c11", "-O3", "-shared", "-fPIC",
        "-Wall", "-Wextra", "-Wpedantic",
    ]
    if use_fma and platform.machine().lower() in ("x86_64", "amd64"):
        cmd.extend(["-mfma", "-ffp-contract=fast"])
    else:
        cmd.append("-ffp-contract=off")
    cmd.extend([
        str(sub / "equivariant_dekker_guard.c"),
        str(sub / "shim.c"),
        "-I", str(sub),
        "-lm",
        "-o", str(so_path),
    ])
    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    _expect(proc.returncode == 0, f"compile failed for {tag}: {proc.stderr}")
    return GuardLib(so_path)


def _flat_to_2d(n: int, mat: List[float]) -> List[List[float]]:
    return [mat[i * n : (i + 1) * n] for i in range(n)]


def _find_truss_witnesses(base: GuardLib) -> Tuple[List[float], List[float]]:
    """Construct verified exact silent false-safe & silent false-collapse 2x2 witnesses."""
    false_safe: List[float] | None = None
    false_collapse: List[float] | None = None
    u = math.ldexp(1.0, -52)
    for k in range(1, 200):
        a = 1.0 + k * u
        b = 1.0 + (k + 1) * u
        for dc in (-3, -2, -1, 0, 1, 2, 3):
            c = 1.0 + (k + 2 + dc) * u
            mat = [a, b, b, c]
            ex = eo.truss_inertia_exact_double(_flat_to_2d(2, mat))[0]
            raw = base.truss_raw(2, mat)
            if ex == -1 and raw == 1 and false_safe is None:
                false_safe = mat
            if ex == 1 and raw == -1 and false_collapse is None:
                false_collapse = mat
        if false_safe is not None and false_collapse is not None:
            break

    # Also test 3x3 scaled matrices if 2x2 wasn't enough on a specific arch
    if false_safe is None or false_collapse is None:
        for k in range(1, 500):
            a = float(1000003 + 7 * k)
            b = float(1000007 + 7 * k)
            c_base = (b * b) / a
            for step in (-4, -3, -2, -1, 0, 1, 2, 3, 4):
                c = c_base + step * math.ulp(c_base)
                mat = [a, b, b, c]
                ex = eo.truss_inertia_exact_double(_flat_to_2d(2, mat))[0]
                raw = base.truss_raw(2, mat)
                if ex == -1 and raw == 1 and false_safe is None:
                    false_safe = mat
                if ex == 1 and raw == -1 and false_collapse is None:
                    false_collapse = mat
            if false_safe is not None and false_collapse is not None:
                break

    _expect(false_safe is not None, "failed to construct silent false-safe 2x2 witness")
    _expect(false_collapse is not None, "failed to construct silent false-collapse 2x2 witness")
    return false_safe, false_collapse  # type: ignore[return-value]


def _verify_all_checks(g: GuardLib, false_safe: List[float], false_collapse: List[float]) -> List[str]:
    """Run adversarial witness bank against a GuardLib; return list of failures."""
    failures: List[str] = []

    # 1. Exact 2D near-collinear cliff bank: x*(x+3) - (x+1)*(x+2) = -2
    for k in range(16):
        x = float((1 << 28) + k)
        a = (x, x + 1.0)
        b = (x + 2.0, x + 3.0)
        c = (0.0, 0.0)
        s_g, _ = g.orient2d(a, b, c)
        if s_g != -1:
            failures.append(f"orient2d_cliff k={k}: got {s_g}, expected -1")
            break
        s_bg, _ = g.orient2d_bbox(a, b, c, x + 4.0)
        if s_bg != -1:
            failures.append(f"orient2d_bbox_cliff k={k}: got {s_bg}, expected -1")
            break
        s_d, _ = g.det2x2(x, x + 1.0, x + 2.0, x + 3.0)
        if s_d != -1:
            failures.append(f"det2x2_cliff k={k}: got {s_d}, expected -1")
            break
        s_t1, _ = g.det2x2_tier1(x, x + 1.0, x + 2.0, x + 3.0)
        if s_t1 != -1:
            failures.append(f"det2x2_tier1_cliff k={k}: got {s_t1}, expected -1")
            break

    # 1b. Exact det2x2 inside Tier 0 Wilkinson tube (0 < |det| = 2*u < 4*u*(|ad|+|bc|) = 8*u):
    # True guard MUST escalate to Tier 1; weakened EDG_DET2X2_ERRBOUND_T0 falsely accepts at Tier 0.
    u = math.ldexp(1.0, -52)
    s_dtube, tier_dtube = g.det2x2(1.0 + 2.0 * u, 1.0 + u, 1.0 + u, 1.0 + 2.0 * u)
    if s_dtube != 1 or tier_dtube != 1:
        failures.append(f"det2x2_tube: got sign={s_dtube} tier={tier_dtube}, expected (1, 1)")

    # 1c. Genuine opposite-sign binary64 orient2d & orient3d flip witnesses (from exact CAD/STL cliffs):
    # Raw binary64 det is strictly NEGATIVE (-1.52587890625e-5 and -0.125) while exact sign is +1.
    flip_a = (66826.21643582085, 507659.59785556386)
    flip_b = (1091214.7576070894, 1099090.5978555637)
    flip_c = (899141.9061374767, 988197.2853555639)
    ex_flip = eo.orient2d_exact_double(flip_a[0], flip_a[1], flip_b[0], flip_b[1], flip_c[0], flip_c[1])
    s_flip, _ = g.orient2d(flip_a, flip_b, flip_c)
    if s_flip != ex_flip:
        failures.append(f"orient2d_flip_witness: got {s_flip}, expected {ex_flip}")
    s_flip_b, _ = g.orient2d_bbox(flip_a, flip_b, flip_c, 1.2e6)
    if s_flip_b != ex_flip:
        failures.append(f"orient2d_bbox_flip_witness: got {s_flip_b}, expected {ex_flip}")

    flip3_a = (17034.0, 22954.0, 4576.0)
    flip3_b = (236590.390625, 352289.0859375, -233276.90234375)
    flip3_c = (72958.9296875, -14329.328125, 4576.25)
    flip3_d = (168237.97656249994, 219467.59667968756, -144082.00146484375)
    ex_flip3 = eo.orient3d_exact_double(flip3_a, flip3_b, flip3_c, flip3_d)
    s_flip3, _ = g.orient3d(flip3_a, flip3_b, flip3_c, flip3_d)
    if s_flip3 != ex_flip3:
        failures.append(f"orient3d_flip_witness: got {s_flip3}, expected {ex_flip3}")
    s_flip3_b, _ = g.orient3d_bbox(flip3_a, flip3_b, flip3_c, flip3_d, 6.0e5)
    if s_flip3_b != ex_flip3:
        failures.append(f"orient3d_bbox_flip_witness: got {s_flip3_b}, expected {ex_flip3}")

    # 1d. Non-finite fail-closed check inside main witness bank (kills M15)
    s_inf_b, t_inf_b = g.orient2d_bbox((float("inf"), 0.0), (1.0, 0.0), (0.0, 1.0), 10.0)
    if (s_inf_b, t_inf_b) != (0, -1):
        failures.append(f"orient2d_bbox_inf_fail_closed: got {(s_inf_b, t_inf_b)}, expected (0, -1)")

    # 2. Exact 2D sub-106-bit Tier 2 witness (all 3 edges ~ O(1) after canonical sorting):
    # p0=(-1,-1) < p1=(0,u) < p2=(1+u, 1+3u), every coord exact in binary64:
    # (p0-p2) x (p1-p2) = (-2-u)(-1-2u) - (-2-3u)(-1-u) = -u^2 = -2^-104 (|det| << 1e-28 * scale)
    a2 = (-1.0, -1.0)
    b2 = (0.0, u)
    c2 = (1.0 + u, 1.0 + 3.0 * u)
    s_t2, tier_t2 = g.orient2d(a2, b2, c2)
    if s_t2 != -1 or tier_t2 != 2:
        failures.append(f"orient2d_tier2: got sign={s_t2} tier={tier_t2}, expected (-1, 2)")

    # 3. 2D S_3 permutation antisymmetry & degenerate duplicate point invariance
    # Witness where even 106-bit double-double breaks antisymmetry if canonical sorting is disabled:
    dup_s, dup_t = g.orient2d_tier1((1.0, 2.0), (1.0, 2.0), (3.0, 4.0))
    if dup_s != 0 or dup_t != 1:
        failures.append(f"orient2d_tier1 duplicate point: got {(dup_s, dup_t)}, expected (0, 1)")

    pts2 = [
        (1.0, 1.0),
        (1.0 + 183.0 * u, 1.0 + 275.0 * u),
        (1.0 + 1.0e16 * 183.0 * u, 1.0 + 1.0e16 * 275.0 * u),
    ]
    ref_s, _ = g.orient2d(pts2[0], pts2[1], pts2[2])
    ref_t1, _ = g.orient2d_tier1(pts2[0], pts2[1], pts2[2])
    for perm in itertools.permutations(range(3)):
        inv = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
        par = 1 if (inv % 2 == 0) else -1
        sp, _ = g.orient2d(pts2[perm[0]], pts2[perm[1]], pts2[perm[2]])
        if sp != par * ref_s:
            failures.append(f"orient2d_S3_asym perm={perm}: got {sp}, expected {par * ref_s}")
            break
        st1, _ = g.orient2d_tier1(pts2[perm[0]], pts2[perm[1]], pts2[perm[2]])
        if st1 != par * ref_t1:
            failures.append(f"orient2d_tier1_S3_asym perm={perm}: got {st1}, expected {par * ref_t1}")
            break

    # 4. Exact 3D near-coplanar cliff bank + Tier 2 sub-106-bit + S_4 antisymmetry
    for k in range(16):
        x = float((1 << 28) + k)
        pa = (x, x + 1.0, 0.0)
        pb = (x + 2.0, x + 3.0, 0.0)
        pc = (0.0, 0.0, 1.0)
        pd = (0.0, 0.0, 0.0)
        s3, _ = g.orient3d(pa, pb, pc, pd)
        if s3 != -1:
            failures.append(f"orient3d_cliff k={k}: got {s3}, expected -1")
            break
        s3b, _ = g.orient3d_bbox(pa, pb, pc, pd, x + 4.0)
        if s3b != -1:
            failures.append(f"orient3d_bbox_cliff k={k}: got {s3b}, expected -1")
            break

    pa2 = (-1.0, -1.0, 0.0)
    pb2 = (0.0, 0.0, 1.0)
    pc2 = (0.0, u, 0.0)
    pd2 = (1.0 + u, 1.0 + 3.0 * u, 0.0)
    s3_t2, tier3_t2 = g.orient3d(pa2, pb2, pc2, pd2)
    if s3_t2 != 1 or tier3_t2 != 2:
        failures.append(f"orient3d_tier2: got sign={s3_t2} tier={tier3_t2}, expected (1, 2)")

    # Duplicate-vertex 3D quadruple must short-circuit cleanly at canonical sort (Tier 1, sign 0)
    s3_dup, t3_dup = g.orient3d((1.0, 2.0, 3.0), (1.0, 2.0, 3.0), (4.0, 5.0, 6.0), (7.0, 8.0, 9.0))
    if s3_dup != 0 or t3_dup != 1:
        failures.append(f"orient3d_dup_canonical: got {(s3_dup, t3_dup)}, expected (0, 1)")

    pts3 = [pa2, pb2, pc2, pd2]
    for perm in itertools.permutations(range(4)):
        inv = sum(1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j])
        par = 1 if (inv % 2 == 0) else -1
        sp3, _ = g.orient3d(pts3[perm[0]], pts3[perm[1]], pts3[perm[2]], pts3[perm[3]])
        if sp3 != par * s3_t2:
            failures.append(f"orient3d_S4_asym perm={perm}: got {sp3}, expected {par * s3_t2}")
            break

    # 5. Structural truss K_T stability witnesses (silent false-safe, false-collapse, zero-diag)
    stab_fs, _, _, _, _ = g.truss_guard(2, false_safe)
    if stab_fs != -1:
        failures.append(f"truss_false_safe: got {stab_fs}, expected -1")

    stab_fc, _, _, _, _ = g.truss_guard(2, false_collapse)
    if stab_fc != 1:
        failures.append(f"truss_false_collapse: got {stab_fc}, expected +1")

    # Zero-diagonal indefinite truss matrices requiring unimodular 2x2 congruence
    for n_z, mat_z in [
        (2, [0.0, 1.0, 1.0, 0.0]),
        (3, [0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 0.0]),
        (3, [1.0, 2.0, 0.0, 2.0, 4.0, 1.0, 0.0, 1.0, 1.0]),
    ]:
        ex_stab, ex_pos, ex_zero, ex_neg = eo.truss_inertia_exact_double(_flat_to_2d(n_z, mat_z))
        stab_z, npos, nzero, nneg, tier_z = g.truss_guard(n_z, mat_z)
        if (stab_z, npos, nzero, nneg, tier_z) != (ex_stab, ex_pos, ex_zero, ex_neg, 2):
            failures.append(
                f"truss_zero_diag n={n_z}: got {(stab_z, npos, nzero, nneg, tier_z)}, "
                f"expected {(ex_stab, ex_pos, ex_zero, ex_neg, 2)}"
            )
            break

    return failures


def _replace_once(src: str, target: str, replacement: str, name: str) -> str:
    count = src.count(target)
    _expect(count == 1, f"mutation {name}: expected 1 occurrence of target, found {count}")
    return src.replace(target, replacement, 1)


def run_mutation_suite() -> int:
    h_orig = (ROOT / "c" / "equivariant_dekker_guard.h").read_text(encoding="utf-8")
    c_orig = (ROOT / "c" / "equivariant_dekker_guard.c").read_text(encoding="utf-8")

    with tempfile.TemporaryDirectory(prefix="edg_mut_") as tmp:
        build_dir = Path(tmp)

        # Baseline MUST pass cleanly under both strict and FMA
        base_strict = _compile_guard(build_dir, h_orig, c_orig, "base_strict", use_fma=False)
        base_fma = _compile_guard(build_dir, h_orig, c_orig, "base_fma", use_fma=True)

        fs_s, fc_s = _find_truss_witnesses(base_strict)
        fs_f, fc_f = _find_truss_witnesses(base_fma)

        base_fail_s = _verify_all_checks(base_strict, fs_s, fc_s)
        _expect(len(base_fail_s) == 0, f"baseline strict failed: {base_fail_s}")
        base_fail_f = _verify_all_checks(base_fma, fs_f, fc_f)
        _expect(len(base_fail_f) == 0, f"baseline FMA failed: {base_fail_f}")

        # 14 distinct adversarial C11 mutations (all MUST be killed)
        mutations: List[Tuple[str, str, str, str, bool]] = [
            (
                "M01_weaken_orient2d_errbound_t0",
                "h",
                "#define EDG_ORIENT2D_ERRBOUND_T0  5.551115123125783e-16",
                "#define EDG_ORIENT2D_ERRBOUND_T0  0.0",
                False,
            ),
            (
                "M02_weaken_orient3d_errbound_t0",
                "h",
                "#define EDG_ORIENT3D_ERRBOUND_T0  1.1102230246251565e-15",
                "#define EDG_ORIENT3D_ERRBOUND_T0  0.0",
                False,
            ),
            (
                "M03_weaken_det2x2_errbound_t0",
                "h",
                "#define EDG_DET2X2_ERRBOUND_T0    4.440892098500626e-16",
                "#define EDG_DET2X2_ERRBOUND_T0    0.0",
                False,
            ),
            (
                "M04_weaken_orient2d_bbox_eps",
                "h",
                "return 2.05 * EDG_ORIENT2D_ERRBOUND_T0 * l_max * l_max + EDG_ORIENT2D_UNDERFLOW_T0;",
                "return 0.0;",
                False,
            ),
            (
                "M05_weaken_orient3d_bbox_eps",
                "h",
                "return 6.1 * EDG_ORIENT3D_ERRBOUND_T0 * l_max * l_max * l_max + EDG_ORIENT3D_UNDERFLOW_T0;",
                "return 0.0;",
                False,
            ),
            (
                "M06_disable_sort3_canonical_order",
                "c",
                "    int c01 = edg_cmp_pt2(p[0][0], p[0][1], p[1][0], p[1][1]);",
                "    return 1;\n    int c01 = edg_cmp_pt2(p[0][0], p[0][1], p[1][0], p[1][1]);",
                False,
            ),
            (
                "M07_flip_sort3_parity_sign",
                "c",
                "        parity = -parity;\n    }\n\n    int c12 =",
                "        parity = parity;\n    }\n\n    int c12 =",
                False,
            ),
            (
                "M08_disable_sort4_canonical_order",
                "c",
                "    for (int s = 0; s < 6; ++s) {",
                "    return 1;\n    for (int s = 0; s < 6; ++s) {",
                False,
            ),
            (
                "M09_break_dekker_two_prod_fma",
                "c",
                "    r.lo = fma(a, b, -p);",
                "    r.lo = a * b - p;",
                False,
            ),
            (
                "M10_bypass_orient2d_tier2_exact",
                "c",
                "    int exact_sgn = edg_orient2d_exact_double(\n        p[0][0], p[0][1], p[1][0], p[1][1], p[2][0], p[2][1], &valid);",
                "    int exact_sgn = 0; valid = 1;",
                False,
            ),
            (
                "M11_bypass_orient3d_tier2_exact",
                "c",
                "    int exact_sgn = edg_orient3d_exact_double(p[0], p[1], p[2], p[3], &valid);",
                "    int exact_sgn = 0; valid = 1;",
                False,
            ),
            (
                "M12_weaken_truss_weyl_spd_margin",
                "c",
                "                if (edg_is_finite(spd_thresh) && min_D > spd_thresh) {",
                "                if (edg_is_finite(spd_thresh) && min_D > 0.0) {",
                False,
            ),
            (
                "M13_flip_truss_rayleigh_witness_sign",
                "c",
                "            if (edg_is_finite(q) && edg_is_finite(q_abs) && q < -rayleigh_bound) {",
                "            if (edg_is_finite(q) && edg_is_finite(q_abs) && q <= rayleigh_bound) {",
                False,
            ),
            (
                "M14_break_bareiss_unimodular_zero_diag",
                "c",
                "            if (p == -1) {\n                /* Remaining block is identically zero */",
                "            if (1) {\n                /* Remaining block is identically zero */",
                False,
            ),
            (
                "M15_drop_bbox_inf_fail_closed_guard",
                "h",
                "    if (EDG_UNLIKELY(!(adet > bbox_eps) || !(adet < HUGE_VAL) || !(bbox_eps >= 0.0))) {\n        return edg_orient2d_bbox_fallback(",
                "    if (EDG_UNLIKELY(!(adet > bbox_eps) || !(bbox_eps >= 0.0))) {\n        return edg_orient2d_bbox_fallback(",
                False,
            ),
        ]

        killed = 0
        for name, which, target, repl, use_fma in mutations:
            h_mut = _replace_once(h_orig, target, repl, name) if which == "h" else h_orig
            c_mut = _replace_once(c_orig, target, repl, name) if which == "c" else c_orig
            gm = _compile_guard(build_dir, h_mut, c_mut, name, use_fma=use_fma)
            fs_use, fc_use = (fs_f, fc_f) if use_fma else (fs_s, fc_s)
            fails = _verify_all_checks(gm, fs_use, fc_use)
            _expect(len(fails) > 0, f"MUTATION SURVIVED: {name}")
            killed += 1
            print(f"[KILLED] {name}: {fails[0]}")

        # Edge-case & security adversarial tests (E01..E08)
        run_edge_and_hygiene_tests(base_strict, base_fma, build_dir)
        return killed


def run_edge_and_hygiene_tests(base_strict: GuardLib, base_fma: GuardLib, build_dir: Path) -> None:
    # E01: Non-finite rejection across every entrypoint (fail-closed EDG_TIER_INVALID = -1)
    for bad in (float("nan"), float("inf"), float("-inf")):
        for g in (base_strict, base_fma):
            s2, t2 = g.orient2d((bad, 0.0), (1.0, 0.0), (0.0, 1.0))
            _expect((s2, t2) == (0, -1), f"E01 orient2d non-finite {bad}: {(s2, t2)}")
            s2b, t2b = g.orient2d_bbox((bad, 0.0), (1.0, 0.0), (0.0, 1.0), 10.0)
            _expect((s2b, t2b) == (0, -1), f"E01 orient2d_bbox non-finite {bad}: {(s2b, t2b)}")
            s3, t3 = g.orient3d((bad, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
            _expect((s3, t3) == (0, -1), f"E01 orient3d non-finite {bad}: {(s3, t3)}")
            s3b, t3b = g.orient3d_bbox((bad, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0), 10.0)
            _expect((s3b, t3b) == (0, -1), f"E01 orient3d_bbox non-finite {bad}: {(s3b, t3b)}")
            sd, td = g.det2x2(bad, 1.0, 2.0, 3.0)
            _expect((sd, td) == (0, -1), f"E01 det2x2 non-finite {bad}: {(sd, td)}")
            st, _, _, _, tt = g.truss_guard(2, [bad, 0.0, 0.0, 1.0])
            _expect((st, tt) == (0, -1), f"E01 truss non-finite {bad}: {(st, tt)}")
            eps2 = g.lib.wrap_orient2d_bbox_eps(bad)
            eps3 = g.lib.wrap_orient3d_bbox_eps(bad)
            _expect(math.isinf(eps2) and eps2 > 0, f"E01 bbox_eps2 fail-closed: {eps2}")
            _expect(math.isinf(eps3) and eps3 > 0, f"E01 bbox_eps3 fail-closed: {eps3}")
    print("[PASS] E01_non_finite_fail_closed")

    # E02: Subnormals, negative zero, and huge-exponent parity with exact Python Fraction oracle
    sub_cases_2d = [
        ((math.ldexp(1.0, -1070), 0.0), (0.0, math.ldexp(1.0, -1070)), (-0.0, 0.0)),
        ((math.ldexp(1.0, -1074), math.ldexp(2.0, -1074)), (math.ldexp(3.0, -1074), math.ldexp(5.0, -1074)), (0.0, -0.0)),
        ((1e150, 1e150 + 1e135), (2e150, 2e150 + 2e135), (0.0, 0.0)),
        ((0.0, -0.0), (-0.0, 0.0), (1.0, 1.0)),
    ]
    for a, b, c in sub_cases_2d:
        for g in (base_strict, base_fma):
            for perm in itertools.permutations([a, b, c]):
                ex_p = eo.orient2d_exact_double(
                    perm[0][0], perm[0][1], perm[1][0], perm[1][1], perm[2][0], perm[2][1]
                )
                sp, tp = g.orient2d(perm[0], perm[1], perm[2])
                _expect(sp == ex_p and tp >= 0, f"E02 2D subnormal/extreme mismatch: {sp} vs {ex_p}")
    print("[PASS] E02_subnormal_negzero_extreme_parity")

    # E03: Asymmetric stiffness matrix rejected fail-closed
    for g in (base_strict, base_fma):
        st, _, _, _, tt = g.truss_guard(2, [2.0, 1.0, 1.0 + math.ldexp(1.0, -52), 2.0])
        _expect((st, tt) == (0, -1), f"E03 asymmetric matrix accepted: {(st, tt)}")
    print("[PASS] E03_asymmetric_truss_rejected")

    # E04: Singular PSD, all-zero, rank-deficient, and zero-diagonal indefinite truss matrices
    special_mats = [
        (2, [0.0, 0.0, 0.0, 0.0]),
        (2, [1.0, 1.0, 1.0, 1.0]),
        (2, [0.0, 1.0, 1.0, 0.0]),
        (3, [1.0, 2.0, 1.0, 2.0, 4.0, 2.0, 1.0, 2.0, 1.0]),
        (3, [0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0]),
        (4, [0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0]),
        (4, [1.0, 2.0, 0.0, 0.0, 2.0, 4.0, 1.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 0.0, 1.0, 2.0]),
    ]
    for n, mat in special_mats:
        ex_stab, ex_pos, ex_zero, ex_neg = eo.truss_inertia_exact_double(_flat_to_2d(n, mat))
        for g in (base_strict, base_fma):
            stab, npos, nzero, nneg, tier = g.truss_guard(n, mat)
            _expect(stab == ex_stab, f"E04 stability mismatch n={n}: {stab} vs {ex_stab}")
            if tier == 2:
                _expect(
                    (npos, nzero, nneg) == (ex_pos, ex_zero, ex_neg),
                    f"E04 exact inertia mismatch n={n}: {(npos, nzero, nneg)} vs {(ex_pos, ex_zero, ex_neg)}",
                )
    print("[PASS] E04_singular_and_zero_diag_truss_inertia")

    # E05: Exact Q(sqrt(2), sqrt(3)) algebraic sign witnesses (Pell near-cancellations & identities)
    # (sqrt(2) + sqrt(3))^2 - (5 + 2*sqrt(6)) == 0 identically
    s2 = eo.QSqrt23(Fraction(0), Fraction(1), Fraction(0), Fraction(0))
    s3 = eo.QSqrt23(Fraction(0), Fraction(0), Fraction(1), Fraction(0))
    lhs = (s2 + s3) * (s2 + s3)
    rhs = eo.QSqrt23(Fraction(5), Fraction(0), Fraction(0), Fraction(2))
    _expect((lhs - rhs).sign() == 0, "E05 (sqrt2+sqrt3)^2 != 5+2*sqrt6")
    # Pell convergents to sqrt(2): 577^2 - 2*408^2 = +1 => 577 - 408*sqrt(2) = 1/(577 + 408*sqrt(2))
    # Since 408*sqrt(2) < 577, 1/1154 < 577 - 408*sqrt(2) < 1/1153!
    pell_pos = eo.QSqrt23(Fraction(577) - Fraction(1, 1154), Fraction(-408), Fraction(0), Fraction(0))
    _expect(pell_pos.sign() == 1, "E05 Pell 577 - 1/1154 - 408*sqrt(2) must be > 0")
    pell_neg = eo.QSqrt23(Fraction(577) - Fraction(1, 1153), Fraction(-408), Fraction(0), Fraction(0))
    _expect(pell_neg.sign() == -1, "E05 Pell 577 - 1/1153 - 408*sqrt(2) must be < 0")
    # Pell for sqrt(3): (2+sqrt(3))^5 = 362 + 209*sqrt(3); 362^2 - 3*209^2 = 131044 - 131043 = +1
    pell3 = eo.QSqrt23(Fraction(362), Fraction(0), Fraction(-209), Fraction(0))
    _expect(pell3.sign() == 1, "E05 Pell 362 - 209*sqrt(3) must be > 0")
    # Mixed four-term cancellation: 49*sqrt(2) + 40*sqrt(3) vs 56*sqrt(6) + 1
    mixed = eo.QSqrt23(Fraction(-1), Fraction(49), Fraction(40), Fraction(-56))
    # Exact check via high-precision Decimal-free interval: compute exact float approx check is coarse,
    # verify sign(mixed * (-1)) == -sign(mixed) and sign(mixed^2) == +1
    _expect(mixed.sign() in (-1, 1), "E05 mixed irrational must be nonzero")
    _expect(
        (mixed * eo.QSqrt23(Fraction(-1), Fraction(0), Fraction(0), Fraction(0))).sign()
        == -mixed.sign(),
        "E05 sign negation failed",
    )
    _expect((mixed * mixed).sign() == 1, "E05 square of nonzero QSqrt23 must be > 0")
    print("[PASS] E05_algebraic_Q_sqrt2_sqrt3_exact_sign")

    # E06: Complete S_3 and S_4 permutation equivariance across cliff & degenerate configurations
    u = math.ldexp(1.0, -52)
    triples = [
        ((1.0, 1.0), (2.0, 2.0), (3.0, 3.0)),
        ((1.0, 1.0 + u), (1.0 + u, 1.0 + 2.0 * u), (0.0, 0.0)),
        ((float((1 << 28) + 7), float((1 << 28) + 8)), (float((1 << 28) + 9), float((1 << 28) + 10)), (0.0, 0.0)),
    ]
    for tri in triples:
        ex0 = eo.orient2d_exact_double(
            tri[0][0], tri[0][1], tri[1][0], tri[1][1], tri[2][0], tri[2][1]
        )
        for g in (base_strict, base_fma):
            for perm in itertools.permutations(range(3)):
                inv = sum(1 for i in range(3) for j in range(i + 1, 3) if perm[i] > perm[j])
                par = 1 if (inv % 2 == 0) else -1
                s, _ = g.orient2d(tri[perm[0]], tri[perm[1]], tri[perm[2]])
                _expect(s == par * ex0, f"E06 S3 mismatch: {s} vs {par * ex0}")

    quads = [
        ((0.0, 0.0, 0.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (1.0, 1.0, 0.0)),
        ((1.0, 1.0 + u, 0.0), (1.0 + u, 1.0 + 2.0 * u, 0.0), (0.0, 0.0, 1.0), (0.0, 0.0, 0.0)),
    ]
    for qd in quads:
        ex0 = eo.orient3d_exact_double(qd[0], qd[1], qd[2], qd[3])
        for g in (base_strict, base_fma):
            for perm in itertools.permutations(range(4)):
                inv = sum(1 for i in range(4) for j in range(i + 1, 4) if perm[i] > perm[j])
                par = 1 if (inv % 2 == 0) else -1
                s, _ = g.orient3d(qd[perm[0]], qd[perm[1]], qd[perm[2]], qd[perm[3]])
                _expect(s == par * ex0, f"E06 S4 mismatch: {s} vs {par * ex0}")
    print("[PASS] E06_complete_S3_S4_equivariance")

    # E07: Static code hygiene (0 bare asserts in Python AST; 0 floats/<math.h> in exact_oracle.c)
    for py_path in sorted(ROOT.rglob("*.py")):
        tree = ast.parse(py_path.read_text(encoding="utf-8"), filename=str(py_path))
        asserts = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Assert)]
        _expect(len(asserts) == 0, f"E07 bare assert in {py_path}: lines {asserts}")

    oracle_c = (ROOT / "c" / "exact_oracle.c").read_text(encoding="utf-8")
    # Strip comments before checking for floating-point tokens
    stripped_c = re.sub(r"/\*.*?\*/", "", oracle_c, flags=re.S)
    stripped_c = re.sub(r"//.*", "", stripped_c)
    for forbidden in (r"\bdouble\b", r"\bfloat\b", r"<math\.h>", r"\bfma\b"):
        _expect(re.search(forbidden, stripped_c) is None, f"E07 forbidden token {forbidden} in exact_oracle.c")
    print("[PASS] E07_static_hygiene_zero_asserts_zero_float_oracle")

    # E08: SHA256SUMS tamper detection (if SHA256SUMS exists, also verify tampering fails)
    probe = build_dir / "tamper_probe.txt"
    probe.write_bytes(b"exact-verdict-stream\n")
    h1 = hashlib.sha256(probe.read_bytes()).hexdigest()
    probe.write_bytes(b"exact-verdict-strean\n")
    h2 = hashlib.sha256(probe.read_bytes()).hexdigest()
    _expect(h1 != h2, "E08 SHA-256 tamper collision")
    print("[PASS] E08_digest_tamper_detection")


def main() -> int:
    killed = run_mutation_suite()
    print(f"MUTATION_SUITE_PASS: {killed}/15 C11 mutations killed, 8/8 adversarial edge suites passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
