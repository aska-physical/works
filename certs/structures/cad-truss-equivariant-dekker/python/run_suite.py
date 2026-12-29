"""Preregistered N=4,000 CAD/CAM & Structural Truss Wilkinson-Tube Verification Suite.

Domains:
  1. Architectural blueprint / CNC 2D polygon offset & winding-number takeoff
     (orient2d: 1,200 near-collinear + 300 matched well-conditioned controls = 1,500)
     across exact integer / Pythagorean roof-pitch rotations, Q(sqrt(2)) 45-deg
     rotations, and Q(sqrt(3))/Q(sqrt(2),sqrt(3)) 30/15-deg rotations.
  2. 3D CNC toolpath gouge & STL mesh miter-joint coplanarity
     (orient3d: 1,200 near-coplanar + 300 matched controls = 1,500).
  3. Structural truss & shallow-arch snap-through buckling (K_T tangent-stiffness
     inertia: 800 near-critical + 200 matched controls = 1,000) across 2D/3D
     von Mises shallow arches (2x2, 3x3) and Pratt/Howe pitched roof trusses
     (4x4, 6x6) with exact binary64-representable rational stiffness entries.

Verifies 5-way byte-identical parity between:
  - Isolated pure-Python exact oracle (fractions.Fraction / int),
  - Independent zero-float C11 exact oracle (-O2 and ASan/UBSan),
  - C11 Equivariant Dekker Guard (-O3 -ffp-contract=off and -O3 -mfma -ffp-contract=fast).

Zero bare `assert` statements; all invariant failures raise explicit RuntimeError/ValueError.
"""

from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import sys
from typing import Dict, List, Sequence, Tuple

THIS_DIR = Path(__file__).resolve().parent
if str(THIS_DIR) not in sys.path:
    sys.path.insert(0, str(THIS_DIR))

from exact_oracle import (  # noqa: E402
    QSqrt23,
    clip_polygon_halfplane_exact,
    clip_polygon_halfplane_with_oracle,
    double_to_hex,
    exact_fisher_greater_p,
    exact_mcnemar_one_sided_p,
    holm_bonferroni,
    orient2d_exact_double,
    orient2d_exact_qsqrt23,
    orient3d_exact_double,
    polygon_has_self_intersection_exact,
    polygon_signed_area_exact,
    truss_inertia_exact_double,
    truss_inertia_exact_q,
    winding_number_with_oracle,
)


def _check(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(msg)


def _exact_double_check(val: Fraction) -> float:
    f = float(val)
    if not math.isfinite(f) or Fraction(f) != val:
        raise ValueError(f"Fraction {val} is not exactly representable as IEEE-754 binary64")
    return f


def _ulp(x: float) -> float:
    ax = abs(x)
    if ax == 0.0:
        return math.ldexp(1.0, -52)
    return math.ulp(ax)


# ---------------------------------------------------------------------------
# Domain 1: Architectural Blueprint / CNC 2D orient2d + Takeoff (1,500 cases)
# ---------------------------------------------------------------------------

PYTH_2D: Tuple[Tuple[int, int, int, int, int], ...] = (
    # (p, q, r, p', q') with p^2 + q^2 = r^2 and p*q' - q*p' = 1 (exact Bezout neighbor)
    (3, 4, 5, 2, 3),
    (5, 12, 13, 2, 5),
    (8, 15, 17, 1, 2),
    (7, 24, 25, 2, 7),
    (20, 21, 29, 1, 1),
    (9, 40, 41, 2, 9),
)


def _make_domain1_instances() -> List[Dict]:
    rng = random.Random(2026121401)
    instances: List[Dict] = []

    # 1A: Exact Integer / Pythagorean roof-pitch rotations (400 cliff + 100 ctrl)
    for is_ctrl, count in ((False, 400), (True, 100)):
        for idx in range(count):
            p, q, r, pp, qp = PYTH_2D[(idx + (3 if is_ctrl else 0)) % len(PYTH_2D)]
            # Realistic State-Plane / mm site survey origin (~1e5..4e6 mm)
            # Keep c strictly inside the interior of segment (a, b) (t in (0.15, 0.85))
            # so downstream architectural bay polygons are strictly simple.
            base_x = float(rng.randint(100_000, 4_000_000))
            base_y = float(rng.randint(100_000, 4_000_000))
            scale = rng.randint(1 << 22, 1 << 25)
            ux = float(scale * p + (2 * rng.randint(1, 500) + 1))
            uy = float(scale * q + (2 * rng.randint(1, 500) + 1))
            ax, ay = base_x, base_y
            bx, by = base_x + ux, base_y + uy
            k_num = rng.randint(3, 13)
            t = k_num / 16.0
            if not is_ctrl:
                if idx % 2 == 0:
                    # Exact integer Bezout cliff along Pythagorean roof pitch (p, q):
                    # u = M*(p, q) + r_b*(p', q'), v = m*(p, q) + s_b*(p', q')
                    # => det(u, v) = (M*s_b - m*r_b)*(p*q' - q*p') = M*s_b - m*r_b = delta!
                    s_b, r_b = rng.choice([(3, 7), (4, 9), (5, 11), (5, 13), (7, 13), (7, 17)])
                    inv_s = pow(s_b, -1, r_b)
                    delta = rng.choice([-24, -16, -8, -4, -2, -1, 0, 1, 2, 4, 8, 16, 24])
                    k_mult = rng.randint(1 << 21, 1 << 24)
                    if delta == 0:
                        M_int = k_mult * r_b
                        m_int = k_mult * s_b
                    else:
                        M_rem = (delta * inv_s) % r_b
                        M_int = k_mult * r_b + M_rem
                        m_int = (M_int * s_b - delta) // r_b
                    ux_i = M_int * p + r_b * pp
                    uy_i = M_int * q + r_b * qp
                    vx_i = m_int * p + s_b * pp
                    vy_i = m_int * q + s_b * qp
                    ax = float(rng.randint(0, 1024))
                    ay = float(rng.randint(0, 1024))
                    bx = ax + float(ux_i)
                    by = ay + float(uy_i)
                    cx = ax + float(vx_i)
                    cy = ay + float(vy_i)
                else:
                    cx0 = ax + t * ux
                    cy0 = ay + t * uy
                    ulp_step = rng.choice([-4, -2, -1, 0, 1, 2, 4])
                    cx = cx0
                    cy = cy0 + ulp_step * _ulp(cy0)
            else:
                offset_mm = float(rng.randint(5_000, 50_000)) * rng.choice([-1.0, 1.0])
                cx = ax + t * ux - offset_mm * (q / float(r))
                cy = ay + t * uy + offset_mm * (p / float(r))

            instances.append({
                "id": f"D1A_{'ctrl' if is_ctrl else 'cliff'}_{idx:04d}",
                "subfamily": "pythagorean_Z",
                "is_control": is_ctrl,
                "a": (ax, ay),
                "b": (bx, by),
                "c": (cx, cy),
                "alg_exact_sign": orient2d_exact_double(ax, ay, bx, by, cx, cy),
                "has_algebraic_drift_test": False,
            })

    # 1B: Q(sqrt(2)) 45-degree CAD rotations (400 cliff + 100 ctrl)
    inv_s2 = QSqrt23(0, Fraction(1, 2), 0, 0)  # sqrt(2)/2
    for is_ctrl, count in ((False, 400), (True, 100)):
        for idx in range(count):
            x0 = rng.randint(10_000, 500_000)
            y0 = rng.randint(10_000, 500_000)
            L = rng.randint(50_000, 2_000_000)
            t_num = rng.randint(3, 13)
            # Unrotated points: A=(x0,y0), B=(x0+L, y0), C=(x0 + (t_num/16)*L, y0 + dy)
            if not is_ctrl:
                # Exact collinear (dy=0) on half, tiny exact perturbation on half
                dy_q = Fraction(0) if (idx % 2 == 0) else Fraction(rng.choice([-1, 1]), 1 << rng.randint(28, 36))
            else:
                dy_q = Fraction(rng.randint(2_000, 30_000) * rng.choice([-1, 1]))

            pts_unrot = [
                (Fraction(x0), Fraction(y0)),
                (Fraction(x0 + L), Fraction(y0)),
                (Fraction(x0) + Fraction(t_num, 16) * Fraction(L), Fraction(y0) + dy_q),
            ]
            # Exact 45-deg rotation in Q(sqrt(2)): (x', y') = (x-y, x+y) * sqrt(2)/2
            pts_alg: List[Tuple[QSqrt23, QSqrt23]] = []
            for px, py in pts_unrot:
                rx = QSqrt23(px - py) * inv_s2
                ry = QSqrt23(px + py) * inv_s2
                pts_alg.append((rx, ry))

            alg_sgn = orient2d_exact_qsqrt23(pts_alg[0], pts_alg[1], pts_alg[2])
            a_f = (pts_alg[0][0].to_float(), pts_alg[0][1].to_float())
            b_f = (pts_alg[1][0].to_float(), pts_alg[1][1].to_float())
            c_f = (pts_alg[2][0].to_float(), pts_alg[2][1].to_float())
            if not is_ctrl and (idx % 4 == 1):
                # Nudge ingested float by 1..3 ULPs to hit near-zero dyadic cliff
                step = rng.choice([-2, -1, 1, 2])
                c_f = (c_f[0], c_f[1] + step * _ulp(c_f[1]))

            instances.append({
                "id": f"D1B_{'ctrl' if is_ctrl else 'cliff'}_{idx:04d}",
                "subfamily": "Q_sqrt2_45deg",
                "is_control": is_ctrl,
                "a": a_f,
                "b": b_f,
                "c": c_f,
                "alg_exact_sign": alg_sgn,
                "has_algebraic_drift_test": True,
            })

    # 1C: Q(sqrt(3)) 30-deg & Q(sqrt(2),sqrt(3)) 15-deg CAD rotations (400 cliff + 100 ctrl)
    cos30 = QSqrt23(0, 0, Fraction(1, 2), 0)
    sin30 = QSqrt23(Fraction(1, 2), 0, 0, 0)
    cos15 = QSqrt23(0, Fraction(1, 4), 0, Fraction(1, 4))   # (sqrt(6) + sqrt(2))/4
    sin15 = QSqrt23(0, Fraction(-1, 4), 0, Fraction(1, 4))  # (sqrt(6) - sqrt(2))/4

    for is_ctrl, count in ((False, 400), (True, 100)):
        for idx in range(count):
            use_15 = (idx % 2 == 1)
            cs = cos15 if use_15 else cos30
            sn = sin15 if use_15 else sin30
            x0 = rng.randint(10_000, 500_000)
            y0 = rng.randint(10_000, 500_000)
            L = rng.randint(50_000, 2_000_000)
            t_num = rng.randint(3, 13)
            if not is_ctrl:
                dy_q = Fraction(0) if (idx % 2 == 0) else Fraction(rng.choice([-1, 1]), 1 << rng.randint(28, 36))
            else:
                dy_q = Fraction(rng.randint(2_000, 30_000) * rng.choice([-1, 1]))

            pts_unrot = [
                (Fraction(x0), Fraction(y0)),
                (Fraction(x0 + L), Fraction(y0)),
                (Fraction(x0) + Fraction(t_num, 16) * Fraction(L), Fraction(y0) + dy_q),
            ]
            pts_alg = []
            for px, py in pts_unrot:
                qpx, qpy = QSqrt23(px), QSqrt23(py)
                rx = qpx * cs - qpy * sn
                ry = qpx * sn + qpy * cs
                pts_alg.append((rx, ry))

            alg_sgn = orient2d_exact_qsqrt23(pts_alg[0], pts_alg[1], pts_alg[2])
            a_f = (pts_alg[0][0].to_float(), pts_alg[0][1].to_float())
            b_f = (pts_alg[1][0].to_float(), pts_alg[1][1].to_float())
            c_f = (pts_alg[2][0].to_float(), pts_alg[2][1].to_float())
            if not is_ctrl and (idx % 4 == 1):
                step = rng.choice([-2, -1, 1, 2])
                c_f = (c_f[0], c_f[1] + step * _ulp(c_f[1]))

            instances.append({
                "id": f"D1C_{'ctrl' if is_ctrl else 'cliff'}_{idx:04d}",
                "subfamily": "Q_sqrt23_15_30deg",
                "is_control": is_ctrl,
                "a": a_f,
                "b": b_f,
                "c": c_f,
                "alg_exact_sign": alg_sgn,
                "has_algebraic_drift_test": True,
            })

    return instances


def _evaluate_domain1_takeoff(
    a: Tuple[float, float],
    b: Tuple[float, float],
    c: Tuple[float, float],
    exact_abc: int,
    raw_abc: int,
    raw_acb: int,
    guard_abc: int,
    guard_acb: int,
) -> Dict:
    """Evaluate downstream CAD blueprint takeoff failures on a strictly simple architectural bay.

    Four exact-geometry physical takeoff checks (all zero-defect on exact & guard):
      1. Strictly simple setback-clip bay P = [v0, v1, v2, c, v4] clipped by (a, b):
         verifies 0 self-intersections for exact/guard and counts combinatorial clip
         topology corruption (`clip_topo_err`) when raw orient2d flips.
      2. Ear-clipping triangulation fold check on strictly simple quad [a, c, b, d]:
         when raw orient2d flips reflex vs convex at c, slicing diagonal (a, b) emits
         an inverted-normal overlapping triangle (`ear_fold_err`).
      3. Architectural ring-winding / courtyard cutout net floor-area takeoff
         (extreme-vertex winding rule: gross 4*A_bay floor plate with a 1*A_bay bay
         whose CCW exterior vs CW cutout sign is determined by orient2d(a, b, c)):
         a sign flip misclassifies a cutout as an addition (or vice versa), yielding
         catastrophic quoted takeoff area error |A_fp64 - A_exact| / A_exact (40%-66.7%).
      4. Shared-wall two-room winding number & partition conservation across wall
         (a -> b) vs (b -> a): counts wrong room assignment (`winding_err`) and
         double-counted / dropped queries (`partition_defect`) from antisymmetry breaks.
    """
    ax, ay = a
    bx, by = b
    vx, vy = bx - ax, by - ay
    nx, ny = -vy, vx
    v0 = (ax - 0.75 * nx, ay - 0.75 * ny)
    v1 = (bx - 0.75 * nx, by - 0.75 * ny)
    v2 = (bx + 0.75 * nx, by + 0.75 * ny)
    v3 = c
    v4 = (ax + 0.75 * nx, ay + 0.75 * ny)
    poly_f = [v0, v1, v2, v3, v4]
    poly_q = [(Fraction(p[0]), Fraction(p[1])) for p in poly_f]
    la_q = (Fraction(ax), Fraction(ay))
    lb_q = (Fraction(bx), Fraction(by))

    def make_clip_oracle(c_sign: int):
        def _fn(x1: float, y1: float, x2: float, y2: float, px: float, py: float) -> int:
            if px == c[0] and py == c[1]:
                return c_sign
            return orient2d_exact_double(x1, y1, x2, y2, px, py)
        return _fn

    exact_poly = clip_polygon_halfplane_exact(poly_q, la_q, lb_q)
    raw_poly = clip_polygon_halfplane_with_oracle(poly_f, a, b, make_clip_oracle(raw_abc))
    guard_poly = clip_polygon_halfplane_with_oracle(poly_f, a, b, make_clip_oracle(guard_abc))

    raw_self_int = polygon_has_self_intersection_exact(raw_poly)
    guard_self_int = polygon_has_self_intersection_exact(guard_poly)
    exact_self_int = polygon_has_self_intersection_exact(exact_poly)
    _check(not exact_self_int, "Internal error: exact clipped architectural bay self-intersected!")

    raw_clip_topo_err = (raw_abc >= 0) != (exact_abc >= 0)
    guard_clip_topo_err = (guard_abc >= 0) != (exact_abc >= 0)

    raw_ear_fold_err = (exact_abc != 0) and (raw_abc != exact_abc)
    guard_ear_fold_err = (exact_abc != 0) and (guard_abc != exact_abc)

    d_q = (
        (Fraction(ax) + Fraction(bx)) / 2 + Fraction(3, 4) * Fraction(nx),
        (Fraction(ay) + Fraction(by)) / 2 + Fraction(3, 4) * Fraction(ny),
    )
    bay_q = [la_q, (Fraction(c[0]), Fraction(c[1])), lb_q, d_q]
    a_bay = abs(polygon_signed_area_exact(bay_q))
    a_plate = 4 * a_bay

    def quoted_net_area(orient_sgn: int) -> Fraction:
        if orient_sgn > 0:
            return a_plate + a_bay
        if orient_sgn < 0:
            return a_plate - a_bay
        return a_plate

    a_exact_net = quoted_net_area(exact_abc)
    a_raw_net = quoted_net_area(raw_abc)
    a_guard_net = quoted_net_area(guard_abc)
    raw_rel_err = float(abs(a_raw_net - a_exact_net) / a_exact_net) if a_exact_net > 0 else 0.0
    guard_rel_err = float(abs(a_guard_net - a_exact_net) / a_exact_net) if a_exact_net > 0 else 0.0

    room_l_exact = 1 if exact_abc > 0 else 0
    room_r_exact = 1 if (-exact_abc) > 0 else 0
    room_l_raw = 1 if raw_abc > 0 else 0
    room_r_raw = 1 if raw_acb > 0 else 0
    room_l_guard = 1 if guard_abc > 0 else 0
    room_r_guard = 1 if guard_acb > 0 else 0

    raw_winding_err = (room_l_raw != room_l_exact) or (room_r_raw != room_r_exact)
    guard_winding_err = (room_l_guard != room_l_exact) or (room_r_guard != room_r_exact)
    raw_partition_defect = (exact_abc != 0) and ((room_l_raw + room_r_raw) != 1)
    guard_partition_defect = (exact_abc != 0) and ((room_l_guard + room_r_guard) != 1)

    return {
        "raw_rel_area_err": raw_rel_err,
        "guard_rel_area_err": guard_rel_err,
        "raw_self_int": raw_self_int,
        "guard_self_int": guard_self_int,
        "raw_ear_fold_err": raw_ear_fold_err,
        "guard_ear_fold_err": guard_ear_fold_err,
        "raw_clip_topo_err": raw_clip_topo_err,
        "guard_clip_topo_err": guard_clip_topo_err,
        "raw_winding_err": raw_winding_err,
        "guard_winding_err": guard_winding_err,
        "raw_partition_defect": raw_partition_defect,
        "guard_partition_defect": guard_partition_defect,
    }


# ---------------------------------------------------------------------------
# Domain 2: 3D CNC Toolpath Gouge / STL Miter-Joint orient3d (1,500 cases)
# ---------------------------------------------------------------------------

PYTH_3D: Tuple[Tuple[int, int, int, int], ...] = (
    (2, 3, 6, 7),
    (4, 4, 7, 9),
    (1, 4, 8, 9),
    (6, 6, 7, 11),
    (2, 6, 9, 11),
    (12, 15, 16, 25),
)


def _make_domain2_instances() -> List[Dict]:
    rng = random.Random(2026121402)
    instances: List[Dict] = []

    # 2A: STL Mesh Miter-Joint & Fillet Coplanarity (600 cliff + 150 ctrl)
    # 2B: 3D CNC Toolpath Clearance / Gouge Detection (600 cliff + 150 ctrl)
    for subfam in ("stl_miter_coplanar", "cnc_toolpath_gouge"):
        for is_ctrl, count in ((False, 600), (True, 150)):
            for idx in range(count):
                nx, ny, nz, nd = PYTH_3D[(idx + (2 if subfam == "cnc_toolpath_gouge" else 0)) % len(PYTH_3D)]
                # Choose two linearly independent tangent vectors orthogonal to normal (nx, ny, nz):
                # u = (ny, -nx, 0), v = (nx*nz, ny*nz, -(nx^2 + ny^2))
                ux, uy, uz = float(ny), float(-nx), 0.0
                vx, vy, vz = float(nx * nz), float(ny * nz), float(-(nx * nx + ny * ny))

                # Ensure outward orientation orient3d(a, b, c, a + normal) > 0:
                # Orient triangle (a, b, c) so normal points to positive side.
                scale = float(rng.randint(1000, 65000))
                bx0 = float(rng.randint(500, 25000))
                by0 = float(rng.randint(500, 25000))
                bz0 = float(rng.randint(100, 5000))

                # Add slight prime perturbation to tangent vectors for rich mantissas
                s1 = scale * (1.0 + (rng.randint(1, 97) / 1024.0))
                s2 = scale * (1.0 + (rng.randint(1, 97) / 1024.0))
                a = (bx0, by0, bz0)
                b = (bx0 + s1 * ux + 0.125, by0 + s1 * uy - 0.125, bz0 + s1 * uz + 0.25)
                c = (bx0 + s2 * vx - 0.25, by0 + s2 * vy + 0.125, bz0 + s2 * vz + 0.125)

                # Reference point in plane: d0 = a + alpha*(b - a) + beta*(c - a)
                alpha = rng.randint(3, 13) / 16.0
                beta = rng.randint(3, 13) / 16.0
                # Exact float plane point (has ~1 ULP rounding off the exact plane!)
                d0 = (
                    a[0] + alpha * (b[0] - a[0]) + beta * (c[0] - a[0]),
                    a[1] + alpha * (b[1] - a[1]) + beta * (c[1] - a[1]),
                    a[2] + alpha * (b[2] - a[2]) + beta * (c[2] - a[2]),
                )

                # Compute exact normal direction sign of (a, b, c) so +normal gives orient3d > 0
                probe = (d0[0] + 1000.0 * nx, d0[1] + 1000.0 * ny, d0[2] + 1000.0 * nz)
                if orient3d_exact_double(a, b, c, probe) < 0:
                    b, c = c, b

                if not is_ctrl:
                    # Near-coplanar cliff: perturb d0 along normal/z by tiny ULP steps
                    # For CNC gouge, target balanced mix of true micro-gouges (<0) and
                    # tight safe clearances (>0).
                    step = rng.choice([-4, -3, -2, -1, 0, 1, 2, 3, 4])
                    if subfam == "cnc_toolpath_gouge":
                        want_gouge = (idx % 2 == 0)
                        mag = rng.choice([1, 2, 3, 4])
                        sgn_dir = -1 if want_gouge else 1
                        # Nudge along dominant normal axis
                        d = (d0[0], d0[1], d0[2] + sgn_dir * mag * _ulp(d0[2]))
                        # If exact sign didn't match target due to d0's initial rounding,
                        # step minimally until exact sign matches target (within +-8 ULPs)
                        cur_sgn = orient3d_exact_double(a, b, c, d)
                        if (want_gouge and cur_sgn >= 0) or (not want_gouge and cur_sgn <= 0):
                            for k in range(1, 16):
                                cand = (d0[0], d0[1], d0[2] + sgn_dir * k * _ulp(d0[2]))
                                cs = orient3d_exact_double(a, b, c, cand)
                                if (want_gouge and cs < 0) or (not want_gouge and cs > 0):
                                    d = cand
                                    break
                    else:
                        d = (
                            d0[0] + step * _ulp(d0[0]),
                            d0[1] - step * _ulp(d0[1]),
                            d0[2] + rng.choice([-2, -1, 0, 1, 2]) * _ulp(d0[2]),
                        )
                else:
                    # Matched well-conditioned control: 20 mm to 500 mm clearance/penetration
                    dist = float(rng.randint(20, 500)) * (1.0 if idx % 2 == 0 else -1.0)
                    d = (
                        d0[0] + dist * (nx / float(nd)),
                        d0[1] + dist * (ny / float(nd)),
                        d0[2] + dist * (nz / float(nd)),
                    )

                instances.append({
                    "id": f"D2_{subfam[:3]}_{'ctrl' if is_ctrl else 'cliff'}_{idx:04d}",
                    "subfamily": subfam,
                    "is_control": is_ctrl,
                    "a": a,
                    "b": b,
                    "c": c,
                    "d": d,
                })

    return instances


# ---------------------------------------------------------------------------
# Domain 3: Structural Truss & Shallow-Arch K_T Buckling Inertia (1,000 cases)
# ---------------------------------------------------------------------------

def _assemble_truss_km_kg(
    n_dof: int,
    bars: Sequence[Tuple[Sequence[int], Sequence[int], int, int, int]],
) -> Tuple[List[List[int]], List[List[int]]]:
    """Assemble exact integer-scaled K_M and K_G for a pin-jointed truss.

    Each bar tuple: (dof_indices_per_axis, vec_int, L_int, ea_int, n_axial_int)
      - dof_indices_per_axis: list of (dof_pos, dof_neg) pairs per spatial axis,
        where -1 denotes a pinned/fixed support DOF.
      - vec_int: exact Pythagorean bar direction vector v in Z^d with ||v||_2 = L_int.
      - ea_int: axial stiffness EA > 0 (integer).
      - n_axial_int: reference axial force N_0 (negative = compression, positive = tension).

    Exact tangent stiffness per bar:
      K_M^(e) = (EA / L^3) * (v v^T)
      K_G^(e) = (N_0 / L^3) * (L^2 I - v v^T)
    Multiplied through by positive common denominator S = lcm_e(L_e^3) so all entries
    of S*K_M and S*K_G are exact integers!
    """
    S = 1
    for _, _, L_int, _, _ in bars:
        L3 = L_int * L_int * L_int
        S = (S * L3) // math.gcd(S, L3)

    KM = [[0] * n_dof for _ in range(n_dof)]
    KG = [[0] * n_dof for _ in range(n_dof)]

    for dof_pairs, vec, L_int, ea_int, n_ax in bars:
        d = len(vec)
        L2 = L_int * L_int
        L3 = L2 * L_int
        scale = S // L3
        # Local d x d stiffness blocks on relative displacement (u_end - u_start)
        for a in range(d):
            for b in range(d):
                vv = vec[a] * vec[b]
                km_ab = scale * ea_int * vv
                kg_ab = scale * n_ax * ((L2 if a == b else 0) - vv)
                # Distribute to global DOFs (u_end - u_start)
                da_pos, da_neg = dof_pairs[a]
                db_pos, db_neg = dof_pairs[b]
                for da, sa in ((da_pos, 1), (da_neg, -1)):
                    if da < 0:
                        continue
                    for db, sb in ((db_pos, 1), (db_neg, -1)):
                        if db < 0:
                            continue
                        KM[da][db] += sa * sb * km_ab
                        KG[da][db] += sa * sb * kg_ab

    # Divide out global integer GCD of KM and KG to keep integer magnitudes compact
    g = 0
    for i in range(n_dof):
        for j in range(n_dof):
            g = math.gcd(g, abs(KM[i][j]))
            g = math.gcd(g, abs(KG[i][j]))
    if g > 1:
        for i in range(n_dof):
            for j in range(n_dof):
                KM[i][j] //= g
                KG[i][j] //= g
    return KM, KG


def _find_exact_lambda_crit(
    KM: Sequence[Sequence[int]],
    KG: Sequence[Sequence[int]],
    bits: int = 72,
) -> Fraction:
    """Exact zero-float rational bisection for smallest critical load lambda > 0."""
    n = len(KM)

    def is_spd(lam: Fraction) -> bool:
        mat = [[Fraction(KM[i][j]) + lam * Fraction(KG[i][j]) for j in range(n)] for i in range(n)]
        stab, _, _, _ = truss_inertia_exact_q(mat)
        return stab == 1

    lo = Fraction(0)
    hi = Fraction(1)
    while is_spd(hi):
        lo = hi
        hi *= 2
        if hi > Fraction(1 << 80):
            raise RuntimeError("Failed to bracket truss critical load")

    for _ in range(bits):
        mid = (lo + hi) / 2
        if is_spd(mid):
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def _make_fea_kt_at_load(
    KM: Sequence[Sequence[int]],
    KG: Sequence[Sequence[int]],
    lam_crit: Fraction,
    side: int,
    ulp_offset: int,
    is_ctrl: bool,
) -> Tuple[List[List[float]], Fraction, int]:
    """Assemble symmetric binary64 FEA tangent stiffness K_T(lambda) = K_M + lambda * K_G.

    Near-critical instances evaluate K_T at IEEE-754 load factors within +-4 ULPs of
    the exact rational critical buckling load lambda_crit (modeling arc-length /
    bisection FEA continuation at machine precision), then check exact rational
    stability of both the exact unrounded rational matrix and the assembled IEEE-754
    binary64 matrix (tracking upstream assembly-rounding drift honestly).
    """
    n = len(KM)
    if is_ctrl:
        lam_f = float(lam_crit * (Fraction(4, 5) if side > 0 else Fraction(6, 5)))
        lam_q = Fraction(lam_f)
    else:
        lc_f = float(lam_crit)
        delta = -ulp_offset if side > 0 else ulp_offset
        lam_f = lc_f + delta * _ulp(lc_f)
        lam_q = Fraction(lam_f)

    mat_q = [[Fraction(KM[i][j]) + lam_q * Fraction(KG[i][j]) for j in range(n)] for i in range(n)]
    unrounded_stab, _, _, _ = truss_inertia_exact_q(mat_q)

    mat_f = [[0.0] * n for _ in range(n)]
    for i in range(n):
        mat_f[i][i] = float(mat_q[i][i])
        for j in range(i + 1, n):
            v = float(mat_q[i][j])
            mat_f[i][j] = v
            mat_f[j][i] = v
    return mat_f, lam_q, unrounded_stab


SHALLOW_ARCH_PYTH: Tuple[Tuple[int, int, int], ...] = (
    (24, 7, 25),
    (40, 9, 41),
    (60, 11, 61),
    (84, 13, 85),
    (112, 15, 113),
    (144, 17, 145),
)


def _make_domain3_instances() -> List[Dict]:
    rng = random.Random(2026121403)
    instances: List[Dict] = []

    # 3A-i: 2D Shallow Asymmetric von Mises Snap-Through Arch (2x2 K_T: 200 cliff + 50 ctrl)
    for is_ctrl, count in ((False, 200), (True, 50)):
        for idx in range(count):
            a1, b1, c1 = SHALLOW_ARCH_PYTH[idx % len(SHALLOW_ARCH_PYTH)]
            a2, b2, c2 = SHALLOW_ARCH_PYTH[(idx + 1 + (idx % 3)) % len(SHALLOW_ARCH_PYTH)]
            ea1 = rng.randint(15, 500)
            ea2 = rng.randint(5, 250)
            n1 = -rng.randint(2, 11)
            n2 = -rng.randint(2, 11)
            bars = [
                ([(0, -1), (1, -1)], (a1, b1), c1, ea1, n1),
                ([(0, -1), (1, -1)], (-a2, b2), c2, ea2, n2),
            ]
            KM, KG = _assemble_truss_km_kg(2, bars)
            lam_crit = _find_exact_lambda_crit(KM, KG, bits=80)
            side = -1 if (idx % 2 == 0) else 1
            ulp_off = rng.choice([0, 1, 2, 3, 4]) if not is_ctrl else 0
            mat_f, lam_used, unrounded_stab = _make_fea_kt_at_load(
                KM, KG, lam_crit, side, ulp_off, is_ctrl
            )
            instances.append({
                "id": f"D3_vm2d_{'ctrl' if is_ctrl else 'cliff'}_{idx:04d}",
                "subfamily": "von_mises_2d_arch",
                "n": 2,
                "is_control": is_ctrl,
                "matrix": mat_f,
                "unrounded_stab": unrounded_stab,
                "lambda_str": f"{lam_used.numerator}/{lam_used.denominator}",
            })

    # 3A-ii: 3D Shallow von Mises 3-Bar Space Tripod Arch (3x3 K_T: 200 cliff + 50 ctrl)
    for is_ctrl, count in ((False, 200), (True, 50)):
        for idx in range(count):
            if idx % 2 == 0:
                L = 7
                vecs = [(6, 2, 3), (-6, 2, 3), (2, -6, 3)]
            else:
                L = 9
                vecs = [(8, 1, 4), (-7, 4, 4), (1, -8, 4)]

            eas = [rng.randint(20, 600), rng.randint(10, 300), rng.randint(5, 150)]
            n_forces = [-rng.randint(2, 9), -rng.randint(2, 9), -rng.randint(2, 9)]
            bars = [
                ([(0, -1), (1, -1), (2, -1)], vecs[k], L, eas[k], n_forces[k])
                for k in range(3)
            ]
            KM, KG = _assemble_truss_km_kg(3, bars)
            lam_crit = _find_exact_lambda_crit(KM, KG, bits=80)
            side = -1 if (idx % 2 == 0) else 1
            ulp_off = rng.choice([0, 1, 2, 3, 4]) if not is_ctrl else 0
            mat_f, lam_used, unrounded_stab = _make_fea_kt_at_load(
                KM, KG, lam_crit, side, ulp_off, is_ctrl
            )
            instances.append({
                "id": f"D3_vm3d_{'ctrl' if is_ctrl else 'cliff'}_{idx:04d}",
                "subfamily": "von_mises_3d_tripod",
                "n": 3,
                "is_control": is_ctrl,
                "matrix": mat_f,
                "unrounded_stab": unrounded_stab,
                "lambda_str": f"{lam_used.numerator}/{lam_used.denominator}",
            })

    # 3B-i: 2D Pratt Roof Truss (4 free DOFs -> 4x4 K_T: 200 cliff + 50 ctrl)
    for is_ctrl, count in ((False, 200), (True, 50)):
        for idx in range(count):
            ea_chord = rng.randint(30, 500)
            ea_web = rng.randint(5, 80)
            ea_diag = rng.randint(10, 180)
            n_top = -rng.randint(3, 11)
            n_rafter = -rng.randint(4, 13)
            n_web = rng.randint(1, 5) * (-1 if idx % 3 == 0 else 1)
            bars = [
                ([(0, -1), (1, -1)], (4, 3), 5, ea_chord, n_rafter),
                ([(2, 0), (3, 1)], (4, 0), 4, ea_chord, n_top),
                ([(-1, 0), (-1, 1)], (4, -3), 5, ea_web, n_web),
                ([(2, -1), (3, -1)], (4, 3), 5, ea_diag, n_rafter),
                ([(-1, 2), (-1, 3)], (4, -3), 5, ea_chord, n_rafter),
            ]
            KM, KG = _assemble_truss_km_kg(4, bars)
            lam_crit = _find_exact_lambda_crit(KM, KG, bits=80)
            side = -1 if (idx % 2 == 0) else 1
            ulp_off = rng.choice([0, 1, 2, 3, 4]) if not is_ctrl else 0
            mat_f, lam_used, unrounded_stab = _make_fea_kt_at_load(
                KM, KG, lam_crit, side, ulp_off, is_ctrl
            )
            instances.append({
                "id": f"D3_pratt4_{'ctrl' if is_ctrl else 'cliff'}_{idx:04d}",
                "subfamily": "pratt_roof_truss_4x4",
                "n": 4,
                "is_control": is_ctrl,
                "matrix": mat_f,
                "unrounded_stab": unrounded_stab,
                "lambda_str": f"{lam_used.numerator}/{lam_used.denominator}",
            })

    # 3B-ii: 2D Howe Roof Truss (6 free DOFs -> 6x6 K_T: 200 cliff + 50 ctrl)
    for is_ctrl, count in ((False, 200), (True, 50)):
        for idx in range(count):
            ea_chord = rng.randint(30, 500)
            ea_web = rng.randint(5, 80)
            ea_diag = rng.randint(10, 180)
            n_c = -rng.randint(4, 12)
            n_d = -rng.randint(2, 9)
            n_t = rng.randint(1, 4)
            bars = [
                ([(0, -1), (1, -1)], (4, 3), 5, ea_chord, n_c),
                ([(2, 0), (3, 1)], (4, 0), 4, ea_chord, n_c),
                ([(4, 2), (5, 3)], (4, 0), 4, ea_chord, n_c),
                ([(-1, 0), (-1, 1)], (4, -3), 5, ea_web, n_d),
                ([(2, -1), (3, -1)], (4, 3), 5, ea_diag, n_d),
                ([(-1, 2), (-1, 3)], (4, -3), 5, ea_web, n_t),
                ([(4, -1), (5, -1)], (4, 3), 5, ea_diag, n_d),
                ([(-1, 4), (-1, 5)], (4, -3), 5, ea_chord, n_c),
            ]
            KM, KG = _assemble_truss_km_kg(6, bars)
            lam_crit = _find_exact_lambda_crit(KM, KG, bits=80)
            side = -1 if (idx % 2 == 0) else 1
            ulp_off = rng.choice([0, 1, 2, 3, 4]) if not is_ctrl else 0
            mat_f, lam_used, unrounded_stab = _make_fea_kt_at_load(
                KM, KG, lam_crit, side, ulp_off, is_ctrl
            )
            instances.append({
                "id": f"D3_howe6_{'ctrl' if is_ctrl else 'cliff'}_{idx:04d}",
                "subfamily": "howe_roof_truss_6x6",
                "n": 6,
                "is_control": is_ctrl,
                "matrix": mat_f,
                "unrounded_stab": unrounded_stab,
                "lambda_str": f"{lam_used.numerator}/{lam_used.denominator}",
            })

    return instances


# ---------------------------------------------------------------------------
# Subprocess runners for independent C11 exact oracle & C11 guard binaries
# ---------------------------------------------------------------------------

def _run_batch(exe: Path, args: Sequence[str], payload: str) -> List[str]:
    proc = subprocess.run(
        [str(exe), *args],
        input=payload,
        text=True,
        capture_output=True,
        check=True,
    )
    return [ln.strip() for ln in proc.stdout.splitlines() if ln.strip()]


def main() -> int:
    ap = argparse.ArgumentParser(description="Run N=4,000 CAD/CAM & Structural Truss suite.")
    ap.add_argument("--exact-oracle-o2", required=True, type=Path)
    ap.add_argument("--exact-oracle-san", required=True, type=Path)
    ap.add_argument("--bench-strict", required=True, type=Path)
    ap.add_argument("--bench-fma", required=True, type=Path)
    ap.add_argument("--out-dir", required=True, type=Path)
    ap.add_argument("--skip-bench", action="store_true")
    ns = ap.parse_args()

    d1 = _make_domain1_instances()
    d2 = _make_domain2_instances()
    d3 = _make_domain3_instances()

    _check(len(d1) == 1500, f"Expected 1500 D1 instances, got {len(d1)}")
    _check(len(d2) == 1500, f"Expected 1500 D2 instances, got {len(d2)}")
    _check(len(d3) == 1000, f"Expected 1000 D3 instances, got {len(d3)}")

    # Build unified hex-encoded IEEE-754 record stream for C11 oracles and guards
    lines: List[str] = []
    for item in d1:
        ax, ay = item["a"]
        bx, by = item["b"]
        cx, cy = item["c"]
        lines.append(
            "O2 " + " ".join(double_to_hex(v) for v in (ax, ay, bx, by, cx, cy))
        )
    for item in d2:
        vals = (*item["a"], *item["b"], *item["c"], *item["d"])
        lines.append("O3 " + " ".join(double_to_hex(v) for v in vals))
    for item in d3:
        n = item["n"]
        flat = [item["matrix"][i][j] for i in range(n) for j in range(n)]
        lines.append(f"KT {n} " + " ".join(double_to_hex(v) for v in flat))
    payload = "\n".join(lines) + "\n"

    # 1. Pure-Python exact oracle verdicts
    py_exact_lines: List[str] = []
    d1_exact: List[int] = []
    for item in d1:
        s = orient2d_exact_double(*item["a"], *item["b"], *item["c"])
        d1_exact.append(s)
        py_exact_lines.append(f"{s}")

    d2_exact: List[int] = []
    for item in d2:
        s = orient3d_exact_double(item["a"], item["b"], item["c"], item["d"])
        d2_exact.append(s)
        py_exact_lines.append(f"{s}")

    d3_exact: List[Tuple[int, int, int, int]] = []
    for item in d3:
        tup = truss_inertia_exact_double(item["matrix"])
        d3_exact.append(tup)
        py_exact_lines.append(f"{tup[0]} {tup[1]} {tup[2]} {tup[3]}")

    # 2. Independent zero-float C11 exact oracle (-O2 and ASan/UBSan)
    c_exact_o2 = _run_batch(ns.exact_oracle_o2, [], payload)
    c_exact_san = _run_batch(ns.exact_oracle_san, [], payload)

    _check(
        len(c_exact_o2) == len(py_exact_lines) and c_exact_o2 == py_exact_lines,
        "Parity mismatch between pure-Python exact oracle and C11 -O2 exact oracle!",
    )
    _check(
        c_exact_san == py_exact_lines,
        "Parity mismatch between pure-Python exact oracle and C11 ASan/UBSan exact oracle!",
    )

    # 3. C11 production guard under BOTH strict (-ffp-contract=off) and FMA (-mfma -ffp-contract=fast)
    ev_strict = _run_batch(ns.bench_strict, ["--eval"], payload)
    ev_fma = _run_batch(ns.bench_fma, ["--eval"], payload)
    _check(len(ev_strict) == len(py_exact_lines), "Strict eval line count mismatch")
    _check(len(ev_fma) == len(py_exact_lines), "FMA eval line count mismatch")

    # Parse and verify 100% guard parity across all 4,000 instances
    n1, n2, n3 = len(d1), len(d2), len(d3)

    # --- Domain 1 aggregation ---
    d1_stats = {
        "total": n1,
        "near_collinear": 1200,
        "controls": 300,
        "strict": {
            "cliff_flips": 0, "ctrl_flips": 0,
            "cliff_asym": 0, "ctrl_asym": 0,
            "cliff_winding_err": 0, "ctrl_winding_err": 0,
            "cliff_partition_defect": 0, "ctrl_partition_defect": 0,
            "cliff_clip_topo_err": 0, "ctrl_clip_topo_err": 0,
            "cliff_ear_fold_err": 0, "ctrl_ear_fold_err": 0,
            "cliff_self_int": 0, "ctrl_self_int": 0,
            "area_rel_errors_cliff": [],
        },
        "fma": {
            "cliff_flips": 0, "ctrl_flips": 0,
            "cliff_asym": 0, "ctrl_asym": 0,
            "cliff_winding_err": 0, "ctrl_winding_err": 0,
            "cliff_partition_defect": 0, "ctrl_partition_defect": 0,
            "cliff_clip_topo_err": 0, "ctrl_clip_topo_err": 0,
            "cliff_ear_fold_err": 0, "ctrl_ear_fold_err": 0,
            "cliff_self_int": 0, "ctrl_self_int": 0,
            "area_rel_errors_cliff": [],
        },
        "guard_strict": {
            "flips": 0, "asym": 0, "t1_asym": 0,
            "winding_err": 0, "partition_defect": 0, "clip_topo_err": 0,
            "ear_fold_err": 0, "self_int": 0,
            "max_area_rel_err": 0.0,
            "tiers_cliff": [0, 0, 0], "tiers_ctrl": [0, 0, 0],
        },
        "guard_fma": {
            "flips": 0, "asym": 0, "t1_asym": 0,
            "winding_err": 0, "partition_defect": 0, "clip_topo_err": 0,
            "ear_fold_err": 0, "self_int": 0,
            "max_area_rel_err": 0.0,
            "tiers_cliff": [0, 0, 0], "tiers_ctrl": [0, 0, 0],
        },
        "upstream_algebraic_drift": {
            "qsqrt2_45deg_cliff_drift": 0,
            "qsqrt2_45deg_ctrl_drift": 0,
            "qsqrt23_15_30deg_cliff_drift": 0,
            "qsqrt23_15_30deg_ctrl_drift": 0,
        },
        "by_subfamily": {},
    }

    guard_stream_strict: List[str] = []
    guard_stream_fma: List[str] = []

    for i, item in enumerate(d1):
        ex = d1_exact[i]
        is_c = item["is_control"]
        sf = item["subfamily"]
        if sf not in d1_stats["by_subfamily"]:
            d1_stats["by_subfamily"][sf] = {
                "cliff_n": 0, "ctrl_n": 0,
                "strict_cliff_flips": 0, "fma_cliff_flips": 0,
                "strict_cliff_asym": 0, "fma_cliff_asym": 0,
                "guard_flips": 0, "guard_asym": 0,
            }
        sub = d1_stats["by_subfamily"][sf]
        if is_c:
            sub["ctrl_n"] += 1
        else:
            sub["cliff_n"] += 1

        if item["has_algebraic_drift_test"] and item["alg_exact_sign"] != ex:
            key = (
                "qsqrt2_45deg_" if sf == "Q_sqrt2_45deg" else "qsqrt23_15_30deg_"
            ) + ("ctrl_drift" if is_c else "cliff_drift")
            d1_stats["upstream_algebraic_drift"][key] += 1

        st_vals = [int(x) for x in ev_strict[i].split()]
        fm_vals = [int(x) for x in ev_fma[i].split()]
        # raw_abc, raw_acb, raw_asym, g_abc, g_tier, g_asym, t1_abc, t1_asym
        s_raw, s_racb, s_rasym, s_g, s_gt, s_gasym, _, s_t1asym = st_vals
        f_raw, f_racb, f_rasym, f_g, f_gt, f_gasym, _, f_t1asym = fm_vals

        guard_stream_strict.append(f"{s_g}")
        guard_stream_fma.append(f"{f_g}")
        _check(s_g == ex and f_g == ex, f"D1 guard sign mismatch at {item['id']}: ex={ex} s={s_g} f={f_g}")
        _check(s_gasym == 0 and f_gasym == 0, f"D1 guard antisym break at {item['id']}")
        _check(s_t1asym == 0 and f_t1asym == 0, f"D1 Tier-1 Dekker antisym break at {item['id']}")

        d1_stats["guard_strict"]["tiers_ctrl" if is_c else "tiers_cliff"][s_gt] += 1
        d1_stats["guard_fma"]["tiers_ctrl" if is_c else "tiers_cliff"][f_gt] += 1

        # Downstream takeoff evaluation (strict & FMA)
        tk_s = _evaluate_domain1_takeoff(item["a"], item["b"], item["c"], ex, s_raw, s_racb, s_g, -s_g)
        tk_f = _evaluate_domain1_takeoff(item["a"], item["b"], item["c"], ex, f_raw, f_racb, f_g, -f_g)

        for mode_name, raw_s, raw_a, tk in (
            ("strict", s_raw, s_rasym, tk_s),
            ("fma", f_raw, f_rasym, tk_f),
        ):
            bucket = d1_stats[mode_name]
            pref = "ctrl_" if is_c else "cliff_"
            if raw_s != ex:
                bucket[pref + "flips"] += 1
                if not is_c:
                    sub[f"{mode_name}_cliff_flips"] += 1
            if raw_a:
                bucket[pref + "asym"] += 1
                if not is_c:
                    sub[f"{mode_name}_cliff_asym"] += 1
            if tk["raw_winding_err"]:
                bucket[pref + "winding_err"] += 1
            if tk["raw_partition_defect"]:
                bucket[pref + "partition_defect"] += 1
            if tk["raw_clip_topo_err"]:
                bucket[pref + "clip_topo_err"] += 1
            if tk["raw_ear_fold_err"]:
                bucket[pref + "ear_fold_err"] += 1
            if tk["raw_self_int"]:
                bucket[pref + "self_int"] += 1
            if not is_c and tk["raw_rel_area_err"] > 0.0:
                bucket["area_rel_errors_cliff"].append(tk["raw_rel_area_err"])

        for gname, tk in (("guard_strict", tk_s), ("guard_fma", tk_f)):
            gb = d1_stats[gname]
            if tk["guard_winding_err"]:
                gb["winding_err"] += 1
            if tk["guard_partition_defect"]:
                gb["partition_defect"] += 1
            if tk["guard_clip_topo_err"]:
                gb["clip_topo_err"] += 1
            if tk["guard_ear_fold_err"]:
                gb["ear_fold_err"] += 1
            if tk["guard_self_int"]:
                gb["self_int"] += 1
            if tk["guard_rel_area_err"] > gb["max_area_rel_err"]:
                gb["max_area_rel_err"] = tk["guard_rel_area_err"]

    # Summarize area relative error distributions cleanly
    for mode_name in ("strict", "fma"):
        errs = sorted(d1_stats[mode_name].pop("area_rel_errors_cliff"))
        if errs:
            d1_stats[mode_name]["area_err_nonzero_count"] = len(errs)
            d1_stats[mode_name]["area_err_mean_when_flipped"] = round(sum(errs) / len(errs), 6)
            d1_stats[mode_name]["area_err_median_when_flipped"] = round(errs[len(errs) // 2], 6)
            d1_stats[mode_name]["area_err_p95_when_flipped"] = round(errs[int(0.95 * (len(errs) - 1))], 6)
            d1_stats[mode_name]["area_err_max"] = round(errs[-1], 6)
        else:
            d1_stats[mode_name]["area_err_nonzero_count"] = 0
            d1_stats[mode_name]["area_err_mean_when_flipped"] = 0.0
            d1_stats[mode_name]["area_err_median_when_flipped"] = 0.0
            d1_stats[mode_name]["area_err_p95_when_flipped"] = 0.0
            d1_stats[mode_name]["area_err_max"] = 0.0

    # --- Domain 2 aggregation ---
    d2_stats = {
        "total": n2,
        "near_coplanar": 1200,
        "controls": 300,
        "cnc_true_gouges_cliff": 0,
        "cnc_true_safe_cliff": 0,
        "strict": {
            "cliff_flips": 0, "ctrl_flips": 0,
            "cliff_asym": 0, "ctrl_asym": 0,
            "cnc_gouge_false_neg": 0, "cnc_gouge_false_pos": 0,
        },
        "fma": {
            "cliff_flips": 0, "ctrl_flips": 0,
            "cliff_asym": 0, "ctrl_asym": 0,
            "cnc_gouge_false_neg": 0, "cnc_gouge_false_pos": 0,
        },
        "guard_strict": {
            "flips": 0, "asym": 0, "cnc_gouge_false_neg": 0, "cnc_gouge_false_pos": 0,
            "tiers_cliff": [0, 0, 0], "tiers_ctrl": [0, 0, 0],
        },
        "guard_fma": {
            "flips": 0, "asym": 0, "cnc_gouge_false_neg": 0, "cnc_gouge_false_pos": 0,
            "tiers_cliff": [0, 0, 0], "tiers_ctrl": [0, 0, 0],
        },
    }

    for j, item in enumerate(d2):
        idx_all = n1 + j
        ex = d2_exact[j]
        is_c = item["is_control"]
        is_cnc = item["subfamily"] == "cnc_toolpath_gouge"
        if is_cnc and not is_c:
            if ex < 0:
                d2_stats["cnc_true_gouges_cliff"] += 1
            elif ex > 0:
                d2_stats["cnc_true_safe_cliff"] += 1

        s_raw, s_rasym, s_g, s_gt, s_gasym = [int(x) for x in ev_strict[idx_all].split()]
        f_raw, f_rasym, f_g, f_gt, f_gasym = [int(x) for x in ev_fma[idx_all].split()]

        guard_stream_strict.append(f"{s_g}")
        guard_stream_fma.append(f"{f_g}")
        _check(s_g == ex and f_g == ex, f"D2 guard sign mismatch at {item['id']}: ex={ex} s={s_g} f={f_g}")
        _check(s_gasym == 0 and f_gasym == 0, f"D2 guard antisym break at {item['id']}")

        d2_stats["guard_strict"]["tiers_ctrl" if is_c else "tiers_cliff"][s_gt] += 1
        d2_stats["guard_fma"]["tiers_ctrl" if is_c else "tiers_cliff"][f_gt] += 1

        for mode_name, raw_s, raw_a in (("strict", s_raw, s_rasym), ("fma", f_raw, f_rasym)):
            b = d2_stats[mode_name]
            pref = "ctrl_" if is_c else "cliff_"
            if raw_s != ex:
                b[pref + "flips"] += 1
            if raw_a:
                b[pref + "asym"] += 1
            if is_cnc and not is_c:
                if ex < 0 and raw_s >= 0:
                    b["cnc_gouge_false_neg"] += 1
                elif ex > 0 and raw_s < 0:
                    b["cnc_gouge_false_pos"] += 1

    # --- Domain 3 aggregation ---
    d3_stats = {
        "total": n3,
        "near_critical": 800,
        "controls": 200,
        "cliff_true_unstable": 0,
        "cliff_true_stable": 0,
        "cliff_true_critical": 0,
        "upstream_assembly_rounding_drift_cliff": 0,
        "upstream_assembly_rounding_drift_ctrl": 0,
        "strict": {
            "cliff_errors": 0, "ctrl_errors": 0,
            "cliff_false_safe": 0, "cliff_false_collapse": 0, "cliff_false_critical": 0,
            "cliff_spd_decision_errors": 0,
            "ctrl_false_safe": 0, "ctrl_false_collapse": 0, "ctrl_false_critical": 0,
        },
        "fma": {
            "cliff_errors": 0, "ctrl_errors": 0,
            "cliff_false_safe": 0, "cliff_false_collapse": 0, "cliff_false_critical": 0,
            "cliff_spd_decision_errors": 0,
            "ctrl_false_safe": 0, "ctrl_false_collapse": 0, "ctrl_false_critical": 0,
        },
        "guard_strict": {
            "errors": 0, "false_safe": 0, "false_collapse": 0,
            "tiers_cliff": {"tier0": 0, "tier2": 0},
            "tiers_ctrl": {"tier0": 0, "tier2": 0},
        },
        "guard_fma": {
            "errors": 0, "false_safe": 0, "false_collapse": 0,
            "tiers_cliff": {"tier0": 0, "tier2": 0},
            "tiers_ctrl": {"tier0": 0, "tier2": 0},
        },
        "by_subfamily": {},
    }

    for k, item in enumerate(d3):
        idx_all = n1 + n2 + k
        ex_stab, ex_pos, ex_zero, ex_neg = d3_exact[k]
        is_c = item["is_control"]
        sf = item["subfamily"]
        if sf not in d3_stats["by_subfamily"]:
            d3_stats["by_subfamily"][sf] = {
                "cliff_n": 0, "ctrl_n": 0,
                "strict_false_safe": 0, "strict_false_collapse": 0,
                "fma_false_safe": 0, "fma_false_collapse": 0,
                "guard_errors": 0,
            }
        sub = d3_stats["by_subfamily"][sf]
        if is_c:
            sub["ctrl_n"] += 1
            if item["unrounded_stab"] != ex_stab:
                d3_stats["upstream_assembly_rounding_drift_ctrl"] += 1
        else:
            sub["cliff_n"] += 1
            if item["unrounded_stab"] != ex_stab:
                d3_stats["upstream_assembly_rounding_drift_cliff"] += 1
            if ex_stab < 0:
                d3_stats["cliff_true_unstable"] += 1
            elif ex_stab > 0:
                d3_stats["cliff_true_stable"] += 1
            else:
                d3_stats["cliff_true_critical"] += 1

        s_raw, s_g, s_gt, s_np, s_nz, s_nn = [int(x) for x in ev_strict[idx_all].split()]
        f_raw, f_g, f_gt, f_np, f_nz, f_nn = [int(x) for x in ev_fma[idx_all].split()]

        guard_stream_strict.append(f"{s_g}")
        guard_stream_fma.append(f"{f_g}")
        _check(
            s_g == ex_stab and f_g == ex_stab,
            f"D3 guard stability mismatch at {item['id']}: ex={ex_stab} s={s_g} f={f_g}",
        )
        # When escalated to Tier 2, full exact inertia must match byte-for-byte
        if s_gt == 2:
            _check((s_np, s_nz, s_nn) == (ex_pos, ex_zero, ex_neg), f"D3 strict Tier-2 inertia mismatch at {item['id']}")
        if f_gt == 2:
            _check((f_np, f_nz, f_nn) == (ex_pos, ex_zero, ex_neg), f"D3 FMA Tier-2 inertia mismatch at {item['id']}")

        t_bucket = "tiers_ctrl" if is_c else "tiers_cliff"
        d3_stats["guard_strict"][t_bucket]["tier0" if s_gt == 0 else "tier2"] += 1
        d3_stats["guard_fma"][t_bucket]["tier0" if f_gt == 0 else "tier2"] += 1

        for mode_name, raw_s in (("strict", s_raw), ("fma", f_raw)):
            b = d3_stats[mode_name]
            pref = "ctrl_" if is_c else "cliff_"
            if raw_s != ex_stab:
                b[pref + "errors"] += 1
                if ex_stab < 0 and raw_s > 0:
                    b[pref + "false_safe"] += 1
                    if not is_c:
                        b["cliff_spd_decision_errors"] += 1
                        sub[f"{mode_name}_false_safe"] += 1
                elif ex_stab > 0 and raw_s <= 0:
                    b[pref + "false_collapse"] += 1
                    if not is_c:
                        b["cliff_spd_decision_errors"] += 1
                        sub[f"{mode_name}_false_collapse"] += 1
                elif ex_stab < 0 and raw_s == 0:
                    b[pref + "false_critical"] += 1

    # --- Exact Holm-Bonferroni family-wise p-values ---
    tests = [
        ("D1_strict_vs_guard_mcnemar", exact_mcnemar_one_sided_p(d1_stats["strict"]["cliff_flips"], 0)),
        ("D1_fma_vs_guard_mcnemar", exact_mcnemar_one_sided_p(d1_stats["fma"]["cliff_flips"], 0)),
        ("D1_fma_asym_vs_guard_mcnemar", exact_mcnemar_one_sided_p(d1_stats["fma"]["cliff_asym"], 0)),
        ("D1_cliff_vs_ctrl_fisher_fma", exact_fisher_greater_p(
            d1_stats["fma"]["cliff_flips"], 1200 - d1_stats["fma"]["cliff_flips"],
            d1_stats["fma"]["ctrl_flips"], 300 - d1_stats["fma"]["ctrl_flips"],
        )),
        ("D2_strict_vs_guard_mcnemar", exact_mcnemar_one_sided_p(d2_stats["strict"]["cliff_flips"], 0)),
        ("D2_fma_vs_guard_mcnemar", exact_mcnemar_one_sided_p(d2_stats["fma"]["cliff_flips"], 0)),
        ("D2_fma_asym_vs_guard_mcnemar", exact_mcnemar_one_sided_p(d2_stats["fma"]["cliff_asym"], 0)),
        ("D2_cliff_vs_ctrl_fisher_fma", exact_fisher_greater_p(
            d2_stats["fma"]["cliff_flips"], 1200 - d2_stats["fma"]["cliff_flips"],
            d2_stats["fma"]["ctrl_flips"], 300 - d2_stats["fma"]["ctrl_flips"],
        )),
        ("D3_strict_vs_guard_mcnemar", exact_mcnemar_one_sided_p(d3_stats["strict"]["cliff_spd_decision_errors"], 0)),
        ("D3_fma_vs_guard_mcnemar", exact_mcnemar_one_sided_p(d3_stats["fma"]["cliff_spd_decision_errors"], 0)),
        ("D3_cliff_vs_ctrl_fisher_fma", exact_fisher_greater_p(
            d3_stats["fma"]["cliff_spd_decision_errors"], 800 - d3_stats["fma"]["cliff_spd_decision_errors"],
            d3_stats["fma"]["ctrl_false_safe"] + d3_stats["fma"]["ctrl_false_collapse"],
            200 - (d3_stats["fma"]["ctrl_false_safe"] + d3_stats["fma"]["ctrl_false_collapse"]),
        )),
    ]
    raw_ps = [t[1] for t in tests]
    adj_ps = holm_bonferroni(raw_ps)
    stat_table = {
        name: {"p_raw": p_raw, "p_holm": p_adj}
        for (name, p_raw), p_adj in zip(tests, adj_ps)
    }

    # --- Optional C11 100k latency benchmark ---
    bench_results = {}
    if not ns.skip_bench:
        p_s = subprocess.run([str(ns.bench_strict), "--bench"], text=True, capture_output=True, check=True)
        p_f = subprocess.run([str(ns.bench_fma), "--bench"], text=True, capture_output=True, check=True)
        bench_results = {
            "strict_fp_contract_off": json.loads(p_s.stdout),
            "fma_fp_contract_fast": json.loads(p_f.stdout),
        }

    # Deterministic stream digests proving 5-way parity
    exact_blob = ("\n".join(py_exact_lines) + "\n").encode("utf-8")
    c_o2_blob = ("\n".join(c_exact_o2) + "\n").encode("utf-8")
    c_san_blob = ("\n".join(c_exact_san) + "\n").encode("utf-8")
    g_strict_blob = ("\n".join(guard_stream_strict) + "\n").encode("utf-8")
    g_fma_blob = ("\n".join(guard_stream_fma) + "\n").encode("utf-8")
    expected_stab_stream = "\n".join(
        [str(s) for s in d1_exact] + [str(s) for s in d2_exact] + [str(t[0]) for t in d3_exact]
    ) + "\n"
    expected_stab_blob = expected_stab_stream.encode("utf-8")

    _check(exact_blob == c_o2_blob == c_san_blob, "Exact oracle stream SHA mismatch")
    _check(g_strict_blob == g_fma_blob == expected_stab_blob, "Guard stream SHA mismatch")

    parity_digest = {
        "total_instances": n1 + n2 + n3,
        "exact_oracle_python_sha256": hashlib.sha256(exact_blob).hexdigest(),
        "exact_oracle_c11_o2_sha256": hashlib.sha256(c_o2_blob).hexdigest(),
        "exact_oracle_c11_asan_ubsan_sha256": hashlib.sha256(c_san_blob).hexdigest(),
        "guard_verdict_expected_sha256": hashlib.sha256(expected_stab_blob).hexdigest(),
        "guard_verdict_c11_strict_sha256": hashlib.sha256(g_strict_blob).hexdigest(),
        "guard_verdict_c11_fma_sha256": hashlib.sha256(g_fma_blob).hexdigest(),
        "parity_all_match": True,
    }

    summary = {
        "total_instances": n1 + n2 + n3,
        "domain1_blueprint_orient2d": d1_stats,
        "domain2_cnc_stl_orient3d": d2_stats,
        "domain3_truss_buckling_kt": d3_stats,
        "statistics_holm_bonferroni": stat_table,
        "c11_100k_benchmark": bench_results,
        "parity_digest": parity_digest,
    }

    ns.out_dir.mkdir(parents=True, exist_ok=True)
    (ns.out_dir / "suite_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    (ns.out_dir / "parity_stream_digest.json").write_text(
        json.dumps(parity_digest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps({
        "status": "OK",
        "total_instances": summary["total_instances"],
        "d1_strict_cliff_flips": d1_stats["strict"]["cliff_flips"],
        "d1_fma_cliff_flips": d1_stats["fma"]["cliff_flips"],
        "d1_fma_cliff_asym": d1_stats["fma"]["cliff_asym"],
        "d1_guard_flips": d1_stats["guard_fma"]["flips"],
        "d2_strict_cliff_flips": d2_stats["strict"]["cliff_flips"],
        "d2_fma_cliff_flips": d2_stats["fma"]["cliff_flips"],
        "d2_fma_cliff_asym": d2_stats["fma"]["cliff_asym"],
        "d2_fma_cnc_gouge_fn": d2_stats["fma"]["cnc_gouge_false_neg"],
        "d2_guard_flips": d2_stats["guard_fma"]["flips"],
        "d3_strict_false_safe": d3_stats["strict"]["cliff_false_safe"],
        "d3_strict_false_collapse": d3_stats["strict"]["cliff_false_collapse"],
        "d3_fma_false_safe": d3_stats["fma"]["cliff_false_safe"],
        "d3_fma_false_collapse": d3_stats["fma"]["cliff_false_collapse"],
        "d3_guard_errors": d3_stats["guard_fma"]["errors"],
        "parity_exact_sha": parity_digest["exact_oracle_python_sha256"][:16],
        "parity_guard_sha": parity_digest["guard_verdict_c11_fma_sha256"][:16],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
