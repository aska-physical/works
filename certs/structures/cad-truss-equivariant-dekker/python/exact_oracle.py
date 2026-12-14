"""Independent pure-Python exact oracle (zero shared code with C11).

Uses Python exact `int` and `fractions.Fraction` exclusively:
- Exact dyadic orientation predicates `orient2d_exact_double` and `orient3d_exact_double`
  (decoding IEEE-754 binary64 inputs via exact `Fraction(float)` with zero rounding).
- Exact algebraic number field `Q(sqrt(2))` and `Q(sqrt(3))` / `Q(sqrt(2), sqrt(3))`
  sign decision and 2D orientation for 45/30/15-degree architectural blueprint rotations.
- Exact Sutherland-Hodgman polygon half-plane clipping, self-intersection check,
  shoelace area, and Sunday winding number over `Fraction`.
- Exact rational symmetric congruence Sylvester inertia `(n_pos, n_zero, n_neg)`
  over `Fraction` (independent from C11 Bareiss).
- Exact Holm-Bonferroni adjusted one-sided McNemar / Fisher exact p-values using
  pure integer `math.comb` (zero external packages).

Zero bare `assert` statements; all invariant checks raise explicit `ValueError`.
"""

from __future__ import annotations

from fractions import Fraction
import math
import struct
from typing import Callable, List, Sequence, Tuple


def sgn_int(v: int) -> int:
    if v > 0:
        return 1
    if v < 0:
        return -1
    return 0


def sgn_frac(v: Fraction) -> int:
    if v > 0:
        return 1
    if v < 0:
        return -1
    return 0


def double_to_hex(x: float) -> str:
    bits = struct.unpack("<Q", struct.pack("<d", x))[0]
    return f"{bits:016x}"


def orient2d_exact_double(
    ax: float, ay: float,
    bx: float, by: float,
    cx: float, cy: float,
) -> int:
    """Exact sign of (ax-cx)(by-cy) - (ay-cy)(bx-cx) for finite IEEE-754 doubles."""
    vals = (ax, ay, bx, by, cx, cy)
    for v in vals:
        if not math.isfinite(v):
            raise ValueError(f"Non-finite IEEE-754 input to orient2d_exact_double: {v!r}")
    fax, fay, fbx, fby, fcx, fcy = (Fraction(v) for v in vals)
    det = (fax - fcx) * (fby - fcy) - (fay - fcy) * (fbx - fcx)
    return sgn_frac(det)


def orient3d_exact_double(
    a: Sequence[float],
    b: Sequence[float],
    c: Sequence[float],
    d: Sequence[float],
) -> int:
    """Exact sign of det([a-d, b-d, c-d]) for finite IEEE-754 doubles."""
    pts = (a, b, c, d)
    fpts = []
    for p in pts:
        if len(p) != 3:
            raise ValueError("orient3d_exact_double expects 3D points")
        row = []
        for coord in p:
            if not math.isfinite(coord):
                raise ValueError(f"Non-finite coordinate: {coord!r}")
            row.append(Fraction(coord))
        fpts.append(row)

    adx, ady, adz = fpts[0][0] - fpts[3][0], fpts[0][1] - fpts[3][1], fpts[0][2] - fpts[3][2]
    bdx, bdy, bdz = fpts[1][0] - fpts[3][0], fpts[1][1] - fpts[3][1], fpts[1][2] - fpts[3][2]
    cdx, cdy, cdz = fpts[2][0] - fpts[3][0], fpts[2][1] - fpts[3][1], fpts[2][2] - fpts[3][2]

    det = (
        adz * (bdx * cdy - cdx * bdy)
        + bdz * (cdx * ady - adx * cdy)
        + cdz * (adx * bdy - bdx * ady)
    )
    return sgn_frac(det)


# ---------------------------------------------------------------------------
# Exact algebraic number field Q(sqrt(2), sqrt(3)) = {a + b*s2 + c*s3 + d*s6}
# ---------------------------------------------------------------------------

class QSqrt23:
    """Exact element a + b*sqrt(2) + c*sqrt(3) + d*sqrt(6) in Q(sqrt(2), sqrt(3))."""

    __slots__ = ("a", "b", "c", "d")

    def __init__(
        self,
        a: Fraction | int = 0,
        b: Fraction | int = 0,
        c: Fraction | int = 0,
        d: Fraction | int = 0,
    ) -> None:
        self.a = Fraction(a)
        self.b = Fraction(b)
        self.c = Fraction(c)
        self.d = Fraction(d)

    def __add__(self, other: QSqrt23) -> QSqrt23:
        return QSqrt23(self.a + other.a, self.b + other.b, self.c + other.c, self.d + other.d)

    def __sub__(self, other: QSqrt23) -> QSqrt23:
        return QSqrt23(self.a - other.a, self.b - other.b, self.c - other.c, self.d - other.d)

    def __mul__(self, other: QSqrt23) -> QSqrt23:
        # (a1 + b1*s2 + c1*s3 + d1*s6)(a2 + b2*s2 + c2*s3 + d2*s6)
        a1, b1, c1, d1 = self.a, self.b, self.c, self.d
        a2, b2, c2, d2 = other.a, other.b, other.c, other.d
        return QSqrt23(
            a1 * a2 + 2 * b1 * b2 + 3 * c1 * c2 + 6 * d1 * d2,
            a1 * b2 + b1 * a2 + 3 * (c1 * d2 + d1 * c2),
            a1 * c2 + c1 * a2 + 2 * (b1 * d2 + d1 * b2),
            a1 * d2 + d1 * a2 + b1 * c2 + c1 * b2,
        )

    def to_float(self) -> float:
        s2 = math.sqrt(2.0)
        s3 = math.sqrt(3.0)
        s6 = math.sqrt(6.0)
        return float(self.a) + float(self.b) * s2 + float(self.c) * s3 + float(self.d) * s6

    @staticmethod
    def _sgn_q_sqrt2(u: Fraction, v: Fraction) -> int:
        """Exact sign of u + v*sqrt(2) over Q."""
        su, sv = sgn_frac(u), sgn_frac(v)
        if su == 0 and sv == 0:
            return 0
        if su >= 0 and sv >= 0:
            return 1
        if su <= 0 and sv <= 0:
            return -1
        diff = u * u - 2 * v * v
        if diff == 0:
            return 0
        # u and v have opposite signs: larger magnitude wins
        if diff > 0:
            return su
        return sv

    def sign(self) -> int:
        """Exact sign of (a + b*sqrt(2)) + (c + d*sqrt(2))*sqrt(3) with zero floats."""
        # Write x = X + Y*sqrt(3) where X = a + b*sqrt(2), Y = c + d*sqrt(2)
        sx = self._sgn_q_sqrt2(self.a, self.b)
        sy = self._sgn_q_sqrt2(self.c, self.d)
        if sx == 0 and sy == 0:
            return 0
        if sx >= 0 and sy >= 0:
            return 1
        if sx <= 0 and sy <= 0:
            return -1
        # Compare X^2 vs 3*Y^2 in Q(sqrt(2)):
        # X^2 = (a^2 + 2b^2) + (2ab)*sqrt(2)
        # 3Y^2 = 3(c^2 + 2d^2) + 6cd*sqrt(2)
        u = (self.a * self.a + 2 * self.b * self.b) - 3 * (self.c * self.c + 2 * self.d * self.d)
        v = 2 * self.a * self.b - 6 * self.c * self.d
        cmp_sq = self._sgn_q_sqrt2(u, v)
        if cmp_sq == 0:
            return 0
        return sx if cmp_sq > 0 else sy


def orient2d_exact_qsqrt23(
    a: Tuple[QSqrt23, QSqrt23],
    b: Tuple[QSqrt23, QSqrt23],
    c: Tuple[QSqrt23, QSqrt23],
) -> int:
    """Exact algebraic orientation in Q(sqrt(2), sqrt(3)) with zero floats."""
    det = (a[0] - c[0]) * (b[1] - c[1]) - (a[1] - c[1]) * (b[0] - c[0])
    return det.sign()


# ---------------------------------------------------------------------------
# Exact rational CAD polygon takeoff: winding number, clipping, area, self-int
# ---------------------------------------------------------------------------

def winding_number_with_oracle(
    poly: Sequence[Tuple[float, float]],
    q: Tuple[float, float],
    orient_fn: Callable[[float, float, float, float, float, float], int],
) -> int:
    """Dan Sunday winding number parameterized by an orient2d sign oracle."""
    wn = 0
    n = len(poly)
    qx, qy = q
    for i in range(n):
        vx, vy = poly[i]
        wx, wy = poly[(i + 1) % n]
        if vy <= qy:
            if wy > qy:
                if orient_fn(vx, vy, wx, wy, qx, qy) > 0:
                    wn += 1
        else:
            if wy <= qy:
                if orient_fn(vx, vy, wx, wy, qx, qy) < 0:
                    wn -= 1
    return wn


def clip_polygon_halfplane_exact(
    poly: Sequence[Tuple[Fraction, Fraction]],
    line_a: Tuple[Fraction, Fraction],
    line_b: Tuple[Fraction, Fraction],
) -> List[Tuple[Fraction, Fraction]]:
    """Exact rational Sutherland-Hodgman half-plane clip (keep orient2d(a, b, p) >= 0)."""
    ax, ay = line_a
    bx, by = line_b

    def side(p: Tuple[Fraction, Fraction]) -> Fraction:
        return (bx - ax) * (p[1] - ay) - (by - ay) * (p[0] - ax)

    def intersect(
        p1: Tuple[Fraction, Fraction],
        p2: Tuple[Fraction, Fraction],
        s1: Fraction,
        s2: Fraction,
    ) -> Tuple[Fraction, Fraction]:
        denom = s1 - s2
        if denom == 0:
            return p1
        t = s1 / denom
        return (p1[0] + t * (p2[0] - p1[0]), p1[1] + t * (p2[1] - p1[1]))

    out: List[Tuple[Fraction, Fraction]] = []
    n = len(poly)
    if n == 0:
        return out
    for i in range(n):
        curr = poly[i]
        nxt = poly[(i + 1) % n]
        sc = side(curr)
        sn = side(nxt)
        in_c = sc >= 0
        in_n = sn >= 0
        if in_c and in_n:
            out.append(nxt)
        elif in_c and not in_n:
            out.append(intersect(curr, nxt, sc, sn))
        elif not in_c and in_n:
            out.append(intersect(curr, nxt, sc, sn))
            out.append(nxt)
    return out


def clip_polygon_halfplane_with_oracle(
    poly: Sequence[Tuple[float, float]],
    line_a: Tuple[float, float],
    line_b: Tuple[float, float],
    orient_fn: Callable[[float, float, float, float, float, float], int],
) -> List[Tuple[Fraction, Fraction]]:
    """Sutherland-Hodgman clip whose inside/outside vertex test uses `orient_fn`.

    Edge intersections use exact rational geometry on the chosen crossing edges,
    isolating purely the topological corruption caused by orient2d sign flips.
    """
    ax, ay = line_a
    bx, by = line_b
    fax, fay = Fraction(ax), Fraction(ay)
    fbx, fby = Fraction(bx), Fraction(by)

    def exact_side(p: Tuple[Fraction, Fraction]) -> Fraction:
        return (fbx - fax) * (p[1] - fay) - (fby - fay) * (p[0] - fax)

    def exact_intersect(
        p1: Tuple[Fraction, Fraction],
        p2: Tuple[Fraction, Fraction],
    ) -> Tuple[Fraction, Fraction]:
        s1 = exact_side(p1)
        s2 = exact_side(p2)
        denom = s1 - s2
        if denom == 0:
            return p1
        t = s1 / denom
        # Clamp wild extrapolation when a sign flip claims a parallel/wrong edge crosses
        if t < -4:
            t = Fraction(-4)
        elif t > 5:
            t = Fraction(5)
        return (p1[0] + t * (p2[0] - p1[0]), p1[1] + t * (p2[1] - p1[1]))

    out: List[Tuple[Fraction, Fraction]] = []
    n = len(poly)
    for i in range(n):
        c_f = poly[i]
        n_f = poly[(i + 1) % n]
        c_q = (Fraction(c_f[0]), Fraction(c_f[1]))
        n_q = (Fraction(n_f[0]), Fraction(n_f[1]))
        in_c = orient_fn(ax, ay, bx, by, c_f[0], c_f[1]) >= 0
        in_n = orient_fn(ax, ay, bx, by, n_f[0], n_f[1]) >= 0
        if in_c and in_n:
            out.append(n_q)
        elif in_c and not in_n:
            out.append(exact_intersect(c_q, n_q))
        elif not in_c and in_n:
            out.append(exact_intersect(c_q, n_q))
            out.append(n_q)
    return out


def polygon_signed_area_exact(poly: Sequence[Tuple[Fraction, Fraction]]) -> Fraction:
    n = len(poly)
    if n < 3:
        return Fraction(0)
    acc = Fraction(0)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        acc += x1 * y2 - x2 * y1
    return acc / 2


def polygon_has_self_intersection_exact(poly: Sequence[Tuple[Fraction, Fraction]]) -> bool:
    """Exact rational proper segment intersection test for non-adjacent polygon edges."""
    # Remove consecutive duplicate vertices first
    clean: List[Tuple[Fraction, Fraction]] = []
    for pt in poly:
        if not clean or clean[-1] != pt:
            clean.append(pt)
    if len(clean) >= 2 and clean[0] == clean[-1]:
        clean.pop()
    n = len(clean)
    if n < 4:
        return False

    def o2(p: Tuple[Fraction, Fraction], q: Tuple[Fraction, Fraction], r: Tuple[Fraction, Fraction]) -> int:
        return sgn_frac((q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]))

    for i in range(n):
        a = clean[i]
        b = clean[(i + 1) % n]
        for j in range(i + 2, n):
            if i == 0 and j == n - 1:
                continue
            c = clean[j]
            d = clean[(j + 1) % n]
            o1 = o2(a, b, c)
            o2v = o2(a, b, d)
            o3 = o2(c, d, a)
            o4 = o2(c, d, b)
            if o1 * o2v < 0 and o3 * o4 < 0:
                return True
    return False


# ---------------------------------------------------------------------------
# Exact rational Sylvester inertia for symmetric K_T over Fraction
# ---------------------------------------------------------------------------

def truss_inertia_exact_q(matrix_q: Sequence[Sequence[Fraction]]) -> Tuple[int, int, int, int]:
    """Return (stability, n_pos, n_zero, n_neg) for symmetric rational matrix K_T.

    Uses exact Fraction symmetric congruence (independent from C11 integer Bareiss).
    stability: +1 (strictly SPD / stable), 0 (singular PSD / critical), -1 (buckling mode).
    """
    n = len(matrix_q)
    if n == 0:
        raise ValueError("Empty matrix in truss_inertia_exact_q")
    M = [[Fraction(matrix_q[i][j]) for j in range(n)] for i in range(n)]
    for i in range(n):
        if len(M[i]) != n:
            raise ValueError("Non-square matrix in truss_inertia_exact_q")
        for j in range(i + 1, n):
            if M[i][j] != M[j][i]:
                raise ValueError(f"Asymmetric matrix entry ({i},{j})")

    n_pos = 0
    n_zero = 0
    n_neg = 0

    for k in range(n):
        piv = -1
        for i in range(k, n):
            if M[i][i] != 0:
                piv = i
                break
        if piv == -1:
            p, q = -1, -1
            for i in range(k, n):
                for j in range(i + 1, n):
                    if M[i][j] != 0:
                        p, q = i, j
                        break
                if p != -1:
                    break
            if p == -1:
                n_zero += n - k
                break
            # Exact congruent row/col addition: row_p += row_q, col_p += col_q
            orig_pq = M[p][q]
            for r in range(k, n):
                if r == p:
                    continue
                M[p][r] = M[p][r] + M[q][r]
                M[r][p] = M[p][r]
            M[p][p] = 2 * orig_pq
            piv = p

        if piv != k:
            for r in range(k, n):
                M[k][r], M[piv][r] = M[piv][r], M[k][r]
            for r in range(k, n):
                M[r][k], M[r][piv] = M[r][piv], M[r][k]

        d_k = M[k][k]
        if d_k > 0:
            n_pos += 1
        elif d_k < 0:
            n_neg += 1
        else:
            n_zero += 1

        for i in range(k + 1, n):
            factor = M[i][k] / d_k
            for j in range(i, n):
                val = M[i][j] - factor * M[k][j]
                M[i][j] = val
                M[j][i] = val

    stability = -1 if n_neg > 0 else (0 if n_zero > 0 else 1)
    return (stability, n_pos, n_zero, n_neg)


def truss_inertia_exact_double(matrix_f: Sequence[Sequence[float]]) -> Tuple[int, int, int, int]:
    """Exact inertia of an IEEE-754 double symmetric matrix via exact Fraction decoding."""
    mq = [[Fraction(v) for v in row] for row in matrix_f]
    return truss_inertia_exact_q(mq)


# ---------------------------------------------------------------------------
# Exact integer-combinatorial statistical tests (zero scipy dependency)
# ---------------------------------------------------------------------------

def exact_mcnemar_one_sided_p(b_raw_err_guard_ok: int, c_raw_ok_guard_err: int) -> float:
    """Exact one-sided McNemar binomial p-value for H1: guard has fewer errors than raw."""
    n = b_raw_err_guard_ok + c_raw_ok_guard_err
    if n == 0:
        return 1.0
    # P(Bin(n, 0.5) <= c)
    num = sum(math.comb(n, k) for k in range(0, c_raw_ok_guard_err + 1))
    # Avoid float overflow for large n via exact log2 / scaling
    if n <= 1000:
        return num / float(1 << n)
    # Exact log10 computation for very large n
    log_p = math.log(num) - n * math.log(2.0)
    return math.exp(log_p) if log_p > -745.0 else 0.0


def exact_fisher_greater_p(a: int, b: int, c: int, d: int) -> float:
    """Exact one-sided Fisher's test P(X >= a) for 2x2 table [[a, b], [c, d]]."""
    r1 = a + b
    r2 = c + d
    c1 = a + c
    tot = r1 + r2
    denom = math.comb(tot, c1)
    hi = min(r1, c1)
    num = 0
    for x in range(a, hi + 1):
        rem = c1 - x
        if 0 <= rem <= r2:
            num += math.comb(r1, x) * math.comb(r2, rem)
    return num / float(denom) if denom > 0 else 1.0


def holm_bonferroni(p_values: Sequence[float]) -> List[float]:
    """Step-down Holm-Bonferroni family-wise error adjusted p-values."""
    m = len(p_values)
    indexed = sorted(enumerate(p_values), key=lambda kv: kv[1])
    adj = [0.0] * m
    running_max = 0.0
    for rank, (orig_idx, p) in enumerate(indexed):
        val = min(1.0, p * (m - rank))
        if val > running_max:
            running_max = val
        adj[orig_idx] = running_max
    return adj
