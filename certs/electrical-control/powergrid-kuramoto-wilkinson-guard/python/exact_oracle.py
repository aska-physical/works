"""Zero-float exact rational linear algebra oracle (independent of C11 Bareiss).

Uses Python's exact arbitrary-precision ``fractions.Fraction`` and ``int`` types
to provide an independent reference implementation with zero shared code with the
ISO C11 fraction-free Bareiss engine:
  - ``exact_det_q`` / ``exact_det_sign_q``: exact Fraction LU with partial pivoting.
  - ``exact_sym_inertia_q``: exact Fraction symmetric congruence diagonalization
    with 1x1 diagonal pivots and 2x2 hyperbolic Bunch-Kaufman blocks.
  - ``exact_schur_haynsworth_q``: exact Gauss-Jordan block inversion for
    J_R = C - B^T A^{-1} B, checking both Haynsworth inertia additivity and
    exact Schur determinant factorization.
  - ``exact_sym_shift_class_q``: exact stability classification of H + (a_num/a_den) I.
  - ``clear_global_lcm`` and ``clear_dyadic_congruence``: exact integer clearing
    comparing unscaled global-LCM scaling vs dyadic diagonal congruence D M D.
"""

from __future__ import annotations

from fractions import Fraction
import math
from typing import Iterable, List, Sequence, Tuple


class ExactOracleError(ValueError):
    """Raised on malformed input dimensions, asymmetry, or singular pivot blocks."""


def _to_fraction_matrix(
    mat: Sequence[Sequence[int | Fraction]],
) -> List[List[Fraction]]:
    n = len(mat)
    if n == 0:
        raise ExactOracleError("Matrix must be non-empty.")
    out: List[List[Fraction]] = []
    for row in mat:
        if len(row) != n:
            raise ExactOracleError("Matrix must be square.")
        out.append([v if isinstance(v, Fraction) else Fraction(int(v)) for v in row])
    return out


def _check_symmetric(mat: Sequence[Sequence[Fraction]]) -> None:
    n = len(mat)
    for i in range(n):
        for j in range(i + 1, n):
            if mat[i][j] != mat[j][i]:
                raise ExactOracleError(
                    f"Matrix is not symmetric at ({i}, {j}): {mat[i][j]} != {mat[j][i]}"
                )


def exact_det_q(mat: Sequence[Sequence[int | Fraction]]) -> Fraction:
    """Compute the exact rational determinant via Fraction Gaussian elimination."""
    A = _to_fraction_matrix(mat)
    n = len(A)
    sign = 1
    det = Fraction(1)
    for k in range(n):
        piv = -1
        for i in range(k, n):
            if A[i][k] != 0:
                piv = i
                break
        if piv < 0:
            return Fraction(0)
        if piv != k:
            A[k], A[piv] = A[piv], A[k]
            sign = -sign
        diag = A[k][k]
        det *= diag
        for i in range(k + 1, n):
            if A[i][k] == 0:
                continue
            mult = A[i][k] / diag
            A[i][k] = Fraction(0)
            row_k = A[k]
            row_i = A[i]
            for j in range(k + 1, n):
                if row_k[j] != 0:
                    row_i[j] -= mult * row_k[j]
    return det if sign > 0 else -det


def exact_det_sign_q(mat: Sequence[Sequence[int | Fraction]]) -> int:
    """Return exact determinant sign in {-1, 0, +1}."""
    d = exact_det_q(mat)
    if d > 0:
        return 1
    if d < 0:
        return -1
    return 0


def exact_sym_inertia_q(
    mat: Sequence[Sequence[int | Fraction]],
) -> Tuple[int, int, int]:
    """Return exact Sylvester inertia (n_pos, n_zero, n_neg) of a symmetric matrix.

    Uses exact rational congruence elimination:
      - 1x1 pivot when any active diagonal entry A[p][p] != 0;
      - 2x2 hyperbolic Bunch-Kaufman block [[0, b], [b, 0]] (b != 0) when all
        active diagonal entries vanish, which contributes exactly (1, 0, 1) to
        the inertia and eliminates two rows/columns simultaneously.
    """
    A = _to_fraction_matrix(mat)
    _check_symmetric(A)
    n = len(A)
    pos = 0
    zero = 0
    neg = 0
    k = 0

    while k < n:
        # 1. Search for a nonzero diagonal pivot in [k..n-1].
        piv = -1
        for i in range(k, n):
            if A[i][i] != 0:
                piv = i
                break
        if piv >= 0:
            if piv != k:
                A[k], A[piv] = A[piv], A[k]
                for r in range(n):
                    A[r][k], A[r][piv] = A[r][piv], A[r][k]
            d = A[k][k]
            if d > 0:
                pos += 1
            else:
                neg += 1
            row_k_tail = [A[k][j] for j in range(n)]
            for i in range(k + 1, n):
                aik = row_k_tail[i]
                if aik == 0:
                    continue
                mult = aik / d
                A[i][k] = Fraction(0)
                A[k][i] = Fraction(0)
                for j in range(i, n):
                    akj = row_k_tail[j]
                    if akj != 0:
                        val = A[i][j] - mult * akj
                        A[i][j] = val
                        A[j][i] = val
            k += 1
            continue

        # 2. All active diagonals are zero; search for a nonzero off-diagonal entry.
        off_p = -1
        off_q = -1
        for i in range(k, n):
            for j in range(i + 1, n):
                if A[i][j] != 0:
                    off_p = i
                    off_q = j
                    break
            if off_p >= 0:
                break

        if off_p < 0:
            zero += n - k
            break

        # Move (off_p, off_q) into positions (k, k+1) by symmetric permutation.
        if off_p != k:
            A[k], A[off_p] = A[off_p], A[k]
            for r in range(n):
                A[r][k], A[r][off_p] = A[r][off_p], A[r][k]
            if off_q == k:
                off_q = off_p
        if off_q != k + 1:
            A[k + 1], A[off_q] = A[off_q], A[k + 1]
            for r in range(n):
                A[r][k + 1], A[r][off_q] = A[r][off_q], A[r][k + 1]

        # Leading 2x2 block is [[0, b], [b, 0]] with inverse [[0, 1/b], [1/b, 0]].
        b = A[k][k + 1]
        pos += 1
        neg += 1
        u_vec = [A[r][k] for r in range(n)]
        v_vec = [A[r][k + 1] for r in range(n)]
        for i in range(k + 2, n):
            u_i = u_vec[i]
            v_i = v_vec[i]
            A[i][k] = Fraction(0)
            A[k][i] = Fraction(0)
            A[i][k + 1] = Fraction(0)
            A[k + 1][i] = Fraction(0)
            if u_i == 0 and v_i == 0:
                continue
            for j in range(i, n):
                u_j = u_vec[j]
                v_j = v_vec[j]
                # [u_i, v_i] * [[0, 1/b], [1/b, 0]] * [u_j, v_j]^T = (u_i*v_j + v_i*u_j)/b
                corr = (u_i * v_j + v_i * u_j) / b
                if corr != 0:
                    val = A[i][j] - corr
                    A[i][j] = val
                    A[j][i] = val
        k += 2

    return (pos, zero, neg)


def exact_sym_pd_class_q(mat: Sequence[Sequence[int | Fraction]]) -> int:
    """Classify symmetric matrix: +1 (strict PD), 0 (singular PSD), -1 (indefinite/NSD)."""
    pos, zero, neg = exact_sym_inertia_q(mat)
    if neg > 0:
        return -1
    if zero > 0:
        return 0
    return 1


def exact_sym_shift_class_q(
    mat: Sequence[Sequence[int | Fraction]],
    a_num: int,
    a_den: int,
) -> Tuple[int, Tuple[int, int, int]]:
    """Classify H_a = H + (a_num / a_den) * I via exact rational inertia."""
    if a_den <= 0:
        raise ExactOracleError("Shift denominator a_den must be strictly positive.")
    A = _to_fraction_matrix(mat)
    _check_symmetric(A)
    shift = Fraction(int(a_num), int(a_den))
    n = len(A)
    for i in range(n):
        A[i][i] += shift
    inertia = exact_sym_inertia_q(A)
    pos, zero, neg = inertia
    cls = -1 if neg > 0 else (0 if zero > 0 else 1)
    return cls, inertia


def _exact_solve_matrix_q(
    A_in: Sequence[Sequence[Fraction]],
    B_in: Sequence[Sequence[Fraction]],
) -> List[List[Fraction]]:
    """Solve A X = B exactly via Gauss-Jordan elimination over Q."""
    n = len(A_in)
    m = len(B_in[0]) if B_in else 0
    aug = [list(A_in[i]) + list(B_in[i]) for i in range(n)]
    for k in range(n):
        piv = -1
        for i in range(k, n):
            if aug[i][k] != 0:
                piv = i
                break
        if piv < 0:
            raise ExactOracleError("Leading block A is singular; Schur complement undefined.")
        if piv != k:
            aug[k], aug[piv] = aug[piv], aug[k]
        diag = aug[k][k]
        row_k = aug[k]
        for j in range(k, n + m):
            row_k[j] /= diag
        for i in range(n):
            if i == k:
                continue
            factor = aug[i][k]
            if factor == 0:
                continue
            row_i = aug[i]
            row_i[k] = Fraction(0)
            for j in range(k + 1, n + m):
                if row_k[j] != 0:
                    row_i[j] -= factor * row_k[j]
    return [aug[i][n:] for i in range(n)]


def exact_schur_complement_q(
    mat: Sequence[Sequence[int | Fraction]],
    n1: int,
    n2: int,
) -> List[List[Fraction]]:
    """Compute exact Kron / Schur complement J_R = C - B_21 A^{-1} B_12 over Q."""
    M = _to_fraction_matrix(mat)
    n = len(M)
    if n1 <= 0 or n2 <= 0 or n1 + n2 != n:
        raise ExactOracleError(f"Invalid block partition ({n1}, {n2}) for {n}x{n} matrix.")
    A = [[M[i][j] for j in range(n1)] for i in range(n1)]
    B12 = [[M[i][n1 + j] for j in range(n2)] for i in range(n1)]
    B21 = [[M[n1 + i][j] for j in range(n1)] for i in range(n2)]
    C = [[M[n1 + i][n1 + j] for j in range(n2)] for i in range(n2)]
    X = _exact_solve_matrix_q(A, B12)
    JR: List[List[Fraction]] = []
    for i in range(n2):
        row: List[Fraction] = []
        for j in range(n2):
            acc = C[i][j]
            for k in range(n1):
                acc -= B21[i][k] * X[k][j]
            row.append(acc)
        JR.append(row)
    return JR


def exact_schur_haynsworth_q(
    mat: Sequence[Sequence[int | Fraction]],
    n1: int,
    n2: int,
) -> Tuple[Tuple[int, int, int], Tuple[int, int, int], Tuple[int, int, int], bool, bool]:
    """Verify Haynsworth inertia additivity and Schur determinant identity over Q.

    Returns ``(in_full, in_top, in_schur, haynsworth_ok, schur_det_ok)``.
    """
    M = _to_fraction_matrix(mat)
    _check_symmetric(M)
    n = len(M)
    if n1 <= 0 or n2 <= 0 or n1 + n2 != n:
        raise ExactOracleError(f"Invalid block partition ({n1}, {n2}) for {n}x{n} matrix.")
    A = [[M[i][j] for j in range(n1)] for i in range(n1)]
    JR = exact_schur_complement_q(M, n1, n2)
    in_full = exact_sym_inertia_q(M)
    in_top = exact_sym_inertia_q(A)
    in_schur = exact_sym_inertia_q(JR)
    haynsworth_ok = (
        in_full[0] == in_top[0] + in_schur[0]
        and in_full[1] == in_top[1] + in_schur[1]
        and in_full[2] == in_top[2] + in_schur[2]
    )
    det_full = exact_det_q(M)
    det_top = exact_det_q(A)
    det_schur = exact_det_q(JR)
    schur_det_ok = det_full == det_top * det_schur
    return in_full, in_top, in_schur, haynsworth_ok, schur_det_ok


def _lcm_many(values: Iterable[int]) -> int:
    acc = 1
    for v in values:
        iv = abs(int(v))
        if iv > 1:
            acc = math.lcm(acc, iv)
    return acc


def _v2_int(x: int) -> int:
    """Return 2-adic valuation v_2(x) for nonzero integer x."""
    ax = abs(x)
    if ax == 0:
        return 0
    return (ax & -ax).bit_length() - 1


def clear_global_lcm(
    qmat: Sequence[Sequence[Fraction]],
) -> Tuple[List[List[int]], int]:
    """Clear denominators of a rational matrix by global scalar LCM."""
    M = _to_fraction_matrix(qmat)
    n = len(M)
    denoms = [M[i][j].denominator for i in range(n) for j in range(n)]
    L = _lcm_many(denoms)
    out = [[int(M[i][j] * L) for j in range(n)] for i in range(n)]
    return out, L


def clear_dyadic_congruence(
    qmat: Sequence[Sequence[Fraction]],
) -> Tuple[List[List[int]], List[int]]:
    """Clear a dyadic-denominator rational matrix via D M D with D = diag(2^{e_i}).

    For a matrix whose denominators are powers of two (or after stripping any shared
    odd denominator), computes minimal integer exponents ``e_i`` (which may be
    negative to strip redundant trailing binary zeros on stiff high-voltage buses!)
    such that ``2^{e_i + e_j} M_{ij}`` is an exact integer for every ``(i, j)``.
    Because ``D`` is strictly positive diagonal, ``D M D`` preserves both exact
    determinant sign and exact symmetric Sylvester inertia identically.
    """
    M = _to_fraction_matrix(qmat)
    n = len(M)
    # First clear any non-dyadic odd denominator factor globally so odd primes remain integral.
    odd_denoms: List[int] = []
    for i in range(n):
        for j in range(n):
            d = M[i][j].denominator
            d_odd = d >> _v2_int(d)
            if d_odd > 1:
                odd_denoms.append(d_odd)
    odd_lcm = _lcm_many(odd_denoms)

    # Now every entry of M_odd = odd_lcm * M has denominator a pure power of 2.
    # For each nonzero entry, compute its signed 2-adic valuation v_2(num) - v_2(den).
    # We need e_i + e_j + v_2(M_odd[i][j]) >= 0 for all nonzero (i, j), minimizing sum e_i.
    M_odd = [[M[i][j] * odd_lcm for j in range(n)] for i in range(n)]
    v2_mat: List[List[int | None]] = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            val = M_odd[i][j]
            if val != 0:
                v2_mat[i][j] = _v2_int(val.numerator) - _v2_int(val.denominator)

    # Compute tight minimal integer exponents e_i:
    # Step 1: lower bound from diagonal entries: 2*e_i + v2(i,i) >= 0 => e_i >= ceil(-v2(i,i)/2).
    # Step 2: iteratively relax off-diagonal constraints e_i + e_j >= -v2(i,j) while
    #         equilibrating each bus to its own dyadic scale.
    e: List[int] = [0] * n
    for i in range(n):
        row_vals: List[int] = []
        vd = v2_mat[i][i]
        if vd is not None:
            # ceil(-vd / 2) = -floor(vd / 2)
            e[i] = -(vd // 2)
        else:
            for j in range(n):
                if v2_mat[i][j] is not None:
                    row_vals.append(v2_mat[i][j])
                if v2_mat[j][i] is not None:
                    row_vals.append(v2_mat[j][i])
            if row_vals:
                e[i] = -(min(row_vals) // 2)

    # Enforce e_i + e_j + v2(i,j) >= 0 for all nonzero entries (i, j).
    for _ in range(4 * n + 8):
        changed = False
        for i in range(n):
            for j in range(n):
                vij = v2_mat[i][j]
                if vij is None:
                    continue
                deficit = -(e[i] + e[j] + vij)
                if deficit > 0:
                    if i == j:
                        e[i] += (deficit + 1) // 2
                    else:
                        half = deficit // 2
                        rem = deficit - half
                        e[i] += rem
                        e[j] += half
                    changed = True
        if not changed:
            break

    # Greedy single-coordinate reduction pass while preserving integrality.
    for _ in range(2 * n):
        reduced = False
        for i in range(n):
            max_drop: int | None = None
            vd = v2_mat[i][i]
            if vd is not None:
                slack_d = (2 * e[i] + vd) // 2
                max_drop = slack_d
            for j in range(n):
                if j == i:
                    continue
                for vij in (v2_mat[i][j], v2_mat[j][i]):
                    if vij is not None:
                        slack = e[i] + e[j] + vij
                        if max_drop is None or slack < max_drop:
                            max_drop = slack
            if max_drop is not None and max_drop > 0:
                e[i] -= max_drop
                reduced = True
        if not reduced:
            break

    out: List[List[int]] = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            val = M_odd[i][j]
            if val == 0:
                out[i][j] = 0
                continue
            shift = e[i] + e[j]
            scaled = val * Fraction(1 << shift, 1) if shift >= 0 else val / Fraction(1 << (-shift), 1)
            if scaled.denominator != 1:
                raise ExactOracleError("Internal dyadic clearing failure: non-integer result.")
            out[i][j] = int(scaled.numerator)
    return out, e
