"""One-dimensional chiral chain with the unit cell (A_j, B_j)."""

from fractions import Fraction as F


def cases():
    for inputs in (
        (2, 1, 2, F(3, 2), F(8, 5)),
        (3, 2, 3, 1, 2),
        (1, 1, 2, F(3, 5), F(5, 8)),
        (1, 1, 4, F(1, 3), F(3, 8)),
        (1, 2, 1, 1, 1),
        (2, 3, 2, 1, 1),
        (F(3, 2), 4, 2, F(1, 2), F(1, 2)),
        (1, 2, 2, F(2, 5), F(5, 12)),
        (1, 2, 4, F(3, 32), F(1, 10)),
        (1, 2, 6, F(1, 64), F(1, 32)),
    ):
        yield "ssh", inputs
    for inputs in (
        (2, 1, 1, 2, 4),
        (F(5, 3), F(2, 3), 3, 4, 5),
        (5, 3, F(7, 5), F(11, 5), 6),
    ):
        yield "wall", inputs


def _count(x, limit):
    if x.denominator != 1 or not 1 <= x <= limit:
        raise ValueError("invalid SSH cell count")
    return int(x)


def _residual(bonds, psi, energy):
    result = [-energy * amplitude for amplitude in psi]
    for j, t in enumerate(bonds):
        result[j] += t * psi[j + 1]
        result[j + 1] += t * psi[j]
    return result


def _minors(bonds):
    """Leading principal determinants of xI-H in ascending powers of x."""
    minors = [[1], [0, 1]]
    for t in bonds:
        poly = [0, *minors[-1]]
        for i, a in enumerate(minors[-2]):
            poly[i] -= t * t * a
        minors.append(poly)
    return minors


def _evaluate(poly, x):
    y = 0
    for a in reversed(poly):
        y = y * x + a
    return y


def _sturm(minors, x):
    values = [_evaluate(p, x) for p in minors]
    signs = [value > 0 for value in values if value]
    return values[-1], sum(a != b for a, b in zip(signs, signs[1:]))


def _central_pair(v, bonds, n, lo, hi):
    minors = _minors(bonds)
    poly = minors[-1]
    if any(poly[1::2]) or poly[0] != (-v * v) ** n or not poly[0]:
        raise ValueError("chiral symmetry or determinant")
    p, a = _sturm(minors, lo)
    q, b = _sturm(minors, hi)
    result = [*poly[::2], p, a, q, b]
    if lo == hi:
        if p or a != n - 1:
            raise ValueError("incorrect inner energy")
        for energy in (lo, -lo):
            psi = [F(1)]
            for j, t in enumerate(bonds):
                back = bonds[j - 1] * psi[j - 1] if j else 0
                psi.append((energy * psi[j] - back) / t)
            if any(_residual(bonds, psi, energy)):
                raise ValueError("open-chain eigenvector")
            result.extend(psi)
    elif not p or not q or (a, b) != (n, n - 1):
        raise ValueError("failed to isolate the first positive energy")
    return result


def _edges(v, w, n, bonds, r):
    # Continue the last sample when checking each semi-infinite tail.
    left = [x for j in range(n) for x in (r ** j, 0)]
    right = left[::-1]
    leak = v * left[-2]
    for mode, end in ((left, -1), (right, 0)):
        error = _residual(bonds, mode, 0)
        if error[end] != leak:
            raise ValueError("incorrect open-end leakage")
        error[end] += w * r ** n
        if any(error):
            raise ValueError("semi-infinite zero mode")
    norm2 = 1 / (1 - r * r)
    result = [norm2, *left, *right, leak]
    for sign in (1, -1):
        trial = [a + sign * b for a, b in zip(left, right)]
        error = _residual(bonds, trial, sign * leak)
        if any(error) != (n > 1):
            raise ValueError("unexpected hybridization residual")
        result.extend(error)
    return result


def _chain(v, w, cells, lo, hi):
    n = _count(cells, 8)
    if min(v, w) <= 0 or not 0 < lo <= hi:
        raise ValueError("SSH parameters")
    h0, hpi = v + w, v - w
    parity = (h0 * hpi > 0) - (h0 * hpi < 0)
    winding = -1 if parity == 0 else (1 - parity) // 2
    r = -v / w
    if v + w * r or (abs(r) < 1) != (winding == 1):
        raise ValueError("compatibility root")
    bonds = [v, w] * (n - 1) + [v]
    result = [h0, hpi, parity, winding, 2 * abs(hpi), v * w, r]
    result.extend(_central_pair(v, bonds, n, lo, hi))
    if winding == 1:
        result.extend(_edges(v, w, n, bonds, r))
    return result


def _wall(vl, wl, vr, wr, cells):
    n = _count(cells, 12)
    if not (vl > wl > 0 and wr > vr > 0):
        raise ValueError("interface orientation")
    left, right = -wl / vl, -vr / wr
    if vl * left + wl or vr + wr * right:
        raise ValueError("zero-mode tail identity")
    norm2 = 1 / (1 - left ** 2) + right ** 2 / (1 - right ** 2)
    # Window A_{-n}, B_{-n}, ..., B_{n-1}, A_n ends on the occupied sublattice.
    psi = []
    for j in range(-n, n):
        psi.extend((left ** (-j) if j < 0 else right ** j, 0))
    psi.append(right ** n)
    error = _residual([vl, wl] * n + [vr, wr] * n, psi, 0)
    if psi[2 * n] != 1 or any(error):
        raise ValueError("Jackiw-Rebbi residual")
    return [left, right, norm2, *psi, *error]


def check(tag, args):
    if any(type(x) not in (int, F) for x in args) or len(args) != 5:
        raise ValueError("five exact inputs required")
    if tag == "ssh":
        return _chain(*map(F, args))
    if tag == "wall":
        return _wall(*map(F, args))
    raise ValueError("unknown chiral model")
