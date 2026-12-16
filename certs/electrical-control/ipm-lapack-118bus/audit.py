"""CPU measurements against the rational operators in exact.py."""
import importlib.util
import json
import os
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
os.environ["CUDA_VISIBLE_DEVICES"] = ""
os.environ["HF_HUB_OFFLINE"] = "1"

import numpy as np
import scipy
import scipy.linalg as la

spec = importlib.util.spec_from_file_location("exact", Path(__file__).with_name("exact.py"))
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)
check = ref.check


def dtype(p):
    return np.float64 if p == 53 else np.float32


def array(a, p):
    # Make the single rational-to-storage rounding explicit, including for half.
    return np.array(ref.store(a, p), dtype=dtype(p))


def chol(a):
    potrf = la.get_lapack_funcs("potrf", (a,))
    l, info = potrf(a, lower=1)
    check(info >= 0 and a.dtype == l.dtype, "POTRF arguments")
    return l if info == 0 else None


def wrapper(a):
    try:
        return la.cholesky(a, lower=True)
    except la.LinAlgError:
        return None


def eigen(a):
    w, _ = la.eigh(a, lower=True, driver="evd")
    check(w.dtype == a.dtype and np.all(np.isfinite(w)), "eigensystem")
    syevd = la.get_lapack_funcs("syevd", (a,))
    w2, _, info = syevd(a, lower=1, compute_v=1)
    check(info == 0 and np.array_equal(np.sign(w2), np.sign(w)), "EVD signs")
    return w


def inertia(d):
    # Evaluate signs on the returned blocks, with no numerical zero tolerance.
    pos = neg = i = 0
    while i < len(d):
        a = float(d[i, i])
        if i+1 < len(d) and d[i+1, i] != 0:
            b, c = float(d[i+1, i]), float(d[i+1, i+1])
            det = Q(a)*Q(c)-Q(b)**2
            if det < 0:
                pos += 1
                neg += 1
            else:
                pos += (1 + (det > 0)) * (a+c > 0)
                neg += (1 + (det > 0)) * (a+c < 0)
            i += 2
        else:
            pos += a > 0
            neg += a < 0
            i += 1
    return pos, neg


def factor(a):
    lu, d, perm = la.ldl(a, lower=True)
    check(d.dtype == a.dtype and np.all(np.isfinite(d)), "block diagonal")
    return lu[perm], d, perm


def solve_ldl(f, b):
    l, d, perm = f
    rhs = np.asarray(b, dtype=d.dtype)[perm]
    v = la.solve_triangular(l, rhs, lower=True, unit_diagonal=True)
    w = np.linalg.solve(d, v)
    z = la.solve_triangular(l, w, lower=True, unit_diagonal=True, trans="T")
    return z[np.argsort(perm)]


def refine(a, solve):
    truth = np.array([(-1)**i*(i+1) for i in range(len(a))], dtype=np.float64)
    target = array(a, 53)
    b = np.array([float(sum(x*int(v) for x, v in zip(row, truth))) for row in a])
    x = solve(b).astype(np.float64)

    def accurate():
        return bool(np.max(np.abs(truth-x)) <= 1e-5 * len(x))

    before = accurate()
    for _ in range(6):
        x += solve(b-target@x)
    check(np.isfinite(x).all(), "refinement")
    return before, accurate()


def score(c, prefix, pair):
    before, after = pair
    c[prefix+"tried"] += 1
    c[prefix+"initial"] += before
    c[prefix+"final"] += after
    c[prefix+"recovered"] += after and not before
    c[prefix+"lost"] += before and not after


def spd_panel(p):
    counts = Counter()
    groups = {}
    examples = {}
    for name, seed, level, a in ref.families(p):
        check(ref.pd(a), "intended SPD")
        stored = ref.store(a, p)
        same = ref.pd(stored)
        m = np.array(stored, dtype=dtype(p))
        l = chol(m)
        pot = l is not None
        w = float(eigen(m)[0])
        api = wrapper(m) is not None
        upper = la.get_lapack_funcs("potrf", (m,))(m, lower=0)[1] == 0
        guard = inertia(factor(m)[1]) == (len(a), 0)
        shift = 32*ref.power2(-p)*sum(a[i][i] for i in range(len(a)))
        b = array(ref.plus(a, ref.diag([shift]*len(a))), p)
        repaired = chol(b) is not None
        for c in (counts, groups.setdefault(name, Counter())):
            c["cases"] += 1
            c["storage_loss"] += not same
            c["wrapper_fail"] += not api
            c["wrapper_diff_lower"] += api != pot
            c["wrapper_diff_upper"] += api != upper
            c["wrapper_pass_negative"] += api and w < 0
            c["wrapper_fail_positive"] += not api and w > 0
            c["pot_fail"] += not pot
            c["evd_nonpositive"] += w <= 0
            c["negative"] += w < 0
            c["both_wrong"] += not pot and w <= 0
            c["pass_negative"] += pot and w < 0
            c["pass_zero"] += pot and w == 0
            c["fail_positive"] += not pot and w > 0
            c["stored_spd_pass_negative"] += same and pot and w < 0
            c["stored_spd_fail_positive"] += same and not pot and w > 0
            c["shift_fail"] += not repaired
            c["shift_recovered"] += not pot and repaired
            c["ldl_spd"] += guard
            c["ldl_rescued_pot"] += not pot and guard
            c["ldl_rescued_evd"] += w <= 0 and guard
            c["ldl_false_pass_stored"] += not same and guard
        if (pot and w < 0) or (not pot and w > 0):
            key = ("spd" if same else "lost") + ("_pass_negative" if pot else "_fail_positive")
            if key not in examples:
                examples[key] = dict(family=name, seed=seed, level=level, det=str(ref.det(stored)),
                                     minimum=w, ldl_spd=guard, matrix=m.tolist())
        if p == 24 and pot:
            def solve(b):
                return la.cho_solve((l, True), b.astype(np.float32))
            score(counts, "ir_", refine(a, solve))
    return dict(totals=counts, groups=groups, witnesses=examples)


def barrier_panel(p):
    e, slope = (13, Q(11, 16)) if p == 24 else (27, Q(13, 16))
    s = array(ref.ipm(2, ref.power2(-e), slope)[0], p)
    out = {"threshold": dict(slope=str(slope), pot_fail=chol(s) is None,
                             minimum=float(eigen(s)[0]))}
    for n in (2, 3):
        c = Counter()
        for i in ref.SEEDS:
            t = Q(37+2*i, 64)
            for extra in (0, 8, 16):
                mu = ref.power2(-e-extra)
                normal, k = ref.ipm(n, mu, t)
                _, shifted = ref.ipm(n, mu, t, mu/64, mu/64)
                c["cases"] += 1
                c["normal_fail"] += chol(array(normal, p)) is None
                c["raw_inertia"] += inertia(factor(array(k, p))[1]) == (n, 2*n)
                c["regularized_inertia"] += inertia(factor(array(shifted, p))[1]) == (n, 2*n)
                # Align the last n coordinates with the two orthogonal rows.
                r = ref.diag([1]*(3*n))
                r[2*n][2*n:2*n+2] = [t, 1]
                r[2*n+1][2*n:2*n+2] = [-1, t]
                base = ref.congruence(k, r)
                m = array(ref.congruence(shifted, r), p)
                f = factor(m)
                c["shift_inertia"] += inertia(f[1]) == (n, 2*n)
                w = eigen(m)
                c["shift_evd"] += bool(w[n*2-1] < 0 < w[n*2])
                if sum(inertia(f[1])) == 3*n:
                    pair = refine(base, lambda b: solve_ldl(f, b))
                    score(c, "ir_", pair)
                    c[f"accurate_at_{e+extra}"] += pair[1]
        out[str(n)] = c
    return out


def grid_decisions(g, r, j, p):
    h = ref.boundary(g, r, j)
    shift = ref.power2(-p)*max(h[i][i] for i in range(4))
    for key, matrix in (("raw", h), ("shift", ref.plus(h, ref.diag([shift]*4)))):
        m = array(matrix, p)
        yield key+"_pot", chol(m) is not None
        yield key+"_wrapper", wrapper(m) is not None
        yield key+"_evd", eigen(m)[0] > 0
    k = array(ref.augmented(g, r, j), p)
    # Only the positive Schur complement is suitable for Cholesky.
    rows = k[:2, 2:]
    schur = k[2:, 2:] - (rows.T @ rows)/k[0, 0]
    yield "scaled_schur_pot", chol(schur) is not None
    yield "scaled_schur_wrapper", wrapper(schur) is not None
    yield "scaled_schur_evd", eigen(schur)[0] > 0
    w = eigen(k)
    yield "scaled_kkt_evd", w[1] < 0 < w[2]
    yield "scaled_kkt_ldl", inertia(factor(k)[1]) == (4, 2)


def grid_panel():
    out = {}
    for _, null, g, p, q in ref.grids():
        for bits in ref.FORMATS:
            for branch in (False, True):
                group = ("null" if null else "ieee") + ("_branch" if branch else "_load")
                bucket = out.setdefault(group, {}).setdefault(str(bits), {})
                for i, c in enumerate(ref.OFFSETS):
                    for sign in (1, -1):
                        step = sign*c*ref.power2(-bits)
                        _, r, j = ref.state(p, q, step, branch)
                        for name, decision in grid_decisions(g, r, j, bits):
                            pair = bucket.setdefault(name, [[0]*len(ref.OFFSETS) for _ in range(2)])
                            if bool(decision) != (sign < 0):
                                pair[int(sign < 0)][i] += 1
    return out


def report():
    return {"scipy": scipy.__version__, "numpy": np.__version__,
            "spd": {str(p): spd_panel(p) for p in (24, 53)},
            "ipm": {str(p): barrier_panel(p) for p in (24, 53)},
            "grid": grid_panel()}


if __name__ == "__main__":
    print(json.dumps(report(), sort_keys=True, separators=(",", ":")))
