"""Build single-input regulator and observer certificates. Write JSON Lines to stdout."""

import json
from fractions import Fraction as F
from math import gcd, lcm


def identity(n):
    return [[F(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return [list(row) for row in zip(*a)]


def product(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def combine(a, b, scale=1):
    return [[x + scale * y for x, y in zip(u, v)] for u, v in zip(a, b)]


def eliminate(a):
    """Gauss-Jordan elimination on [a | I] gives both determinant and inverse."""
    n = len(a)
    aug = [list(map(F, row)) + eye for row, eye in zip(a, identity(n))]
    det = F(1)
    for k in range(n):
        pivot = next((i for i in range(k, n) if aug[i][k]), None)
        if pivot is None:
            return F(0), None
        if pivot != k:
            aug[k], aug[pivot] = aug[pivot], aug[k]
            det = -det
        det *= aug[k][k]
        aug[k] = [v / aug[k][k] for v in aug[k]]
        for i in range(n):
            if i != k:
                aug[i] = [v - aug[i][k] * w for v, w in zip(aug[i], aug[k])]
    return det, [row[n:] for row in aug]


def inverse(a):
    det, result = eliminate(a)
    if not det:
        raise ValueError("singular synthesis matrix")
    return result


def schur(a):
    """Interpolate det((1+s)I - (1-s)A) at 0, 1 and -1 plus its leading term."""
    n = len(a)
    const = eliminate(combine(identity(n), a, -1))[0]
    leading = eliminate(combine(identity(n), a))[0]
    at_minus_one = (-2) ** n * eliminate(a)[0]
    odd = (2**n - at_minus_one) / 2
    if n == 2:
        coeff = [const, odd, leading]
    else:
        coeff = [const, odd - leading, 2**n - odd - const, leading]
    scale = lcm(*(v.denominator for v in coeff))
    ints = [int(v * scale) for v in coeff]
    return [v // gcd(*ints) for v in ints]


def feedback(a, b, r, append_stable):
    # v_i = A^(-i) B. The weights telescope to
    # X + BB^T/R - A X A^T = sum_{i=0}^n v_i v_i^T / ((n+1)R).
    # Reachability makes this positive definite, so inversion gives Q > 0.
    n = len(a)
    inv_a = inverse(a)
    x = [[F(0)] * n for _ in a]
    v = b
    for i in range(n):
        v = product(inv_a, v)
        x = combine(x, product(v, transpose(v)), F(n - i, n + 1) / r)
    p = inverse(x)
    middle = inverse(combine(x, product(b, transpose(b)), 1 / r))
    q = combine(p, product(transpose(a), product(middle, a)), -1)
    k = [v / r for v in product(transpose(b), product(middle, a))[0]]
    if append_stable:
        # Unactuated scalar state with value one and autonomous factor 2/3.
        p = extend(p, 1)
        q = extend(q, F(5, 9))
        k.append(0)
    return p, q, k


def observer(a, c):
    # Place all observer poles at zero by solving O v = e_n, then L = A^n v.
    obs = []
    power = identity(len(a))
    for _ in a:
        obs.append(product([c], power)[0])
        power = product(power, a)
    return [row[-1] for row in product(power, inverse(obs))]


def extend(a, d):
    return [row + [0] for row in a] + [[0] * len(a) + [d]]


def encode(values):
    if isinstance(values, list):
        return [encode(v) for v in values]
    return str(values)


def emit(name, a, b, c, r, left=None, right=None, pole=None, stable=False):
    n = len(a)
    rec = dict(name=name, A=encode(a), B=encode(b), C=encode(c),
               reachable=n - int(stable or left is not None),
               observable=n - int(stable or right is not None))
    core = [row[:-1] for row in a[:-1]] if stable else a
    if left is None:
        p, q, k = feedback(core, transpose([b[:len(core)]]), r, stable)
        closed = combine(a, product(transpose([b]), [k]), -1)
        rec.update(P=encode(p), Q=encode(q), R=str(r), K=encode(k), feedback=schur(closed))
    else:
        rec["unforced"] = dict(pole=str(pole), left=encode(left))
    if right is None:
        gain = observer(core, c[:len(core)]) + ([0] if stable else [])
        error = combine(a, product(transpose([gain]), [c]), -1)
        rec.update(L=encode(gain), observer=schur(error))
    else:
        rec["unseen"] = dict(pole=str(pole), right=encode(right))
    print(json.dumps(rec, sort_keys=True, separators=(",", ":")))


def main():
    for t in (F(1, 2), F(1)):
        # Constant acceleration and constant jerk over a sample of length t.
        r = 1 + t / 2
        a = [[1, t], [0, 1]]
        b = [t*t/2, t]
        emit(f"acceleration-{t}", a, b, [1, 0], r)
        emit(f"jerk-{t}", [[1, t, t*t/2], [0, 1, t], [0, 0, 1]],
             [t**3/6, t*t/2, t], [1, 0, 0], r)
        # Implicit midpoint step for the forced unit-frequency oscillator.
        d = 4 + t*t
        cosine, sine = (4 - t*t) / d, 4*t / d
        emit(f"oscillator-{t}", [[cosine, sine], [-sine, cosine]], [1-cosine, sine],
             [1, 0], r)
    base = [[1, 1], [0, 1]]
    force = [F(1, 2), 1]
    emit("stable-hidden", extend(base, F(2, 3)), force + [0], [1, 0, 0], F(1), stable=True)
    e = [0, 0, 1]
    pole = F(5, 4)
    for label, u, y in (("unforced", 0, 1), ("unseen", 1, 0), ("both", 0, 0)):
        emit(f"unstable-{label}", extend(base, pole), force + [u], [1, 0, y], F(1),
             left=None if u else e, right=None if y else e, pole=pole)
    emit("neutral-both", base, [1, 0], [0, 1], F(1), left=[0, 1], right=[1, 0], pole=1)


if __name__ == "__main__":
    main()
