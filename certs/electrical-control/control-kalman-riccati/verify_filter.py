"""Check rational update identities and RTS marginals without importing a generator."""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import json
from operator import add, mul
from pathlib import Path


class Invalid(ValueError):
    pass


def require(ok, reason):
    if not ok:
        raise Invalid(reason)


@lru_cache(maxsize=2048)
def rational(value):
    require(type(value) is str, "rational string required")
    q = Fraction(value)
    require(str(q) == value, "noncanonical rational")
    return q


class Mat(tuple):
    """Immutable small matrix. Never truncate mismatched dimensions."""

    def __new__(cls, rows):
        result = super().__new__(cls, (tuple(row) for row in rows))
        require(result and result[0] and all(len(r) == len(result[0]) for r in result),
                "empty or ragged matrix")
        return result

    @property
    def T(self):
        return Mat(zip(*self))

    @lru_cache(maxsize=2048)
    def __matmul__(self, b):
        require(len(self[0]) == len(b), "product dimensions")
        cols = b.T
        return Mat([sum(map(mul, row, col)) for col in cols] for row in self)

    def __add__(self, b):
        require((len(self), len(self[0])) == (len(b), len(b[0])), "sum dimensions")
        return Mat(map(add, r, s) for r, s in zip(self, b))

    def __sub__(self, b):
        return self + Mat([-x for x in row] for row in b)

    def trace(self):
        return sum(self[i][i] for i in range(len(self)))

    def principal(self, indices):
        return Mat([self[i][j] for j in indices] for i in indices)


def read_matrix(raw):
    require(type(raw) is list and all(type(r) is list for r in raw), "matrix encoding")
    return Mat(map(rational, r) for r in raw)


def identity(n):
    return Mat([Fraction(i == j) for j in range(n)] for i in range(n))


def cofactor(a, i, j):
    if len(a) == 1:
        return Fraction(1)
    minor = Mat(row[:j] + row[j+1:] for k, row in enumerate(a) if i != k)
    return (-1)**(i+j) * det(minor)


@lru_cache(maxsize=4096)
def det(a):
    return sum(x * cofactor(a, 0, j) for j, x in enumerate(a[0]))


@lru_cache(maxsize=512)
def inv(a):
    value = det(a)
    require(value != 0, "singular matrix")
    result = Mat([cofactor(a, j, i)/value for j in range(len(a))] for i in range(len(a)))
    require(a @ result == identity(len(a)), "adjugate inverse")
    return result


def positive(a, label):
    require(a == a.T, label + " symmetry")
    leading = [det(a.principal(range(k))) for k in range(1, len(a)+1)]
    require(min(leading) > 0, label + " leading minors")
    return leading


def semidefinite(a, label):
    require(a == a.T, label + " symmetry")
    for k in range(1, len(a)+1):
        for idx in combinations(range(len(a)), k):
            require(det(a.principal(idx)) >= 0, f"{label} principal minor {idx}")


def joseph(p, h, r, gain):
    m = identity(len(p)) - gain @ h
    return m @ p @ m.T + gain @ r @ gain.T


def verify_update(rec, h, r):
    p, s, k, post = (rec[key] for key in ("P", "S", "K", "posterior"))
    positive(p, "prior")
    positive(r, "sensor noise")
    require(s == h @ p @ h.T + r, "innovation covariance")
    positive(s, "innovation")
    cross = p @ h.T
    require(k == cross @ inv(s) and k @ s == cross, "optimal gain")
    m = identity(len(p)) - k @ h
    require(m @ p == post, "standard update")
    require(p - cross @ inv(s) @ cross.T == post, "symmetric subtraction")
    require(joseph(p, h, r, k) == post, "Joseph update")
    minors = positive(post, "posterior")
    precision = inv(p) + h.T @ inv(r) @ h
    require(inv(post) == precision and precision @ post == identity(len(p)), "Woodbury")
    drop = p - post
    semidefinite(drop, "Loewner decrease")
    nontrivial = any(any(row) for row in h)
    require(drop.trace() > 0 if nontrivial else drop.trace() == 0, "trace decrease")

    # Coefficient of every cross term with an arbitrary gain perturbation.
    # The remaining quadratic coefficient is S, already proved positive.
    require(m @ p @ h.T == k @ r, "orthogonality")
    return minors, precision, drop.trace()


def verify_case(raw):
    fields = "P H R S K posterior precision delta perturbed"
    require(set(raw) == set(fields.split()) | {"leading", "trace_drop"}, "update schema")
    rec = {key: read_matrix(raw[key]) for key in fields.split()}
    p, h, r = rec["P"], rec["H"], rec["R"]
    minors, precision, drop = verify_update(rec, h, r)
    require(type(raw["leading"]) is list and minors == list(map(rational, raw["leading"])),
            "stored Sylvester minors")
    require(precision == rec["precision"], "stored precision")
    require(drop == rational(raw["trace_drop"]), "stored trace")
    d = rec["delta"]
    test = joseph(p, h, r, rec["K"] + d)
    require(test == rec["perturbed"], "perturbed gain")
    positive(test, "perturbed covariance")
    excess = test - rec["posterior"]
    require(excess == d @ rec["S"] @ d.T, "quadratic excess")
    semidefinite(excess, "gain penalty")
    changed = any(any(row) for row in d)
    require(excess.trace() > 0 if changed else excess.trace() == 0, "strict trace penalty")
    return len(p), len(r), changed, drop > 0


def inverse_by_ldl(a):
    """Factor the full trajectory precision, then form L^-T D^-1 L^-1."""
    size = len(a)
    lower = [list(row) for row in identity(size)]
    diag = []
    for j in range(size):
        for i in range(j, size):
            x = a[i][j] - sum(lower[i][k]*diag[k]*lower[j][k] for k in range(j))
            if i == j:
                require(x > 0, "joint precision pivot")
                diag.append(x)
            else:
                lower[i][j] = x / diag[j]
    left = [list(row) for row in identity(size)]
    for i in range(size):
        for j in range(i):
            left[i][j] = -sum(lower[i][k]*left[k][j] for k in range(j, i))
    result = Mat(left).T @ Mat([v/d for v in row] for d, row in zip(diag, left))
    require(a @ result == identity(size), "joint covariance residual")
    return result


def check_batch(a, q, h, r, steps):
    # Independent normal equations for the entire state sequence. Only
    # the initial prior, observations and plant enter this construction.
    n, count = len(a), len(steps)
    size = n * count
    j = [[Fraction(0)] * size for _ in range(size)]
    b = [Fraction(0)] * size

    def accumulate(t, u, block):
        for i, row in enumerate(block):
            for k, value in enumerate(row):
                j[t*n+i][u*n+k] += value

    w0 = inv(steps[0]["P"])
    accumulate(0, 0, w0)
    for i, row in enumerate(w0 @ steps[0]["x"]):
        b[i] += row[0]
    w, v = inv(q), h.T @ inv(r)
    for t, step in enumerate(steps):
        accumulate(t, t, v @ h)
        for i, row in enumerate(v @ step["z"]):
            b[t*n+i] += row[0]
        if t:
            accumulate(t-1, t-1, a.T @ w @ a)
            accumulate(t, t, w)
            off = Mat([-x for x in row] for row in w @ a)
            accumulate(t, t-1, off)
            accumulate(t-1, t, off.T)
    precision = Mat(j)
    joint = inverse_by_ldl(precision)
    means = Mat(row for step in steps for row in step["estimate"])
    require(precision @ means == Mat([x] for x in b), "batch posterior means")
    for t, step in enumerate(steps):
        block = joint.principal(range(t*n, (t+1)*n))
        require(block == step["smooth"], f"batch marginal at {t}")


def verify_track(raw):
    require(set(raw) == {"A", "Q", "H", "R", "steps"}, "trajectory schema")
    a, q, h, r = (read_matrix(raw[key]) for key in ("A", "Q", "H", "R"))
    positive(q, "process noise")
    steps = []
    fields = set("P x z residual filtered S K posterior estimate smooth".split())
    require(type(raw["steps"]) is list and len(raw["steps"]) >= 2, "short trajectory")
    for t, data in enumerate(raw["steps"]):
        final = t == len(raw["steps"])-1
        require(set(data) == fields | (set() if final else {"C"}), "step schema")
        step = {key: read_matrix(value) for key, value in data.items()}
        require(len(step["x"][0]) == 1, "expected column state")
        steps.append(step)

    for t, step in enumerate(steps):
        p, f, smooth = step["P"], step["posterior"], step["smooth"]
        if t:
            prev = steps[t-1]
            require(step["x"] == a @ prev["filtered"], "mean prediction")
            require(p == a @ prev["posterior"] @ a.T + q, "covariance prediction")
        require(step["z"] - h @ step["x"] == step["residual"], "innovation")
        require(step["x"] + step["K"] @ step["residual"] == step["filtered"], "mean update")
        if t == len(steps)-1:
            require(smooth == f and step["estimate"] == step["filtered"], "RTS endpoint")
        else:
            # These trajectories all have informative future measurements.
            require(f.trace() > smooth.trace(), "expected a strict trace drop here")
            nxt, c = steps[t+1], step["C"]
            require(c @ nxt["P"] == f @ a.T, "RTS gain")
            require(f - smooth == c @ (nxt["P"] - nxt["smooth"]) @ c.T, "RTS covariance")
            require(step["filtered"] - step["estimate"] ==
                    c @ (nxt["x"] - nxt["estimate"]), "RTS mean")
        verify_update(step, h, r)
        positive(smooth, "smoothed")
        semidefinite(f - smooth, "smoothing decrease")
        semidefinite(p - smooth, "total decrease")
    check_batch(a, q, h, r, steps)
    return len(a), len(steps)


def must_fail(test, *args):
    try:
        test(*args)
    except Invalid:
        return 1
    raise RuntimeError(f"{test.__name__} accepted a corrupted certificate")


def alterations(value):
    """Change exactly one rational, including off-diagonal entries."""
    if type(value) is list:
        for i, entry in enumerate(value):
            for changed in alterations(entry):
                yield [*value[:i], changed, *value[i+1:]]
    else:
        yield str(rational(value) + 1)


def corrupt_fields(record, test):
    return sum(must_fail(test, dict(record, **{key: bad}))
               for key, value in record.items() for bad in alterations(value))


def records(name):
    path = Path(__file__).resolve().parent / "data" / f"{name}.jsonl"
    for line in path.read_bytes().splitlines(keepends=True):
        raw = json.loads(line)
        require(line == (json.dumps(raw, sort_keys=True, separators=(",", ":")) + "\n").encode(),
                "noncanonical JSON")
        yield raw


def main():
    updates, tracks = list(records("filter")), list(records("rts"))
    coverage = [verify_case(case) for case in updates]
    require(len(updates) == 20 and {(n, m) for n, m, _, _ in coverage} ==
            {(n, m) for n in range(1, 5) for m in range(1, 5)}, "update coverage")
    require(sum(changed for _, _, changed, _ in coverage) == 19 and
            sum(drop for _, _, _, drop in coverage) == 19, "equality cases")
    require([verify_track(track) for track in tracks] == [(2, 7), (3, 6), (4, 5)],
            "RTS coverage")

    faults = sum(corrupt_fields(case, verify_case) for case in updates)
    for track in tracks:
        steps = track["steps"]
        plant = {k: v for k, v in track.items() if k != "steps"}
        faults += corrupt_fields(plant, lambda bad: verify_track(dict(bad, steps=steps)))
        for t, step in enumerate(steps):
            def replace(bad, index=t):
                changed = [*steps[:index], bad, *steps[index+1:]]
                verify_track(dict(plant, steps=changed))

            faults += corrupt_fields(step, replace)

    faults += must_fail(verify_case, dict(updates[0], leading=updates[0]["leading"][0]))
    # Nonnegative leading minors alone cannot establish semidefiniteness.
    faults += must_fail(semidefinite, Mat([[0, 0], [0, -1]]), "negative trailing minor")
    faults += must_fail(positive, Mat([[1, 1], [1, 1]]), "singular")
    faults += must_fail(positive, Mat([[2, 0], [1, 2]]), "asymmetric")
    print(f"filter PASS updates={len(updates)} trajectories={len(tracks)} "
          f"RTS_steps={sum(len(t['steps']) for t in tracks)} mutations_rejected={faults}")


if __name__ == "__main__":
    main()
