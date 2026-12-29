"""Rational reference calculations. No array or solver dependencies."""
import hashlib
import json
from collections import Counter
from fractions import Fraction as Q
from math import isqrt, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
FORMATS = (11, 24, 53)
OFFSETS = (Q(1, 16), Q(1, 4), Q(1), Q(4), Q(16))
SEEDS = range(24)
TERMINALS = (69, 77, 80)


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def diag(xs):
    return [[Q(x) if i == j else Q(0) for j in range(len(xs))]
            for i, x in enumerate(xs)]


def tr(a):
    return [list(col) for col in zip(*a, strict=True)]


def mul(a, b):
    return [[sum(x*y for x, y in zip(row, col, strict=True))
             for col in tr(b)] for row in a]


def congruence(a, t):
    return mul(tr(t), mul(a, t))


def plus(a, b):
    return [[x+y for x, y in zip(r, s, strict=True)]
            for r, s in zip(a, b, strict=True)]


def block(a, b, d):
    return [r+s for r, s in zip(a, b, strict=True)] + [
        r+s for r, s in zip(tr(b), d, strict=True)]


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in a[1:]])
               for i, x in enumerate(a[0]) if x)


def pd(a):
    check(a == tr(a), "symmetry")
    return all(det([r[:k] for r in a[:k]]) > 0 for k in range(1, len(a)+1))


def power2(e):
    return Q(2)**e


def rounded(x, p):
    """Nearest even, including subnormals. Inputs must stay in range."""
    if not x:
        return Q(0)
    v = abs(Q(x))
    e = v.numerator.bit_length() - v.denominator.bit_length()
    e -= v < power2(e)
    emin = {11: -14, 24: -126, 53: -1022}[p]
    tick = power2(max(e, emin) + 1 - p)
    y = round(v/tick)*tick
    check(y < power2(2-emin), "overflow")
    return y if x > 0 else -y


def store(a, p):
    return [[rounded(x, p) for x in r] for r in a]


def connected(rows):
    seen = {1}
    while True:
        n = len(seen)
        for a, b, _ in rows:
            if a in seen or b in seen:
                seen.update((a, b))
        if len(seen) == n:
            return n == 118


def network(seed, null):
    rows = json.loads((HERE / "branches.json").read_text())
    check(len(rows) == 186 and all(x > 0 for _, _, x in rows), "lines")
    if not null:
        return rows
    old = Counter(i for r in rows for i in r[:2])
    # Degree-preserving endpoint switches, leaving the reactance list intact.
    swaps = 0
    for attempt in range(2000):
        v = hashlib.sha256(f"{seed}/{attempt}".encode()).digest()
        i, j = (int.from_bytes(v[t:t+4], 'big') % len(rows) for t in (0, 4))
        a, b, _ = rows[i]
        c, d, _ = rows[j]
        if len({a, b, c, d}) != 4:
            continue
        rows[i][1], rows[j][1] = d, b
        swaps += 1
        if swaps >= 186 and connected(rows):
            break
    check(swaps >= 186 and connected(rows), "connected null")
    check(old == Counter(i for r in rows for i in r[:2]), "degree sequence")
    return rows


def kron(rows):
    adj = {i: {} for i in range(1, 119)}

    def link(i, j, b):
        adj[i][j] = adj[j][i] = adj[i].get(j, 0) + b

    for i, j, x in rows:
        link(i, j, Q(100000, x))
    for _ in range(115):
        i = min((k for k in adj if k not in TERMINALS), key=lambda k: (len(adj[k]), k))
        nbr = list(adj.pop(i).items())
        pivot = sum(b for _, b in nbr)
        check(pivot > 0, "disconnected interior")
        for k, (j, b) in enumerate(nbr):
            del adj[j][i]
            for l, c in nbr[:k]:
                link(j, l, b*c/pivot)
    s, a, b = TERMINALS
    g = adj[s].get(a, 0), adj[s].get(b, 0), adj[a].get(b, 0)
    check(min(g) > 0, "missing terminal link")
    return g


def grids():
    base = kron(network(0, False))
    for seed in SEEDS:
        t = Q(65+seed, 100)
        for null in (False, True):
            g = kron(network(seed, True)) if null else base
            yield seed, null, g, t/2, (1-t*t)/4


def scaled(a, c):
    return [[x*c for x in row] for row in a]


def state(p, q, step, branch):
    if branch:
        k = 1 + step
        load = (2*k-4*q)/(k*k+4*p*p)
        s = 1-k*load
    else:
        load = 1 + step
        s = 1-4*q*load-4*p*p*load*load
    x, y = (1+s)/2, -p*load
    r = x*x + y*y
    j = [[x, y], [y, 2*r-x]]
    check(det(j) == r*s and x > 0, "log Jacobian")
    check((s > 0) == (step < 0) and (s == 0) == (step == 0), "side")
    if branch or not step:
        check(r-x == -q*load and load <= 1, "reactive balance")
    else:
        check((load < 1) == (s > 0), "solvability")
    return load, r, j


def boundary(g, r, j):
    a, b, h = g
    d = diag([h*r]*2)
    return block(plus(scaled(j, a), d), scaled(d, -1), plus(scaled(j, b), d))


def augmented(g, r, j):
    a, b, h = g
    u = [[1/a, 0, -1/b, 0], [0, 1/a, 0, -1/b]]
    c = block(scaled(j, 1/a), diag([0, 0]), scaled(j, 1/b))
    return block(diag([-1/(h*r)]*2), u, c)


def grid_certificate():
    digest = hashlib.sha256()
    count = 0
    for seed, null, g, p, q in grids():
        digest.update(str((seed, null, *g, p, q)).encode())
        a, b, h = g
        ratio = h*(1/a + 1/b)
        check(4*(p*p + q) == 1, "load at fold")
        load, r, j = state(p, q, Q(0), True)
        m = boundary(g, r, j)
        k = augmented(g, r, j)
        u = [row[2:] for row in k[:2]]
        schur = plus([row[2:] for row in k[2:]], scaled(mul(tr(u), u), h*r))
        check(schur == congruence(m, diag([1/a]*2+[1/b]*2)), "scaled reduction")
        v = [[-j[0][1]], [j[0][0]]]*2
        check(load == 1 and mul(m, v) == [[0]]*4 and det(m) == 0, "fold")
        check(pd(plus(j, diag([r*ratio]*2))), "simple kernel")
        for bits in FORMATS:
            for c in OFFSETS:
                for sign in (-1, 1):
                    for branch in (False, True):
                        step = c*sign*power2(-bits)
                        load, r, j = state(p, q, step, branch)
                        other = plus(j, diag([r*ratio]*2))
                        check(pd(other), "transverse mode")
                        check((det(j) < 0) == (sign > 0), "common mode")
                        full = det(boundary(g, r, j))
                        check(full == (a*b)**2*det(j)*det(other), "modal determinant")
                        count += 1
    return {"signed_states": count, "terminal_sha256": digest.hexdigest()}


def ipm(n, mu, t=Q(1), dp=Q(0), dd=Q(0)):
    check(n in (2, 3) and mu > 0, "face dimensions")
    a = [t, -1] + [0]*(n-2)
    b = [1, t] + [0]*(n-2)
    cols = [a, [-x for x in a], b, b] + [[0, 0, 1]]*(2*(n-2))
    d = [mu]*2 + [1/mu]*(2*n-2)
    s = congruence(diag(d), cols)
    primal = [-1/x-dp for x in d]
    k = block(diag(primal), cols, diag([dd]*n))
    u = diag([mu]*2 + [1]*(3*n-2))
    return s, congruence(k, u)


def central_path(n, mu):
    cols = [[1, -1], [-1, 1], [1, 1], [1, 1]]
    if n == 3:
        cols = [r+[0] for r in cols]+[[0, 0, 1]]*2
    x = [[mu]]*2 + [[1]]*(2*n-2)
    y = [[-mu/2]]*2 + [[-mu]]*(n-2)
    cost = [[1]]*2 + [[0]]*(2*n-2)
    slack = plus(cost, scaled(mul(cols, y), -1))
    check(mul(tr(cols), x) == [[2]]*n, "primal feasibility")
    check(all(a[0] > 0 and a[0]*b[0] == mu for a, b in zip(x, slack)), "barrier")
    d = diag([a[0]/b[0] for a, b in zip(x, slack)])
    check(congruence(d, cols) == ipm(n, mu)[0], "central scaling")


def tiny_root(m, p):
    """Two by two LAEV2 route, nearest-even after each scalar operation."""
    def rnd(x):
        return rounded(x, p)

    a, b, c = m[0][0], m[0][1], m[1][1]
    check(a > c > 0 and 2*b > a-c, "root branch")
    ratio = rnd(rnd(a-c)/rnd(2*b))
    v = rnd(1+rnd(ratio**2))
    check(1 <= v < 4, "square root binade")
    tick = power2(1-p)
    k = isqrt(v//(tick*tick))
    midpoint = ((k+Q(1, 2))*tick)**2
    k += v > midpoint or (v == midpoint and k % 2 == 1)
    radius = rnd(rnd(2*b)*(k*tick))
    large = rnd(rnd(rnd(a+c)+radius)/2)
    return rnd(rnd(rnd(a/large)*c)-rnd(rnd(b/large)*b))


def barrier_certificate():
    cases = []
    for n in (2, 3):
        for e in (1, 13, 27, 45):
            mu = power2(-e)
            central_path(n, mu)
            s, k = ipm(n, mu)
            spectrum = [4*mu, 4/mu] + [2/mu]*(n-2)
            check(pd(s) and det(s) == prod(spectrum), "normal determinant")
            # Polynomial identity by interpolation at 3n+1 distinct points.
            for z in range(3*n+1):
                check(det(plus(diag([z]*n), scaled(s, -1))) ==
                      prod(z-x for x in spectrum), "normal roots")
                poly = (z+mu)**n * (z*(z+mu)-4*mu*mu) * (z*(z+mu)-4)
                poly *= (z*(z+mu)-2)**(n-2)
                check(det(plus(diag([z]*(3*n)), scaled(k, -1))) == poly,
                      "augmented roots")
    for bits, e, t in ((24, 13, Q(11, 16)), (53, 27, Q(13, 16))):
        for slope in (Q(1), t):
            m = power2(-e)
            s, _ = ipm(2, m, slope)
            b = [[1], [slope]]
            check(pd(s) and store(s, bits) == scaled(mul(b, tr(b)), 2/m),
                  "rank loss")
            check(pd(store(ipm(2, 2*m, slope)[0], bits)), "preceding power")
        saved = store(s, bits)
        check(saved[0][0] == power2((e+1)//2)**2, "first pivot square")
        root = tiny_root(saved, bits)
        check(root == -power2(-11 if bits == 24 else -26), "negative small root")
        cases.append({"p": bits, "mu": str(m), "small_root": str(root),
                      "normal_condition": 1 << (2*e),
                      "augmented_lower": 2 << e})
    return cases


def shift_certificate():
    cols = [[1, 0], [0, 2], [1, 1], [1, -1]]
    cost = [[Q(2)], [Q(3)], [Q(1, 16)], [Q(3)]]
    y = [[Q(-1)], [Q(1)]]
    f = mul(cols, y) + [[0], [0]]
    u = [[Q(0)]]*4 + y
    v = [[Q(-1, 2)], [Q(2, 3)]]
    x = scaled(plus(mul(cols, v), scaled(f[:4], -1)), Q(2, 3))
    for dp, dd, step in [(0, 0, u), (Q(1, 2), 2, x+v)]:
        k = block(diag([-1-dp]*4), cols, diag([dd]*2))
        check(mul(k, step) == f, "shifted equations")
    slack = plus(cost, scaled(mul(cols, v), -1))
    check(min(plus(cost, scaled(mul(cols, y), -1))) == [Q(1, 16)]
          and slack[2] == [Q(-5, 48)], "dual slack")
    check(mul(tr(cols), x) == scaled(v, -2), "primal leakage")
    # C = A A^T, B = C + dd (1+dp) I for this zero lower RHS.
    ratios = (Q(6, 3), Q(9, 6))
    e2 = sum((z-1)**2 for z in ratios)
    reverse = sum((1/z-1)**2 for z in ratios)
    change = sum((a[0]-b[0])**2 for a, b in zip(v, y))
    check(change == reverse and change <= 2*reverse, "relative distortion")
    return {"E_squared": [str(e2), str(reverse)], "third_slack": ["1/16", str(slack[2][0])],
            "dual_change_squared": str(change)}


def families(bits):
    u = power2(-bits)
    for i in SEEDS:
        t = Q(37+2*i, 64)
        for level in (-2, -1, 0, 1, 2):
            m = power2(-((bits+1)//2) + level)
            yield "normal", i, level, ipm(2, m, t)[0]
            v = [[1], [t], [1+t]]
            yield "lauchli", i, level, plus(mul(v, tr(v)), diag([m*m]*3))
            h = power2(-(bits//4)+level)*t
            w = [[1, x, x*x] for x in (1-h, Q(1), 1+h)]
            yield "vandermonde", i, level, mul(tr(w), w)
            # General dyadic mantissas put the small pivot near a rounding cell.
            a = Q(1031+i*17, 1024)
            b = Q(733+i*23, 1024)
            yield "bordered", i, level, [[a, b], [b, b*b/a+u*power2(level)]]


def family_certificate(bits, results):
    """Check the floating record against its rational inputs without running LAPACK."""
    panel = results["spd"][str(bits)]
    witnesses = panel["witnesses"]
    check(set(witnesses) == {a+b for a in ("lost_", "spd_")
                             for b in ("pass_negative", "fail_positive")}, "witness set")
    found = set()
    counts = Counter()
    for name, seed, level, a in families(bits):
        check(pd(a), "exact positive Gram or border")
        saved = store(a, bits)
        counts[name] += int(not pd(saved))
        for key, w in witnesses.items():
            if (name, seed, level) != (w["family"], w["seed"], w["level"]):
                continue
            found.add(key)
            check(saved == [[Q(x) for x in row] for row in w["matrix"]], "stored witness")
            check(det(saved) == Q(w["det"]) and pd(saved) == key.startswith("spd_"),
                  "witness minors")
            check(w["minimum"] < 0 if key.endswith("negative") else w["minimum"] > 0,
                  "witness label")
    check(found == set(witnesses), "missing example")
    groups = panel["groups"]
    check(set(groups) == set(counts), "family coverage")
    for name, loss in counts.items():
        c = groups[name]
        check(c["cases"] == 120 and c["storage_loss"] == loss, "storage totals")
        check(c["pot_fail"] == c["both_wrong"] + c["fail_positive"], "pivot counts")
        check(c["evd_nonpositive"] == c["both_wrong"] + c["pass_negative"] + c["pass_zero"],
              "eigenvalue counts")
    for key in groups["normal"]:
        check(sum(c[key] for c in groups.values()) == panel["totals"][key], "panel totals")
    return dict(counts)


def certificate():
    results = json.loads((HERE / "summary.json").read_text())
    cases = barrier_certificate()
    for row in cases:
        threshold = results["ipm"][str(row["p"])]["threshold"]
        check(threshold["pot_fail"] and Q(threshold["minimum"]) == Q(row["small_root"]),
              "threshold observation")
    for group in ("ieee_load", "null_load", "ieee_branch", "null_branch"):
        for bits in FORMATS:
            rows = results["grid"][group][str(bits)]
            check(len(rows) == 11, "grid methods")
            for pair in rows.values():
                check(len(pair) == 2 and all(len(row) == len(OFFSETS) and
                      all(type(v) is int and 0 <= v <= len(SEEDS) for v in row)
                      for row in pair), "grid histogram")
    return {"barrier": cases, "shift": shift_certificate(),
            "grid": grid_certificate(),
            "lost_spd": {str(p): family_certificate(p, results) for p in (24, 53)}}


if __name__ == "__main__":
    print(json.dumps(certificate(), sort_keys=True, indent=2))
