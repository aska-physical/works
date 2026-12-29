"""Rational packet operators, Jordan envelopes and a complex readout experiment."""
import itertools
import json
import math
import random
from fractions import Fraction as Q


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def matvec(m, x):
    return [dot(row, x) for row in m]


def mix(f, k, s):
    return [[a+s*b for a, b in zip(x, y, strict=True)] for x, y in zip(f, k, strict=True)]


def kron(a):
    return [[x*y for x in u for y in v] for u in a for v in a]


def lift(f, k, p, s):
    return mix([[p*x for x in row] for row in kron(f)], kron(mix(f, k, s)), 1-p)


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j * x * det([r[:j]+r[j+1:] for r in a[1:]])
               for j, x in enumerate(a[0]))


def counterexample():
    f = [[Q(1, 2), Q(1)], [Q(0), Q(1, 2)]]
    k = [[Q(0), Q(0)], [Q(3, 8), Q(-1, 2)]]
    ident = [[int(i == j) for j in range(4)] for i in range(4)]
    a = mix(f, k, 1)
    unit = [0, 0, 0, 1]
    system = mix(ident, kron(a), -1)
    d = det(system)
    gram = [det([row[:j]+[b]+row[j+1:] for row, b in zip(system, unit, strict=True)])/d
            for j in range(4)]
    h = dot(kron(k)[-1], gram)
    check(d > 0 and h == Q(5, 11) and gram[0]*gram[3] > gram[1]**2 and
          gram[0] > 0 and gram[1] == gram[2], "controllability Gramian")
    limit = 1/(1+h)
    check(matvec(lift(f, k, limit, 1/(1-limit)), gram) == gram, "stationary covariance")
    probes = {}
    for p in (Q(0), Q(1, 2), limit, Q(3, 4)):
        m = lift(f, k, p, 1/(1-p))
        value = det(mix(ident, m, -1))
        check(value == d*(1-h*p/(1-p)), "rank one determinant")
        # Sum over the packet paths, without lifting the steps.
        paths = [(Q(1), [Q(0), Q(1)])]
        state = unit
        for _ in range(5):
            paths = [(w*prob, matvec(step, x)) for w, x in paths
                     for prob, step in ((p, f), (1-p, mix(f, k, 1/(1-p))))]
            state = matvec(m, state)
            direct = [sum(w*x[i]*x[j] for w, x in paths)
                      for i in range(2) for j in range(2)]
            check(state == direct, "coupled path expansion")
        probes[str(p)] = str(value)
    base = [[f[0][0], Q(0)], f[1]]
    diagonal_limit = 1/(1+k[1][1]**2)
    for p in (Q(3, 4), diagonal_limit):
        m = lift(base, k, p, 1/(1-p))
        check(all(not any(row[i+1:]) for i, row in enumerate(m)), "lower triangular control")
        radius = max(abs(row[i]) for i, row in enumerate(m))
        check(radius == (Q(3, 4) if p < diagonal_limit else 1), "control radius")
    check(limit < Q(3, 4) < diagonal_limit and Q(probes["3/4"]) < 0, "strict separation")
    return dict(H=str(h), feedback_limit=str(limit), diagonal_limit=str(diagonal_limit),
                gram=list(map(str, gram)), det_I_minus_M=probes)


def sign(a, b, d):
    """Sign of a+b sqrt(d), for rational a,b and positive d."""
    if a*b < 0:
        return sign(a, 0, d)*sign(a*a-b*b*d, 0, d)
    return int(a+b > 0)-int(a+b < 0)


def minimax(modes, p):
    """Exact active-slope test. A real number is (a,b,d) for a+b sqrt(d)."""
    q = 1-Q(p)
    check(0 < q <= 1, "reception probability")
    # Entries are |f|^2, Re(conj(f) k), |k|^2.
    polys = [(Q(c), 2*q*Q(u), q*Q(v)) for c, u, v in modes]
    check(polys and all(c >= 0 and a >= 0 and b*b <= 4*q*a*c for c, b, a in polys),
          "admissible modal data")
    candidates = [(Q(0), Q(0), Q(1))]
    for c, b, a in polys:
        if a:
            candidates.append((-b/(2*a), Q(0), Q(1)))
    for l, r in itertools.combinations(polys, 2):
        c, b, a = [x-y for x, y in zip(l, r, strict=True)]
        disc = b*b-4*a*c
        if a and disc >= 0:
            for side in (-1, 1):
                candidates.append((-b/(2*a), Q(side)/(2*a), disc))
        elif not a and b:
            candidates.append((-c/b, Q(0), Q(1)))
    for x, y, d in candidates:
        root = Q(math.isqrt(d.numerator), math.isqrt(d.denominator))
        if root*root == d:
            x, y, d = x+y*root, Q(0), Q(1)
        location = sign(x, y, d)
        if location < 0:
            continue
        values = [(c+b*x+a*(x*x+y*y*d), b*y+2*a*x*y) for c, b, a in polys]
        active = [i for i, (u, v) in enumerate(values)
                  if all(sign(u-r, v-s, d) >= 0 for r, s in values)]
        slopes = [sign(polys[i][1]+2*polys[i][2]*x, 2*polys[i][2]*y, d) for i in active]
        if max(slopes) >= 0 and (not location or min(slopes) <= 0):
            return (x, y, d), (*values[active[0]], d)
    raise RuntimeError("missing minimax point")


def gains():
    p = Q(1, 2)
    a, r = minimax([(1, -2, 4), (1, -1, 1)], p)
    check(a[0] == Q(2, 3) and not a[1] and r[0] == Q(5, 9), "rational crossing")
    z, _ = minimax([(1, -2, 4), (Q(81, 100), Q(-9, 25), Q(4, 25))], p)
    check(z[0] == Q(41, 96) and z[1] > 0 and z[1]**2*z[2] == Q(769, 96**2),
          "irrational crossing")
    check(minimax([(1, -2, 4), (1, -1, 1)], 0)[1][0] == Q(1, 9), "no loss")
    check(minimax([(1, 1, 1)], p)[0][0] == 0, "positive gain infimum")
    check(minimax([(1, 0, 0)], p)[1][0] == 1, "inactive feedback")
    cases = []
    for f, k in [(Q(1), Q(-3, 2)), (Q(5, 4), Q(-1, 2))]:
        def energy(s):
            return p*f*f+(1-p)*(f+s*k)**2
        star = -f/k
        gap = 1-(f+k)**2
        limit = gap/(gap+k*k)
        check(energy(2) == (f+k)**2+p/(1-p)*k*k, "Jensen identity")
        check(limit*f*f+(1-limit)*(f+k/(1-limit))**2 == 1, "ceiling")
        cases.append(list(map(str, (f, k, f+k, limit, star, energy(2), energy(1), energy(star)))))
    return dict(scalar=cases, crossing=[str(a[0]), str(r[0])], surd=list(map(str, z)))


def jordan():
    f, k, gamma, p = Q(3, 4), Q(-1), Q(2), Q(3, 8)
    rows = {}
    for n, s in itertools.product((2, 3), (1/(1-p), -f/k)):
        a = [[f*(i == j)+gamma*(i+1 == j) for j in range(n)] for i in range(n)]
        b = [[k*(i == j) for j in range(n)] for i in range(n)]
        matrix = lift(a, b, p, s)
        m = f+(1-p)*s*k
        r = p*f**2+(1-p)*(f+s*k)**2
        check(all(row[i] == r and not any(row[:i]) for i, row in enumerate(matrix)),
              "triangular spectrum")
        state = [Q(0)]*(n*n-1)+[Q(1)]
        values = []
        for t in range(33):
            envelope = sum(math.comb(t, j)*math.comb(j, l)*math.comb(t-j, j-l)
                           * gamma**(2*j)*r**(t-2*j+l)*m**(2*(j-l))
                           for j in range(min(n, t+1)) for l in range(max(0, 2*j-t), j+1))
            check(sum(state[::n+1]) == envelope, "Jordan trace")
            values.append(envelope)
            state = matvec(matrix, state)
        check(r*33 < 33-2*(n-1), "tail bound")
        peak = max(values)
        rows[f"{n}:{s}"] = dict(rho=str(r), t=values.index(peak), peak=str(peak),
                                 first=list(map(str, values[:5])))
    for n in (2, 3):
        check(Q(rows[f"{n}:3/4"]["peak"]) < Q(rows[f"{n}:8/5"]["peak"]), "peak order")
    # Coalesced poles, one centred off-diagonal. The two packets do not commute.
    a = [[f, gamma, 0], [0, f, gamma], [0, 0, f]]
    b = [[0, 0, 0], [0, 0, -gamma], [0, 0, 0]]
    matrix = lift(a, b, Q(1, 2), Q(2))
    state = [Q(0)]*8+[Q(1)]
    cubic = []
    for t in range(33):
        value = (f**(2*t)+t*gamma**2*f**(2*t-2)
                 +gamma**4*f**(2*t-4)*t*(t-1)*(2*t-1)/6)
        check(sum(state[::4]) == value, "centred shear")
        cubic.append(value)
        state = matvec(matrix, state)
    check(f*f*33 < 30, "cubic tail")
    rows["cubic"] = dict(t=cubic.index(max(cubic)), peak=str(max(cubic)), rho=str(f*f))
    return rows


# Gaussian rationals, including all entries of the complex lift.
def add(z, w):
    return z[0]+w[0], z[1]+w[1]


def mul(z, w):
    return z[0]*w[0]-z[1]*w[1], z[1]*w[0]+z[0]*w[1]


def conj(z):
    return z[0], -z[1]


def norm(z):
    return mul(z, conj(z))[0]


def scale(s, z):
    return s*z[0], s*z[1]


def scattering(y):
    one = Q(1), Q(0)
    den = add(one, y)
    return scale(1/norm(den), mul(add(one, scale(-1, y)), conj(den)))


def complex_lift(f, k, p, s):
    z = (Q(0), Q(0))
    u = add(f, scale(s, k))
    def product(a):
        mat = [[a, z], [z, conj(a)]]
        return [[mul(x, conj(y)) for x in row for y in col] for row in mat for col in mat]
    return [[add(scale(p, a), scale(1-p, b)) for a, b in zip(x, y, strict=True)]
            for x, y in zip(product(f), product(u), strict=True)]


def survival(p, loss, received, horizon):
    # Exact probability, killing the paths on first exit.
    mass = {0: Q(1)}
    for t in range(1, horizon+1):
        new = {}
        for hits, prob in mass.items():
            for j, w in ((hits, p), (hits+1, 1-p)):
                if received**j*loss**(t-j) <= 4:
                    new[j] = new.get(j, 0)+prob*w
        mass = new
    return sum(mass.values())


def cavity():
    y = (Q(1, 8), Q(1, 4))
    f = scattering(y)
    k = mul((Q(-5, 4), Q(-1, 2)), f)
    star = -mul(conj(f), k)[0]/norm(k)
    mean = add(f, k)
    margin = 1-norm(mean)
    limit = margin/(margin+norm(k))
    check(f == (Q(59, 85), Q(-32, 85)) and limit == Q(1095, 2632)
          and star == Q(20, 29), "admittance")
    horizon = 24
    rows = {}
    for p in [Q(1, 4), limit, Q(1, 2)]:
        for s in [1/(1-p), Q(1), star]:
            u = add(f, scale(s, k))
            matrix = complex_lift(f, k, p, s)
            r = p*norm(f)+(1-p)*norm(u)
            pair = add(scale(p, mul(f, f)), scale(1-p, mul(u, u)))
            diag = [(r, Q(0)), pair, conj(pair), (r, Q(0))]
            check(all(z == (diag[i] if i == j else (0, 0))
                      for i, row in enumerate(matrix) for j, z in enumerate(row))
                  and norm(pair) <= r*r, "complex Kronecker")
            if s == 1/(1-p):
                check((r-1)*(p-limit) > 0 or (p == limit and r == 1), "phase boundary")
            if r < 1:
                h = 1/(1-r)
                check(h > 0 and h-p*h*norm(f)-(1-p)*h*norm(u) == 1, "Lyapunov")
            exact = survival(p, norm(f), norm(u), horizon)
            direct = Q(0)
            for path in itertools.product((0, 1), repeat=6):
                z = Q(1), Q(0)
                weight = Q(1)
                for hit in path:
                    weight *= 1-p if hit else p
                    z = mul(u if hit else f, z)
                    if norm(z) > 4:
                        break
                else:
                    direct += weight
            check(direct == survival(p, norm(f), norm(u), 6), "complex first exit")
            # Check path decisions with exact energy, including close calls.
            valid = [[norm(u)**j*norm(f)**(t-j) <= 4 for j in range(t+1)]
                     for t in range(1, horizon+1)]
            counts = []
            for seed in range(42001, 42021):
                rng = random.Random(seed)
                alive = 0
                for _ in range(512):
                    hits = 0
                    ok = True
                    for row in valid:
                        hits += rng.randrange(p.denominator) >= p.numerator
                        ok = ok and row[hits]
                    alive += ok
                counts.append(alive)
            estimate = Q(sum(counts), 10240)
            check(abs(estimate-exact) < Q(1, 40), "survival replay")
            rows[f"{p}:{s}"] = [str(r), round(float(exact), 8), sum(counts), min(counts), max(counts)]
    return dict(f=list(map(str, f)), k=list(map(str, k)), ceiling=str(limit), rows=rows)


if __name__ == "__main__":
    print(json.dumps(dict(gains=gains(), coupled=counterexample(), jordan=jordan(),
                          cavity=cavity()), indent=2, sort_keys=True))
