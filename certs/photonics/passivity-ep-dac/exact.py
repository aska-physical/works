"""Exact finite certificates over Gaussian rationals. Print canonical JSON."""
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import permutations, product
import json


def check(condition, label):
    if not condition:
        raise RuntimeError(label)


@dataclass(frozen=True)
class Z:
    r: Q = Q(0)
    i: Q = Q(0)

    def __post_init__(self):
        check(isinstance(self.r, (int, Q)) and isinstance(self.i, (int, Q)),
              "non-rational component")

    def __add__(self, z):
        return Z(self.r + z.r, self.i + z.i)

    def __neg__(self):
        return Z(-self.r, -self.i)

    def __sub__(self, z):
        return self + -z

    def __mul__(self, z):
        return Z(self.r*z.r - self.i*z.i, self.r*z.i + self.i*z.r)

    def bar(self):
        return Z(self.r, -self.i)

    def norm2(self):
        return self.r**2 + self.i**2

    def inverse(self):
        return self.bar() * Z(Q(1, self.norm2()))


ZERO, ONE, I = Z(), Z(1), Z(0, 1)


def eye(n):
    return [[Z(int(j == k)) for k in range(n)] for j in range(n)]


def adj(a):
    return [[x.bar() for x in row] for row in zip(*a)]


def scale(z, a):
    return [[z*x for x in row] for row in a]


def add(a, b):
    return [[x+y for x, y in zip(u, v, strict=True)] for u, v in zip(a, b, strict=True)]


def sub(a, b):
    return add(a, scale(Z(-1), b))


def mul(a, b):
    return [[sum((x*y for x, y in zip(u, v, strict=True)), ZERO)
             for v in zip(*b)] for u in a]


def det(a):
    result = ZERO
    for p in permutations(range(len(a))):
        term = ONE
        for j, k in enumerate(p):
            term *= a[j][k]
            if sum(t > k for t in p[:j]) % 2:
                term = -term
        result += term
    return result


def inv2(a):
    (w, x), (y, z) = a
    return scale(det(a).inverse(), [[z, -x], [-y, w]])


def characteristic(a, polynomial):
    # n+1 exact evaluations determine a polynomial of degree at most n.
    for x in range(-1, len(a)):
        check(det(sub(scale(Z(x), eye(len(a))), a)) == Z(polynomial(x)),
              ("characteristic polynomial", a, x))


def psd2(a):
    return (a == adj(a) and a[0][0].r >= 0 and a[1][1].r >= 0
            and det(a).r >= 0)


def cayley(y):
    unit = eye(2)
    r = inv2(add(unit, y))
    s = mul(sub(unit, y), r)
    h2 = add(y, adj(y))
    slack = sub(unit, mul(adj(s), s))
    check(slack == scale(Z(2), mul(mul(adj(r), h2), r)), "Cayley congruence")
    check(psd2(slack) == psd2(h2), "passivity equivalence")
    return s


def quant(x, fmt):
    if fmt in ("INT4", "INT8"):
        m = 7 if fmt == "INT4" else 127
        return Q(max(-m, min(m, round(x*m))), m)
    if fmt == "FP4":
        levels = (0, Q(1, 2), 1, Q(3, 2), 2, 3, 4, 6)
        k = min(range(8), key=lambda j: (abs(abs(x)-levels[j]), j % 2))
        return Q(levels[k] if x >= 0 else -levels[k])
    check(fmt == "FP16", fmt)
    # Nearest even, gradual underflow, finite saturation.
    x = Q(x)
    a = abs(x)
    e = a.numerator.bit_length() - a.denominator.bit_length()
    e -= a < Q(2)**e
    step = Q(2)**max(-24, e-10)
    return max(Q(-65504), min(Q(65504), step * round(x/step)))


def stored(a, fmt):
    return [[Z(quant(x.r, fmt), quant(x.i, fmt)) for x in row] for row in a]


def pair(a, b):
    return [[Z(a), Z(0, b)], [Z(0, b), Z(a)]]


def pair_image(r, x):
    r, x = Q(r), Q(x)
    d = (1+r)**2+x*x
    return (1-r*r-x*x)/d, -2*x/d


def scattering():
    check(quant(Q(1, 4), "FP4") == 0 and quant(Q(3, 4), "FP4") == 1
          and quant(Q(1, 14), "INT4") == 0 and quant(Q(3, 254), "INT8") == Q(2, 127)
          and quant(Q(1, 2**25), "FP16") == 0
          and quant(1+Q(3, 2048), "FP16") == 1+Q(1, 512), "ties")
    s = cayley(pair(0, Q(3, 8)))
    check(s == pair(Q(55, 73), Q(-48, 73)), "two-port")
    # A noncommuting dissipative and reactive pair.
    v = [[ONE], [Z(Q(1, 2))]]
    h = mul(v, adj(v))
    k = [[Z(Q(1, 3)), I], [-I, ZERO]]
    check(psd2(h) and mul(h, k) != mul(k, h), "noncommuting parts")
    cayley(add(h, scale(I, k)))
    bad = stored(h, "INT4")
    check(det(bad) == Z(Q(-2, 49)) and not psd2(bad), "rounded conductance")
    cayley(bad)
    cases = {}
    for fmt in ("INT4", "INT8", "FP16", "FP4"):
        w = stored(v, fmt)
        guard = mul(w, adj(w))
        check(psd2(guard), "factor guard")
        cayley(add(guard, scale(I, stored(k, fmt))))
        direct = stored(s, fmt)
        check(adj(stored(k, fmt)) == stored(k, fmt), "Hermitian reactive part")
        guarded = cayley(stored(pair(0, Q(3, 8)), fmt))
        check(mul(adj(guarded), guarded) == eye(2), "lossless after storage")
        power = mul(adj(direct), direct)
        gain = power[0][0].r
        check(power == scale(Z(gain), eye(2)) and gain > 1, fmt)
        counts = []
        for r in (Q(0), Q(1, 65536)):
            failures = 0
            for j in range(1, 257):
                x = Q(j, 256)
                a, b = pair_image(r, x)
                check(a*a+b*b <= 1, "passive input")
                failures += quant(a, fmt)**2 + quant(b, fmt)**2 > 1
                c, d = pair_image(quant(r, fmt), quant(x, fmt))
                check(c*c+d*d <= 1, "guarded sweep")
            check(0 < failures < 256, "both outcomes")
            counts.append(failures)
        cases[fmt] = dict(power=gain, active_counts=counts)
    return dict(formats=cases, tradeoff=tradeoff())


def tradeoff():
    # The closest feasible INT4 codeword in this reciprocal two-port family.
    grid = [(Q(a, 7), Q(b, 7)) for a in range(-7, 8) for b in range(-7, 8)
            if a*a+b*b <= 49]
    # On x >= 1 the guard clips to (0,-1). Compare errors after
    # multiplication by 49(1+x^2), reflecting codes into the third quadrant.
    for m in range(-7, 1):
        for n in range(-7, 1):
            slack = 49-m*m-n*n
            if slack < 0 or (m, n) == (0, -7):
                continue
            a, b, c = slack-14*m, -28*(7+n), slack+14*m
            check(a >= 0 and a+b+c < 0, "convex gap")
            if (m, n) == (-1, -6):
                check((a, b, c) == (26, -28, -2), "first crossover")
            else:
                check(49*a+42*b+36*c < 0, "other codes through 7/6")
    errors = {}
    for x in (Q(1, 7), Q(16)):
        a, b = pair_image(Q(0), x)

        def error(point):
            return (point[0]-a)**2 + (point[1]-b)**2

        direct = quant(a, "INT4"), quant(b, "INT4")
        projected = min(grid, key=error)
        guarded = pair_image(Q(0), quant(x, "INT4"))
        if x == 16:
            check(direct == (-1, Q(-1, 7)) and projected == (-1, 0)
                  and guarded == (0, -1) and error(guarded) == Q(450, 257)
                  and error(projected) == Q(4, 257), "clipping")
        else:
            check(error(guarded) == 0 < error(projected), "in-range reversal")
        errors[str(x)] = dict(guarded=error(guarded), projected=error(projected))
    y = Q(-63, 64)
    check((1-y)/(1+y) == 127 and 1+quant(y, "INT4") == 0, "active pole")
    return dict(errors=errors, first_crossover="(7+sqrt(62))/13")


def dimer(g, k):
    return [[Z(0, g), Z(k)], [Z(k), Z(0, -g)]]


def trimer(g):
    j = Z(1, 1)
    return [[Z(0, g), j, ZERO], [j.bar(), ZERO, j], [ZERO, j.bar(), Z(0, -g)]]


def pt(a):
    check(a == [[x.bar() for x in reversed(row)] for row in reversed(a)], "PT")


def exceptional():
    h, a = dimer(1, 1), trimer(2)
    h2, a2 = mul(h, h), mul(a, a)
    check(h != scale(ZERO, eye(2)) and h2 == scale(ZERO, eye(2)), "EP2")
    check(a2 != scale(ZERO, eye(3)) and mul(a2, a) == scale(ZERO, eye(3)), "EP3")
    closure = scale(Z(Q(1, 64)), adj(a2))
    for op in (h, a, closure):
        pt(op)
    # Five nodes suffice for the polynomial dependence of degree at most three.
    rows = {}
    for bits in (4, 6, 8, 10, 12):
        e = Q(1, 2**bits)
        characteristic(dimer(1-e, 1), lambda x: x*x-2*e+e*e)
        characteristic(dimer(1, 1+e), lambda x: x*x-2*e-e*e)
        characteristic(dimer(0, e), lambda x: x*x-e*e)
        characteristic(add(a, scale(Z(e), closure)), lambda x: x**3-e)
        centre = trimer(2)
        centre[1][1] = Z(e)
        pt(centre)
        characteristic(centre, lambda x: x**3-e*x*x-4*e)
        characteristic(trimer(2-e), lambda x: x*(x*x-4*e+e*e))
        rows[bits] = dict(ep2_square=2*e-e*e, ep3_cube=e, hermitian=e,
                          **flips(bits))
    return dict(dac=rows, transient=transients(h, a))


def flips(bits):
    m = 2**bits
    reversals = []
    for k in (Q(1, 3), Q(2, 3)):
        count = 0
        at_ep = Q(round(k*m), m)
        check(at_ep-k == (1 if k > Q(1, 2) else -1)*Q(1, 3*m), "threshold offset")
        characteristic(dimer(at_ep, k), lambda x: x*x-k*k+at_ep*at_ep)
        for j in range(-2048, 2049):
            g = k + Q(j, 65536)
            stored_g = Q(round(g*m), m)
            check(0 <= stored_g*m < m, "DAC range")
            count += (k-g)*(k-stored_g) < 0
        check(count == 65536//(6*m), "strict flips")
        reversals.append(count)
    k = Q(1, 3)
    g = Q(round(k*m), m)
    peak = (k+g)/(k-g)
    h = dimer(g, k)
    gram = scale(Z(1/(k*k-g*g)), mul(adj(h), h))
    characteristic(gram, lambda x: (x-peak)*(x-1/peak))
    check(peak == 2*m-1, "unbroken power")
    return dict(strict_flips=reversals, peak=peak)


def transients(h, a):
    t = Q(3, 4)
    u = add(eye(2), scale(Z(0, -t), h))
    v = add(add(eye(3), scale(Z(0, -t), a)), scale(Z(-t*t/2), mul(a, a)))
    characteristic(mul(adj(u), u), lambda x: (x-4)*(x-Q(1, 4)))
    characteristic(mul(adj(v), v), lambda x: (x-16)*(x-1)*(x-Q(1, 16)))
    return dict(time=t, ep2=4, ep3=16)


def block(n, j, c, s, p, derivative=None):
    t = eye(n)
    if derivative:
        t = scale(ZERO, t)
    if derivative == "theta":
        c, s = -s, c
    t[j][j], t[j+1][j] = Z(c)*p, Z(s)*p
    if derivative == "phi":
        t[j][j] *= I
        t[j+1][j] *= I
    else:
        t[j][j+1], t[j+1][j+1] = Z(-s), Z(c)
    return t


def frob2(a):
    return sum(x.norm2() for row in a for x in row)


def rational_mesh():
    unit = eye(3)
    c, s = Q(3, 5), Q(4, 5)
    p = Z(Q(5, 13), Q(12, 13))
    settings = [(3, 0, c, s, p), (3, 1, s, c, p.bar()), (3, 0, c, s, I)]

    def cascade(change=None):
        u = unit
        for k, args in enumerate(settings):
            derivative = change[1] if change and change[0] == k else None
            u = mul(block(*args, derivative), u)
        return u

    u = cascade()
    check(mul(adj(u), u) == unit, "rational unitary")
    terms = [cascade((k, d)) for k in range(3) for d in ("theta", "phi")]
    check([frob2(m) for m in terms] == [2, 1]*3, "transported tangent lengths")
    tangents = [mul(adj(u), m) for m in terms]
    check(all(adj(t) == scale(Z(-1), t) for t in tangents), "skew tangents")
    energies = []
    for signs in product((-1, 1), repeat=6):
        linear = scale(ZERO, unit)
        in_frame = scale(ZERO, unit)
        for sign, m, t in zip(signs, terms, tangents, strict=True):
            linear = add(linear, scale(Z(sign), m))
            in_frame = add(in_frame, scale(Z(sign), t))
        check(linear == mul(u, in_frame), "first variation")
        energies.append(frob2(linear))
    check(sum(energies) == 64*9 and min(energies) < 9 < max(energies) <= 3*9,
          "independent signs and layer bound")

    # Two identical rails, same small rotation at each step.
    q = Z(Q(1599, 1601), Q(80, 1601))
    t = block(2, 0, q.r, q.i, ONE)
    check(mul(adj(t), t) == eye(2), "Pythagorean rotation")
    powers = {}
    v, phase = eye(2), ONE
    mean = eye(2)
    for depth in range(1, 30):
        v = mul(t, v)
        phase *= q
        mean = scale(Z(Q(1, 2)), add(mul(t, mean), mul(adj(t), mean)))
        if depth in (4, 5, 8, 13, 16, 29):
            error = frob2(sub(v, eye(2)))/2
            infidelity = 1-(v[0][0]+v[1][1]).norm2()/4
            check(error == 2*(1-phase.r) and infidelity == phase.i**2,
                  "coherent phase")
            check(error <= depth**2 * 2*(1-q.r), "finite bound")
            independent = 2 - (mean[0][0]+mean[1][1]).r
            check(independent == 2*(1-q.r**depth) <= depth * 2*(1-q.r),
                  "independent signs")
            powers[depth] = [error, infidelity, independent]
    return dict(sign_mean=9, sign_range=[min(energies), max(energies)],
                coherent_error2_infidelity_iid_error2=powers)


if __name__ == "__main__":
    print(json.dumps(dict(scattering=scattering(), exceptional=exceptional(),
                          mesh=rational_mesh()), default=str, sort_keys=True, indent=2))
