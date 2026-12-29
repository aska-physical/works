"""Universal algebraic checks. All denominators are cleared on positive domains.

A monomial is a sorted tuple of variable names. Expanding and collecting terms
makes equality structural. Positive-coefficient proofs use *positive* variables
only, including gaps such as b - a, 1 - k and 1 - r.
"""

from fractions import Fraction as Q


class Poly(dict):
    def __init__(self, pairs):
        super().__init__()
        for monomial, coeff in pairs:
            self[monomial] = self.get(monomial, 0) + coeff
            if self[monomial] == 0:
                del self[monomial]

    def __add__(self, other):
        return Poly([*self.items(), *other.items()])

    def __sub__(self, other):
        return self + Poly((m, -n) for m, n in other.items())

    def __mul__(self, other):
        return Poly((tuple(sorted(x + y)), i * j)
                    for x, i in self.items() for y, j in other.items())


def symbols(names):
    return tuple(Poly([((name,), 1)]) for name in names.split())


ONE = Poly([((), 1)])


def equal(left, right):
    if left != right:
        raise ValueError(f"polynomial residual {left - right}")


def positive(*expressions):
    for p in expressions:
        if not p or min(p.values()) <= 0:
            raise ValueError(f"no strict positivity certificate for {p}")


def phase_rule():
    """One temperature and C-1 independent concentrations per phase.
    Assume C independent chemical-potential equalities per additional phase.
    """
    c, p = symbols("components phases")
    equal(ONE + p * (c - ONE) - c * (p - ONE), c - p + ONE)
    # The binary invariant is the special case P = C+1.
    equal(ONE + (c + ONE) * (c - ONE) - c * c, ONE - ONE)


def lever():
    a, b, x = symbols("a b x")
    u, v, w = b - x, x - a, b - a
    equal(u + v, w)
    equal(u * a + v * b, w * x)


def outside():
    # w > 0, offset h > 0. Prove one negative numerator and one above w.
    a, w, h = symbols("a width offset")
    b = a + w
    left, right = a - h, b + h
    positive(a - left, (b - left) - w, right - b, (right - a) - w)


def constituents():
    a, e, b, x = symbols("a e b x")
    w = b - a
    # P and R are primary and reacted numerators over side width D.
    for low in (True, False):
        p, r, d, endpoint = ((e - x, x - a, e - a, a) if low
                             else (x - e, b - x, b - e, b))
        equal(p + r, d)
        equal(p * endpoint + r * e, d * x)
        u, v = r * (b - e), r * (e - a)
        if low:
            u = u + p * w
        else:
            v = v + p * w
        equal(u, (b - x) * d)
        equal(v, (x - a) * d)


def enrichment():
    c, rejection, r = symbols("liquid one_minus_k r")
    k = ONE - rejection
    numerator = c * (ONE - k * r)
    equal(numerator + r * k * c, c)
    equal(numerator - (ONE - r) * c, c * r * (ONE - k))
    positive(numerator - (ONE - r) * c)


def terminal_step():
    c, gap, rejection = symbols("liquid gap one_minus_k")
    e, k = c + gap, ONE - rejection
    # r = (E-C)/(E-kC) makes C' = E and belongs to (0,1).
    n, d = e - c, e - k * c
    positive(n, d - n)
    equal(c * (d - k * n), e * (d - n))


def excess():
    # L = remaining mass, S = trapped solute. The deficit starts at zero.
    l, s, k, gap, c, m = symbols("L S k gap liquid increment")
    e = c + gap
    a = k * e
    deficit = (ONE - l) * a - s
    after = (ONE - (l - m)) * a - (s + m * k * c)
    equal(after - deficit, m * k * (e - c))
    positive(after - deficit)
    # At the invariant X = LE+S. Subtract the equilibrium liquid fraction.
    x = l * e + s
    equal(l * (e - a) - (x - a), deficit)


def reversal():
    # Compare square roots t and u = t+h. Denominators tu and tc².
    t, h, base, ky, tc = symbols("t h base ky critical")
    u = t + h
    finer = (base * t + ky) * u - (base * u + ky) * t
    coarser = (base * tc * tc + ky * u) - (base * tc * tc + ky * t)
    positive(finer, coarser)
    equal((base * tc + ky) * tc, base * tc * tc + ky * tc)


def shear_bound():
    # Integrate 1/(1+x²) from 0 to 1. Truncating after -x^14
    # omits x^16/(1+x²) > 0 in the interior. The integrand is below 1.
    x, = symbols("x")
    term, partial = ONE, ONE - ONE
    for _ in range(8):
        partial = partial + term
        term = (ONE - ONE) - term * x * x
    equal(partial * (ONE + x * x) + term, ONE)
    positive(term)
    lower = sum(Q(n, len(m) + 1) for m, n in partial.items())
    if not 3 < 4 * lower < 4:
        raise ValueError("failed to bracket pi")
    # Given any target M>0, 0<t<ky/M implies t*(classical-M)>0.
    t, base, target, margin = symbols("t base M ky_minus_Mt")
    ky = margin + target * t
    positive(base * t + ky - target * t)


THEOREMS = (phase_rule, lever, outside, constituents, enrichment, terminal_step,
            excess, reversal, shear_bound)


def prove():
    for theorem in THEOREMS:
        theorem()
    return len(THEOREMS)


if __name__ == "__main__":
    print(f"{prove()} general theorems checked")
