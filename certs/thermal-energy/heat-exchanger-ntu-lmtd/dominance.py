"""Exact comparison of counter-flow and parallel-flow at the same NTU.

Writing c and p for effectiveness, differentiation with respect to NTU gives
c' = (1-c)(1-rc), p' = 1-(1+r)p. Thus (c-p)' + (1+r)(c-p) = rc².
The integrating factor is positive, c(0) = p(0) = 0 and c(t) > 0 for t > 0.
The comparison is strict for r > 0, including the balanced branch r = 1.
"""

from fractions import Fraction as F
from itertools import product


def identity(degrees, residual, name):
    """Prove a polynomial zero given valid per-variable degree bounds.

    With denominators cleared, d+1 distinct roots force a polynomial of
    degree at most d to vanish. Apply this one variable at a time.
    """
    degrees = tuple(degrees)
    if any(type(d) is not int or d < 0 for d in degrees):
        raise ValueError("invalid polynomial degree")
    axes = [tuple(F(i + 1, d + 2) for i in range(d + 1)) for d in degrees]
    for point in product(*axes):
        value = residual(*point)
        if type(value) not in (int, F) or value != 0:
            raise ValueError(f"{name} failed at {point}")


def evaluate(terms, degrees, *point):
    """Evaluate sorted [exponents..., coefficient] rows within degree bounds."""
    if type(terms) is not list or len(degrees) != len(point):
        raise ValueError("invalid polynomial")
    total = 0
    previous = ()
    for row in terms:
        if (type(row) is not list or len(row) != len(point) + 1
                or any(type(k) is not int for k in row)):
            raise ValueError("invalid monomial")
        powers, term = tuple(row[:-1]), row[-1]
        if not term or powers <= previous:
            raise ValueError("zero, unsorted or duplicate monomial")
        previous = powers
        for k, d, x in zip(powers, degrees, point):
            if not 0 <= k <= d:
                raise ValueError("degree exceeds bound")
            term *= x ** k
        total += term
    return total


# For r=n/m in lowest terms and NTU=-m log(s), both exponential factors
# are integer powers of s. At r=1 we bound c using a rational log bound.
BASES = (F(1, 64), F(1, 3), F(1, 2), F(9, 10), 1 - F(1, 2**20))
RATIOS = sorted({F(n, m) for m in range(1, 7) for n in range(m)})


def build():
    # Each rate is the derivative multiplied by the squared denominator.
    # The source polynomial has arguments (r,c,p).
    rates = {
        "counter": [[0, 1, 1], [1, 1, -2], [2, 1, 1]],  # (1-r)^2 X
        "parallel": [[0, 1, 1], [1, 1, 2], [2, 1, 1]],  # (1+r)^2 E
        "balanced": [[0, 1]],                            # 1
        "source": [[1, 2, 0, 1]],                        # r c^2
    }
    powers = []
    for r, s in product(RATIOS, BASES):
        m, n = r.denominator, r.numerator
        x, e = s ** (m - n), s ** (m + n)
        powers.append(dict(r=str(r), s=str(s), X=str(x), E=str(e),
                           counter=str((1 - x) / (1 - r*x)),
                           parallel=str((1 - e) / (1 + r))))
    balanced = []
    for s in BASES:
        lower = 2 * (1 - s) / (1 + s)
        balanced.append(dict(s=str(s), E=str(s*s), ntu_lower=str(lower),
                             counter_lower=str(lower / (1 + lower)),
                             parallel=str((1 - s*s) / 2)))
    return dict(rates=rates, powers=powers, balanced=balanced)


def _require(ok, message):
    if not ok:
        raise ValueError(message)


def _verify_rates(rates):
    _require(type(rates) is dict and set(rates) == {
        "counter", "parallel", "balanced", "source"}, "missing rate")

    # Check both the quotient rule and the factored ODEs. Each product
    # involves at most two factors linear in each variable.
    def counter(r, x):
        a, b, dx = 1 - x, 1 - r*x, -(1 - r)*x
        q = evaluate(rates["counter"], (2, 2), r, x)
        _require(q == -dx*b + a*r*dx, "counter-flow derivative")
        return q - (b - a)*(b - r*a)

    def parallel(r, e):
        a, b, de = 1 - e, 1 + r, -(1 + r)*e
        q = evaluate(rates["parallel"], (2, 2), r, e)
        _require(q == -de*b, "parallel-flow derivative")
        return q - b*(b - (1 + r)*a)

    def balanced(t):
        a, b = t, 1 + t
        q = evaluate(rates["balanced"], (2,), t)
        _require(q == b - a, "balanced derivative")
        return q - (b - a)**2

    def source(r, c, p):
        dc, dp = (1 - c)*(1 - r*c), 1 - (1 + r)*p
        q = evaluate(rates["source"], (1, 2, 1), r, c, p)
        _require(q == dc - dp + (1 + r)*(c - p), "integrating factor")
        return q - r*c*c

    identity((2, 2), counter, "counter-flow rate")
    identity((2, 2), parallel, "parallel-flow rate")
    identity((2,), balanced, "balanced rate")
    identity((1, 2, 1), source, "non-negative source")


def _read(row, *keys):
    _require(type(row) is dict and set(row) == set(keys), "wrong case fields")
    values = []
    for key in keys:
        raw = row[key]
        _require(type(raw) is str, "expected a rational string")
        try:
            value = F(raw)
        except ZeroDivisionError as error:
            raise ValueError("invalid denominator") from error
        _require(str(value) == raw, "non-canonical fraction")
        values.append(value)
    return values


def verify(record):
    _require(type(record) is dict and set(record) == {
        "rates", "powers", "balanced"}, "wrong comparison fields")
    _verify_rates(record["rates"])
    rows = record["powers"]
    _require(type(rows) is list and len(rows) == len(RATIOS)*len(BASES),
             "wrong number of power cases")
    for row, point in zip(rows, product(RATIOS, BASES)):
        r, s, x, e, c, p = _read(row, "r", "s", "X", "E", "counter", "parallel")
        _require((r, s) == point and 0 < e <= x < 1, "power parameters")
        # Match sum and difference of exponents. Positivity gives uniqueness.
        _require(x*e == s**(2*r.denominator) and e == x*s**(2*r.numerator),
                 "unequal NTU")
        _require(1 - c == x*(1 - r*c) and 1 - (1 + r)*p == e,
                 "effectiveness residual")
        _require(0 < p <= c < 1 and (p == c) == (r == 0), "strict dominance")

    # h(s) = -log(s) - 2(1-s)/(1+s). With h(1)=0 the sign of h' below
    # gives h(s)>0 on (0,1). The second identity clears the lower gap.
    identity((2,), lambda s: -(1 + s)**2 + 4*s + (1 - s)**2, "log derivative")
    identity((3,), lambda s: 4*(1 - s) - (1 - s*s)*(3 - s) - (1 - s)**3,
             "strict balanced gap")
    rows = record["balanced"]
    _require(type(rows) is list and len(rows) == len(BASES), "balanced case count")
    for row, base in zip(rows, BASES):
        s, e, t, c, p = _read(row, "s", "E", "ntu_lower", "counter_lower", "parallel")
        _require(s == base and e == s*s and 2*p == 1 - e, "balanced parameters")
        _require(t*(1 + s) == 2*(1 - s) and c*(3 - s) == 2*(1 - s)
                 and c == t*(1 - c) and 0 < p < c < 1, "balanced lower bound")
