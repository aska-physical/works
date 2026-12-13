"""Transfer matrices over Q[lambda]. Polynomial tuples use increasing powers."""
from fractions import Fraction as F

ONE = (F(1),)
ZERO = (F(0),)
IDENTITY = (ONE, ZERO, ZERO, ONE)


def plus(a, b):
    n = max(len(a), len(b))
    return tuple(x + y for x, y in zip(a + ZERO * (n-len(a)), b + ZERO * (n-len(b))))


def times(a, b):
    out = [F(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return tuple(out)


def product(left, right):
    return tuple(plus(times(left[i], right[j]), times(left[i+1], right[2+j]))
                 for i in (0, 2) for j in (0, 1))


def evaluate(p, x):
    value = F(0)
    for a in reversed(p):
        value = value * x + a
    return value


def cell(tag, params):
    params = tuple(map(F, params))
    if tag == "layers":
        count, *potentials = params
        if count not in (1, 2, 3, 4) or any(potentials[int(count):]):
            raise ValueError("invalid layer count or padding")
        sites = [((2 + v, F(-1)), (F(-1),), ONE, ZERO)
                 for v in potentials[:int(count)]]
    else:
        m, n, k, h = params
        if min(params) <= 0:
            raise ValueError("mass and spring must be positive")
        sites = [((F(1), -a/b), (1/b,), (F(0), -a), ONE)
                 for a, b in ((m, k), (n, h))]
    t = IDENTITY
    for site in sites:
        t = product(site, t)
    a, b, c, d = t
    det = plus(times(a, d), tuple(-x for x in times(b, c)))
    if det[0] != 1 or any(det[1:]):
        raise ValueError("determinant polynomial")
    return t, plus(a, d)


def matmul(a, b):
    return tuple(a[i] * b[j] + a[i+1] * b[j+2] for i in (0, 2) for j in (0, 1))


def power(t, n):
    if type(n) is not int or n < 0:
        raise ValueError("nonnegative integer exponent required")
    result = (1, 0, 0, 1)
    while n:
        if n & 1:
            result = matmul(result, t)
        n //= 2
        if n:
            t = matmul(t, t)
    return result


def supercell(t, delta, n):
    if type(n) is not int or not 1 <= n <= 64:
        raise ValueError("cell count")
    t, delta = tuple(map(F, t)), F(delta)
    a, b, c, d = tn = power(t, n)
    if a*d - b*c != 1:
        raise ValueError("determinant of power")
    disc = delta**2 - 4
    prev, u = F(0), F(1)
    for _ in range(1, n):
        prev, u = u, delta*u - prev
    if tn != tuple(u*x - prev*y for x, y in zip(t, (1, 0, 0, 1))):
        raise ValueError("Chebyshev identity")
    excess = sum(x*x for x in t) - 2
    norm = sum(x*x for x in tn)
    if norm != 2 + excess*u*u or (a+d)**2 - disc*u*u != 4:
        raise ValueError("power trace or norm identity")
    if disc < 0:
        bound = 2 - 4*excess/disc
        if norm > bound:
            raise ValueError("passband upper bound")
    elif disc > 0:
        bound = 2 + excess*(abs(delta) - 1)**(2*(n-1))
        if excess <= 0 or norm < bound:
            raise ValueError("stopband lower bound")
    else:
        bound = 2 + excess*n*n
        if norm != bound:
            raise ValueError("edge growth")
    return [delta, disc, (disc > 0) - (disc < 0), *tn, u, prev, norm, bound, 4/(2+norm)]


def check(tag, args):
    if (tag not in ("chain", "gap", "layers") or len(args) != (7 if tag == "layers" else 6)
            or any(type(value) not in (int, F) for value in args)):
        raise ValueError("invalid transfer inputs")
    *params, x, last = map(F, args)
    t, p = cell(tag, params)
    degree = len(p) - 1
    out = [z for row in t for z in row + ZERO*(degree+1-len(row))]
    out.extend([1, *p])
    if tag == "gap":
        lo, hi = x, last
        if not (0 < lo <= hi and p[2] > 0):
            raise ValueError("invalid gap endpoints")
        if (p[0]+2, *p[1:]) != times((lo, -1), (hi*p[2], -p[2])):
            raise ValueError("gap factorization")
        return out + [hi-lo, evaluate(p, (hi+lo)/2), hi+lo]
    if last.denominator != 1:
        raise ValueError("cell count")
    if tag == "chain" and x < 0:
        raise ValueError("negative squared frequency")
    return out + supercell(tuple(evaluate(row, x) for row in t), evaluate(p, x), int(last))


def cases():
    for params, lo, hi in [
        ((1, 2, 1, 1), 1, 2), ((3, 1, 2, 2), F(4,3), 4),
        ((1, 3, 1, 1), F(2,3), 2),
        ((2, 2, 3, 1), 1, 3), ((F(3,2), F(3,2), F(1,2), 2), F(2,3), F(8,3)),
        ((1, 1, 1, 1), 2, 2), ((1, 4, 1, 6), F(3,4), 8),
    ]:
        yield "gap", (*params, lo, hi)
        for x in sorted({0, F(lo)/2, lo, (F(lo)+hi)/2, hi, hi+F(lo)/2, hi+lo}):
            yield "chain", (*params, x, 3)
    for params in [(1, 2, 1, 1), (2, 1, 1, 3), (2, 2, 1, 4), (F(1,2), F(3,2), 1, 2)]:
        for i in range(65):
            yield "chain", (*params, F(i, 8), 4)
    for potentials in [(0,), (0, 1), (1, -1, 2), (F(1,2), 0, 2, F(-1,2))]:
        for i in range(-8, 33):
            yield "layers", (len(potentials), *potentials, *([0]*(4-len(potentials))), F(i,4), 3)
    for x in (0, 1, 2, 4, 5):
        for n in (1, 2, 10, 20, 40):
            yield "layers", (1, 0, 0, 0, 0, x, n)
    yield "chain", (1, 2, 1, 1, F(3,2), 20)
    yield "chain", (1, 3, 1, 1, 1, 40)
    for x in (1, 2, 3, 4, 5):
        yield "layers", (2, 0, 2, 0, 0, x, 40)
