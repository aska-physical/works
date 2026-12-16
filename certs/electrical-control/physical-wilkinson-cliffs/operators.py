"""Exact operators for three symmetric storage experiments. All inputs are rational."""
from fractions import Fraction as F
from math import isqrt

EMIN = {11: -14, 24: -126, 53: -1022}
TWO = F(2)


def exponent(x):
    e = x.numerator.bit_length() - x.denominator.bit_length()
    return e - (x < TWO**e)


def spacing(x, p):
    return TWO**(max(exponent(x) if x else EMIN[p], EMIN[p]) + 1 - p)


def rn(x, p):
    """One rounding of a rational. Reject overflow."""
    x = F(x)
    g = spacing(abs(x), p)
    y = round(x/g)*g
    if abs(y) >= TWO**(2-EMIN[p]):
        raise OverflowError("outside finite range")
    return y


def adjacent(y, direction, p):
    """One step on the finite lattice near y (also through zero)."""
    g = spacing(abs(y), p)
    if y*direction < 0 and abs(y) == TWO**exponent(abs(y)) and abs(y) > TWO**EMIN[p]:
        g /= 2
    return y + direction*g


def root(x, p):
    """Nearest square root without rounding the radicand first."""
    g = TWO**(max(exponent(x)//2, EMIN[p])+1-p)
    t = x/(g*g)
    k = isqrt(t.numerator//t.denominator)
    d = 4*t - (2*k+1)**2
    return (k + (d > 0 or (d == 0 and k % 2 == 1)))*g


def cut(target, p):
    """Infimum input whose stored value strictly exceeds target."""
    low = rn(target, p)
    if low > target:
        low = adjacent(low, -1, p)
    return (low+adjacent(low, 1, p))/2


def transpose(a):
    return list(map(list, zip(*a)))


def mul(a, b):
    cols = transpose(b)
    return [[sum(x*y for x, y in zip(row, col)) for col in cols] for row in a]


def storage(a, p):
    return [[rn(x, p) for x in row] for row in a]


def inverse(a):
    n = len(a)
    b = [list(map(F, row)) + [F(i == j) for j in range(n)] for i, row in enumerate(a)]
    for j in range(n):
        k = max(range(j, n), key=lambda i: abs(b[i][j]))
        b[j], b[k] = b[k], b[j]
        t = b[j][j]
        b[j] = [v/t for v in b[j]]
        for i in range(n):
            if i != j:
                b[i] = [v-b[i][j]*w for v, w in zip(b[i], b[j])]
    return [row[n:] for row in b]


def pd(a):
    """Sylvester via fraction-free elimination of a dyadic symmetric matrix."""
    n = len(a)
    m = max(x.denominator for row in a for x in row)
    b = [[x.numerator*(m//x.denominator) for x in row] for row in a]
    prev = 1
    for i in range(n):
        pivot = b[i][i]
        if pivot <= 0:
            return False
        for j in range(i+1, n):
            for k in range(j, n):
                b[j][k] = (pivot*b[j][k] - b[i][j]*b[i][k])//prev
        prev = pivot
    return True


def kron(g):
    """Symmetric star-mesh elimination. Retain the last two vertices."""
    a = [list(map(F, row)) for row in g]
    n = len(a)
    for k in range(n-2):
        live = [i for i in range(k+1, n) if a[k][i]]
        for j, i in enumerate(live):
            scale = a[k][i]/a[k][k]
            for l in live[j:]:
                a[i][l] -= scale*a[k][l]
    return a[-2][-2], -a[-2][-1], F(g[-1][-1])-a[-1][-1]


def cuts(a, b, c, p):
    t = c+b*b/a
    return t, cut(t, p), c+cut(rn(b, p)**2/rn(a, p), p)


def jordan_test(r):
    """Strict Schur stability using the three quadratic Jury inequalities."""
    ((a, b), (c, d)) = r
    det = a*d-b*c
    return min(1-det, 1+det-a-d, 1+det+a+d) > 0


def step(h, d, k, method):
    """Unit inertia. Write R(hA) as s I + t A using A^2 = -d A - k I."""
    if method == 'midpoint':
        den = 1+h*d/2+h*h*k/4
        s, t = 1-h*h*k/(2*den), h/den
    elif method == 'rk4':
        s = 1-k*h*h/2+d*k*h**3/6+k*(k-d*d)*h**4/24
        t = h-d*h*h/2+(d*d-k)*h**3/6+d*(2*k-d*d)*h**4/24
    else:
        s, t = F(1), h
    return [[s, t], [-k*t, s-d*t]]


def frame(q):
    a, b, c, d = q
    m = sum(v*v for v in q)
    return [[F(v, m) for v in row] for row in (
        [m-2*(c*c+d*d), 2*(b*c-a*d), 2*(b*d+a*c)],
        [2*(b*c+a*d), m-2*(b*b+d*d), 2*(c*d-a*b)],
        [2*(b*d-a*c), 2*(c*d+a*b), m-2*(b*b+c*c)])]


def covariance(q, lam):
    return mul([[u*w for u, w in zip(row, lam)] for row in q], transpose(q))


def cells(base, slopes, p, start, direction):
    """Yield (endpoint, endpoint matrix, adjacent open cell matrix, far endpoint).
    direction -1 ends at zero, direction +1 is consumed until repair.
    """
    n = len(base)
    y = storage([[a+start*b for a, b in zip(row, dx)]
                 for row, dx in zip(base, slopes)], p)
    x = start
    # Initialise at the open side, including when start is exactly a tie.
    events = {}

    def advance(i, j):
        s = slopes[i][j]
        z = y[i][j]
        w = adjacent(z, direction*(1 if s > 0 else -1), p)
        return ((z+w)/2-base[i][j])/s, w

    for i in range(n):
        for j in range(i, n):
            if slopes[i][j]:
                events[i, j] = advance(i, j)
    while True:
        tie = [row[:] for row in y]
        batch = [ij for ij, (v, _) in events.items() if v == x]
        for i, j in batch:
            w = events[i, j][1]
            tie[i][j] = tie[j][i] = rn((y[i][j]+w)/2, p)
            y[i][j] = y[j][i] = w
            events[i, j] = advance(i, j)
        end = min(v*direction for v, _ in events.values())*direction
        yield x, tie, [row[:] for row in y], end
        if direction < 0 and end <= 0:
            break
        x = end


def onset(q, lam, p):
    u = TWO**-p
    base = covariance(q, lam)
    v = [r[2] for r in q]
    slope = [[a*b for b in v] for a in v]
    first, included, losses, recoveries, state = None, 0, 0, 0, True
    for x, tie, right, _ in cells(base, slope, p, 2*u, -1):
        for endpoint, y in ((1, tie), (0, right)):
            ok = pd(y)
            if state and not ok:
                losses += 1
                if first is None:
                    first, included = 1/x, endpoint
            if ok and not state:
                recoveries += 1
            state = ok
    return first, included, losses, recoveries
