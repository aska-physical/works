"""Independent integer-rank and determinant replay. No imports from the experiment."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import groupby
from math import lcm
from random import Random

FLOOR = {11: -14, 24: -126, 53: -1022}


@lru_cache(4096)
def value(rank, p):
    field, tail = divmod(abs(rank), 1 << (p-1))
    mant = tail + (1 << (p-1) if field else 0)
    return (1 if rank >= 0 else -1)*mant*Q(2)**(max(1, field)+FLOOR[p]-p)


def rank_of(x, p):
    """Nearest signed magnitude code found by integer long division."""
    n, d = abs(x.numerator), x.denominator
    power = max(n.bit_length()-d.bit_length(), FLOOR[p])
    if Q(n, d) < Q(2)**power:
        power = max(FLOOR[p], power-1)
    n <<= max(0, p-power-1)
    d <<= max(0, power+1-p)
    k, r = divmod(n, d)
    return (1 if x >= 0 else -1)*(((power-FLOOR[p]) << (p-1))+k+int(2*r+(k & 1) > d))


def threshold(x, p):
    i = rank_of(x, p)
    i -= value(i, p) > x
    return (value(i, p)+value(i+1, p))/2


def determinant(a):
    """Exact integer determinant using row elimination and common factors."""
    m = [row.copy() for row in a]
    div = 1
    for k in range(len(a)-1):
        f = m[k][k]
        for i in range(k+1, len(a)):
            m[i][k+1:] = [(f*y-m[i][k]*x)//div for x, y in
                          zip(m[k][k+1:], m[i][k+1:])]
        div = f
    return m[-1][-1]


def network(g):
    # The two diagonal responses are principal minors, the critical h a cofactor ratio.
    n = len(g)
    def minor(last):
        ids = list(range(n-2))+[last]
        return determinant([[g[i][j] for j in ids] for i in ids])
    z = determinant([row[:-2] for row in g[:-2]])
    a = Q(minor(n-2), z)
    c = g[-1][-1]-Q(minor(n-1), z)
    t = g[-1][-1]-Q(determinant(g), z*a)
    return a, a*(t-c), c, t


def orbital(seed, n):
    rng = Random(seed)
    w, x, y, z = [rng.randrange(-1000, 1001) for _ in range(4)]
    v = [x, y, z]
    length = sum(a*a for a in v)
    cross = [[0, -z, y], [z, 0, -x], [-y, x, 0]]
    matrix = [[Q((i == j)*(w*w-length)+2*v[i]*v[j]+2*w*cross[i][j], w*w+length)
               for j in range(3)] for i in range(3)]
    mix = ((4, -3), (3, 4))
    if n == 6:
        matrix = [[matrix[i%3][j%3]*mix[i//3][j//3]/5 for j in range(n)] for i in range(n)]
    lam = [1, Q(1, 32), 0, Q(1, 2), Q(1, 8), Q(1, 16)]
    offset = [[sum(row[k]*col[k]*lam[k] for k in range(n))
               for col in matrix] for row in matrix]
    return offset, [[r[2]*s[2] for s in matrix] for r in matrix]


def positive(a):
    """Recursive scalar congruences. No exact divisions or determinant calls."""
    while a:
        u, *v = a[0]
        if u <= 0:
            return False
        a = [[u*z-x*y for z, y in zip(row[1:], v)] for row, x in zip(a[1:], v)]
    return True


def verify_onset(p, seed, n):
    """Precompute all midpoints from the end ranks, then walk upwards from zero."""
    offset, slope = orbital(seed, n)
    top = Q(2, 1 << p)
    table, data = [], []
    for i in range(n):
        data.append([])
        for j in range(i+1):
            a, b = offset[i][j], slope[i][j]
            start, end = rank_of(a, p), rank_of(a+b*top, p)
            data[-1].append(start)
            for k in range(min(start, end), max(start, end)):
                x = ((value(k, p)+value(k+1, p))/2-a)/b
                table.append((x, i, j, k+(k % 2), k+int(end > start)))
    # Common integer scaling of all IEEE values by the least subnormal.
    def integer(k):
        field, tail = divmod(abs(k), 1 << (p-1))
        return (1 if k >= 0 else -1)*(((1 << (p-1))+tail) << (field-1) if field else tail)

    a = [[integer(data[max(i, j)][min(i, j)]) for j in range(n)] for i in range(n)]
    last, tie = None, 0
    for x, group in groupby(sorted(table), key=lambda e: e[0]):
        batch = list(group)
        if x > 0:
            if not positive(a):
                last, tie = 1/x, 0
            for _, i, j, even, _ in batch:
                a[i][j] = a[j][i] = integer(even)
            if not positive(a):
                last, tie = 1/x, 1
        for _, i, j, _, right in batch:
            a[i][j] = a[j][i] = integer(right)
    return str(last), tie


def shifted_pd(offset, slope, x, shift, p):
    a = [[value(rank_of(s+t*x+shift*(i == j), p), p)
          for j, (s, t) in enumerate(zip(row, ds))] for i, (row, ds) in enumerate(zip(offset, slope))]
    den = lcm(*(z.denominator for row in a for z in row))
    return positive([[int(z*den) for z in row] for row in a])


def replay(panel, endpoints):
    """Yield actual and expected pairs with a short diagnostic."""
    for n in (14, 30, 57):
        for seed in range(7001, 7021):
            h = [[0]*(n-1) for _ in range(n-1)]
            rng = Random(seed)
            for edge in endpoints[n].split():
                i, j = map(int, edge.split("-"))
                w = rng.randrange(1, 8)
                for s, t in ((i, j), (j, i)):
                    if s != 1:
                        h[s-2][s-2] += w
                        if t != 1:
                            h[s-2][t-2] -= w
            a, b2, c, t = network(h)
            from math import isqrt
            b = Q(isqrt(b2.numerator), isqrt(b2.denominator))
            yield "square", b*b, b2
            for key, block in panel.items():
                p = int(key)
                r = value(rank_of(b, p), p)**2/value(rank_of(a, p), p)
                index = (14, 30, 57).index(n)*20+seed-7001
                yield "grid", block["grid"]["cuts"][index], [
                    n, seed, str(t), str(threshold(t, p)-t), str(c+threshold(r, p)-t)]
    for key, block in panel.items():
        p = int(key)
        yield from step_masks(p, block["swing"])
        for dim, name in ((3, "pos"), (6, "state")):
            for seed, k, tie, _, _ in block[name]["onsets"]:
                yield "onset", (k, tie), verify_onset(p, seed, dim)
            for row in block[name]["probes"]:
                seed, x, raw, _, _, pure, _, delta = row[:8]
                x = Q(x)
                offset, slope = orbital(seed, dim)
                def test(d):
                    return shifted_pd(offset, slope, x, d, p)
                y, included = Q(pure[0]), pure[1]
                yield "raw", int(test(0)), raw
                yield "tie", int(test(y)), included
                # Strictly inside the open intervals next to y. No second diagonal
                # midpoint can be closer than the reciprocal denominator bound.
                eps = Q(1, (1 << (p-FLOOR[p]+2))*y.denominator*x.denominator*
                        lcm(*(v.denominator for a in (offset, slope) for r in a for v in r)))
                if y:
                    yield "before", test(y-eps), False
                yield "after", test(y+eps), True
                yield "shift", test(Q(delta)), True


def step_masks(p, record):
    """Direct critical polynomial and Cayley fractions. Compare all 966 ideal/stored pairs."""
    def bit(r):
        a, b, c, d = r
        product = a*d-c*b
        return str(int(abs(a+d) < 1+product < 2))

    for method in ("euler", "rk4", "midpoint"):
        ideal, rounded = "", ""
        if method == "midpoint":
            samples = []
            for i in range(1, 257):
                d = Q(i, 8 << p)
                samples.append([(3+2*d)/(5+2*d), 4/(5+2*d), -4/(5+2*d), (3-2*d)/(5+2*d)])
        else:
            lo, hi = map(Q, record[method+"_bracket"])
            yield "adjacent", value(rank_of(lo, p)+1, p), hi
            samples = []
            for delta in range(-16, 17):
                h = value(rank_of(hi, p)+delta, p)
                r, s = 1-h, h
                if method == "rk4":
                    r += h**2/2-h**3/6+h**4/24
                    s *= 1-h+h**2/2-h**3/6
                samples.append([r+s, s, -s, r-s])
        for row in samples:
            ideal += bit(row)
            rounded += bit([value(rank_of(x, p), p) for x in row])
        yield "ideal", ideal, "1"*256 if method == "midpoint" else "1"*16+"0"*17
        yield "rounded", [ideal, rounded], record[method][:2]
