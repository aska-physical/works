"""Lossless characteristic matrices in the real basis (E, i H).

The equivalent complex matrix is [[a, i*b], [i*c, d]]. Using a real
basis permits ordinary rational matrix multiplication with lower entry -c.
"""
from core import Q, check


def circle(t):
    return (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)


def layer(y, cosine, sine):
    check(y > 0 and cosine**2 + sine**2 == 1, "lossless layer")
    return (cosine, sine/y, -y*sine, cosine)


def product(left, right):
    a, b, c, d = left
    e, f, g, h = right
    return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h


def trace(matrix):
    return matrix[0] + matrix[3]


def determinant(matrix):
    a, b, c, d = matrix
    return a*d - b*c


def powers(ambient, substrate, matrix):
    a, b, c, d = matrix
    x, y = ambient*a, substrate*d
    u = ambient*substrate*b
    return ((x-y)**2 + (u+c)**2, 4*ambient*substrate, (x+y)**2 + (u-c)**2)


def unpack(tag, v):
    """Expand the stack prescription, returning the boundaries and body."""
    check(len(v) >= 3, "missing media")
    n0, ns = v[:2]
    check(n0 > 0 and ns > 0, "nonpositive boundary index")
    if tag == "STACK":
        count = v[2]
        check(count.denominator == 1 and 1 <= count <= 64, "layer count")
        end = 3 + 3*int(count)
        check(len(v) >= end, "missing layers")
        return n0, ns, [v[i:i+3] for i in range(3, end, 3)], end
    if tag == "AR":
        check(v[2]**2 == n0*ns, "AR matching index")
        return n0, ns, [(v[2], Q(0), Q(1))], 3

    check(len(v) >= 6, "missing cell")
    high, low, pairs, claimed = v[2:6]
    check(high > low > 0, "high and low indices")
    check(pairs.denominator == 1 and 1 <= pairs <= 32, "pair count")
    cosine, sine = Q(0), Q(1)
    end = 6
    if tag == "DRIFT":
        check(len(v) >= 8 and pairs == 32, "contrast stack")
        cosine, sine = v[6:8]
        end = 8
    cell = [(low, cosine, sine), (high, cosine, sine)]
    actual = trace(product(*(layer(*row) for row in cell)))
    check(claimed == actual and abs(actual) > 2, "stopband trace")
    if tag != "DRIFT":
        check(-actual == high/low + low/high, "quarter-wave trace")
    layers = cell * int(pairs)
    if tag in ("DEFECT", "FLANK"):
        check(len(v) >= 7 and n0 == ns, "matched defect ports")
        co, si = Q(1), Q(0)
        end = 7
        if tag == "FLANK":
            check(len(v) >= 8 and abs(v[7]) == Q(1, 10000), "defect detuning")
            co, si = circle(v[7])
            end = 8
        layers = layers + [(v[6], -co, -si)] + layers[::-1]
    return n0, ns, layers, end


def blocks(value):
    check(value.denominator == 1 and value >= 0, "unsigned power term")
    limbs = []
    value = int(value)
    while value:
        value, digit = divmod(value, 10**9)
        limbs.append(digit)
    return (len(limbs), *reversed(limbs))


def witness(tag, v):
    n0, ns, layers, end = unpack(tag, v)
    matrix = (Q(1), Q(0), Q(0), Q(1))
    scale = n0.denominator * ns.denominator
    for y, cosine, sine in layers:
        item = layer(y, cosine, sine)
        check(determinant(item) == 1, "single layer determinant")
        matrix = product(matrix, item)
        scale *= cosine.denominator * sine.denominator * y.numerator * y.denominator
    check(determinant(matrix) == 1, "stack determinant")
    r, t, den = powers(n0, ns, matrix)
    check(den > 0 and r+t == den, "stack flux")
    if tag in ("AR", "DEFECT"):
        check(r == 0 and t == den, "zero reflection")
    if tag == "DEFECT":
        check(matrix == (-1, 0, 0, -1), "defect cancellation")
    if tag == "FLANK":
        check(2*t < den, "detuned transmission")
    if tag == "DBR":
        high, low, pairs = v[2:5]
        ratio = (low/high)**(2*int(pairs))
        x = ns*ratio/n0
        check(r/den == ((1-x)/(1+x))**2, "Bragg reflectivity")
        check(0 < t/den <= 4*x and 0 < ratio < 1, "geometric upper bound")
    return end, (1, *blocks(r*scale**2), *blocks(t*scale**2), *blocks(den*scale**2))


def verify(tag, v):
    end, terms = witness(tag, v)
    check(tuple(v[end:]) == terms, "stack certificate terms")


def point(i):
    cosine, sine = circle(Q(i+5001, 10000))
    cell = product(layer(Q(1), cosine, sine), layer(Q(2), cosine, sine))
    check(determinant(cell) == 1, "sweep determinant")
    r, t, den = powers(Q(1), Q(1), cell)
    check(den == r+t, "sweep flux")
    tr = trace(cell)
    return tr, int(abs(tr) > 2), r/den, t/den


def verify_point(i, v):
    check(tuple(v) == point(i), "Bragg sweep")


def prescriptions():
    yield "AR", 1, 4, 2
    yield "AR", 4, 9, 6
    yield "AR", 1, Q(9, 4), Q(3, 2)
    for count in (2, 4, 8, 16, 32):
        phases = [(0, 1), (-1, 0), circle(Q(1, 2)), circle(Q(-2, 3)),
                  circle(Q(3, 5)), circle(Q(1, 3)), circle(Q(3)), (0, -1)]
        indices = (Q(7, 4), Q(3, 2), 2, Q(4, 3), Q(5, 2))
        yield ("STACK", Q(5, 4), Q(9, 5), count,
               *(x for k in range(count)
                 for x in (indices[k % len(indices)], *phases[k % len(phases)])))
    for n0, ns, high, low in [(1, 1, Q(2), Q(1)), (1, Q(3, 2), Q(7, 2), Q(3, 2)),
                              (4, 9, Q(5, 2), Q(7, 4))]:
        tr = -(high/low + low/high)
        for count in (1, 2, 4, 8, 16, 32):
            yield "DBR", n0, ns, high, low, count, tr
        for count in (1, 4, 8, 16):
            yield "DEFECT", n0, n0, high, low, count, tr, Q(7, 5)
    for sign in (-1, 1):
        yield "FLANK", 1, 1, 2, 1, 8, Q(-5, 2), Q(7, 5), Q(sign, 10000)
    co, si = circle(Q(4, 5))
    yield "DRIFT", 1, Q(3, 2), 4, 1, 32, 2*co*co - Q(17, 4)*si*si, co, si


def records():
    for tag, *params in prescriptions():
        v = list(map(Q, params))
        end, terms = witness(tag, v)
        check(len(v) == end, "prescription length")
        yield (tag, *v, *terms)
