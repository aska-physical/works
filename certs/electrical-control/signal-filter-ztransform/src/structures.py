"""Exact FIR symmetry, block Parseval identities and normalized lattice filters."""

from fractions import Fraction as Q
from math import isqrt
from re import fullmatch


def _strings(xs):
    return [str(x) for x in xs]


def _dot(xs, ys):
    if len(xs) != len(ys):
        raise ValueError("unequal vector lengths")
    return sum(x * y for x, y in zip(xs, ys))


def fir(taps, samples):
    """Classify a nonzero real impulse response and form its full convolution."""
    h, x = list(map(Q, taps)), list(map(Q, samples))
    if not any(h) or not x:
        raise ValueError("need a nonzero filter and nonempty input")
    if h == h[::-1]:
        phase = "I" if len(h) % 2 else "II"
    elif h == [-v for v in reversed(h)]:
        phase = "III" if len(h) % 2 else "IV"
    else:
        raise ValueError("no linear-phase symmetry")
    forced = {"I": [], "II": [-1], "III": [1, -1], "IV": [1]}[phase]
    endpoints = {1: sum(h), -1: sum(h[::2]) - sum(h[1::2])}
    if any(endpoints[z] for z in forced):
        raise ValueError("missing forced zero")

    y = [Q(0)] * (len(x) + len(h) - 1)
    for t, sample in enumerate(x):
        for j, tap in enumerate(h):
            y[t + j] += sample * tap
    if y != direct_i([Q(1)] + [Q(0)] * (len(h) - 1), h, x + [Q(0)] * (len(h) - 1)):
        raise ValueError("convolution disagrees with causal sum")
    return {"kind": "fir", "id": "fir-" + phase.lower(), "phase": phase,
            "taps": _strings(h), "samples": _strings(x), "convolution": _strings(y),
            "delay": str(Q(len(h) - 1, 2)), "forced_zeros": _strings(forced),
            "dc": str(endpoints[1]), "nyquist": str(endpoints[-1])}


def _bank(name):
    """Unnormalized analysis rows. Each row has a rational squared norm."""
    if name == "hadamard":
        rows = [[1]]
        for _ in range(3):
            rows = [r + r for r in rows] + [r + [-v for v in r] for r in rows]
    elif name == "haar":
        rows = [[1] * 8]
        for width in (8, 4, 2):
            for i in range(0, 8, width):
                wave = [1] * (width // 2) + [-1] * (width // 2)
                rows.append([0] * i + wave + [0] * (8 - i - width))
    elif name == "chebyshev":
        # Doubling the interior nodes implements the cosine quadrature weights.
        nodes = [1, Q(1, 2), Q(1, 2), Q(-1, 2), Q(-1, 2), -1]
        rows = [[1] * 6, nodes]
        for _ in range(2):
            rows.append([2 * t * a - b for t, a, b in zip(nodes, rows[-1], rows[-2])])
        rows.extend([[0, 1, -1, 0, 0, 0], [0, 0, 0, 1, -1, 0]])
    else:
        raise ValueError("unknown analysis bank")
    return [list(map(Q, row)) for row in rows]


def parseval(bank, samples):
    """A square orthogonal-row bank inverts via its transpose and row weights."""
    x = list(map(Q, samples))
    rows = _bank(bank)
    norms = [_dot(r, r) for r in rows]
    if len(rows) != len(x) or not all(norms):
        raise ValueError("bad bank dimension or zero row")
    for i, row in enumerate(rows):
        if any(_dot(row, other) for other in rows[:i]):
            raise ValueError("nonorthogonal analysis bank")
    y = [_dot(row, x) for row in rows]
    weighted = [v / norm for v, norm in zip(y, norms)]
    recovered = [_dot(column, weighted) for column in zip(*rows)]
    time, spectral = _dot(x, x), _dot(y, weighted)
    if recovered != x or time != spectral:
        raise ValueError("synthesis or Parseval residual")
    return {"kind": "parseval", "id": "parseval-" + bank, "bank": bank,
            "samples": _strings(x), "matrix": [_strings(row) for row in rows],
            "squared_norms": _strings(norms), "coefficients": _strings(y),
            "time_energy": str(time), "spectral_energy": str(spectral),
            "reconstruction": _strings(recovered)}


def alias(samples):
    """A forged bank repeats the even branch. DC and Nyquist cancel there."""
    x = list(map(Q, samples))
    even, odd = x[::2], x[1::2]
    if not odd or len(odd) != len(even) or any(even) or len(set(odd)) != 1:
        raise ValueError("expected an even-length DC minus Nyquist witness")
    time, forged = _dot(x, x), 2 * _dot(even, even)
    if time == forged or time != _dot(even, even) + _dot(odd, odd):
        raise ValueError("no alias obstruction")
    return {"kind": "alias", "id": "alias-even", "samples": _strings(x),
            "even": _strings(even), "odd": _strings(odd),
            "time_energy": str(time), "forged_energy": str(forged)}


def direct_i(a, b, x):
    """Direct form I, monic denominator, zero history."""
    if not a or a[0] != 1 or not b:
        raise ValueError("need a monic denominator and nonempty numerator")
    y = []
    for t in range(len(x)):
        feed = sum(b[j] * x[t - j] for j in range(min(len(b), t + 1)))
        back = sum(a[j] * y[t - j] for j in range(1, min(len(a), t + 1)))
        y.append(feed - back)
    return y


def transposed_ii(a, b, x):
    """Direct form II transposed with a zero sentinel after the last delay."""
    if not a or a[0] != 1 or len(a) != len(b):
        raise ValueError("need equal lengths and a monic denominator")
    state = [Q(0)] * len(a)
    y = []
    for sample in x:
        out = b[0] * sample + state[0]
        for j in range(1, len(a)):
            state[j - 1] = state[j] + b[j] * sample - a[j] * out
        y.append(out)
    return y


def _cosine(k):
    square = 1 - k * k
    if square <= 0:
        raise ValueError("reflection outside open interval")
    c = Q(isqrt(square.numerator), isqrt(square.denominator))
    if c * c != square:
        raise ValueError("normalization would require an irrational coefficient")
    return c


def _synthesize(k, c, b):
    """Expand a numerator in backward-wave polynomials with denominator A_n.

    With q = z^-1 the rotation gives b_m/f_m = reverse(A_m)/A_m,
    f_(m-1)/f_m = c_m A_(m-1)/A_m and A_m = A_(m-1) + k_m q reverse(A_(m-1)).
    Each earlier wave acquires the product of all subsequent c_m.
    """
    a = [Q(1)]
    basis = [a]
    for reflection, cosine in zip(k, c):
        a = [u + reflection * v for u, v in zip(a + [0], [0] + a[::-1])]
        basis = [[cosine * v for v in row] for row in basis] + [a[::-1]]

    # The highest power in each basis row is unique among the remaining rows.
    residual = b.copy()
    ladder = [Q(0)] * len(b)
    for m in reversed(range(len(b))):
        ladder[m] = residual[m] / basis[m][-1]
        for j, value in enumerate(basis[m]):
            residual[j] -= ladder[m] * value
    if any(residual):
        raise ValueError("nonzero ladder numerator residual")
    return a, basis, ladder


def normalized_lattice(k, c, ladder, x):
    """Gray–Markel normalized scattering, followed by the backward-wave ladder."""
    n = len(k)
    if len(c) != n or len(ladder) != n + 1:
        raise ValueError("incompatible ladder dimensions")
    if any(v <= 0 or u*u + v*v != 1 for u, v in zip(k, c)):
        raise ValueError("invalid normalized rotation")
    delays = [Q(0)] * n
    y = []
    for f in x:
        waves = [Q(0)] * (n + 1)
        for j in reversed(range(n)):
            d = delays[j]
            f, waves[j + 1] = c[j] * f - k[j] * d, k[j] * f + c[j] * d
        waves[0] = f
        delays = waves[:-1]
        y.append(_dot(ladder, waves))
    return y


def lattice(reflection, numerator):
    k, b = list(map(Q, reflection)), list(map(Q, numerator))
    if not k or len(b) != len(k) + 1:
        raise ValueError("need n reflections and n + 1 numerator coefficients")
    c = [_cosine(v) for v in k]
    a, basis, ladder = _synthesize(k, c, b)

    # Direct form I uses 2n delays. Each other realization uses n. By
    # Cayley-Hamilton, equal feedthrough and 3n equal impulse tail samples
    # suffice for equality of the zero-state responses for all time.
    length = max(16, 3 * len(k) + 1)
    record = {"kind": "lattice", "id": "lattice-" + str(len(k)),
              "reflection": _strings(k), "cosine": _strings(c),
              "numerator": _strings(b), "denominator": _strings(a),
              "basis": [_strings(row) for row in basis], "ladder": _strings(ladder)}
    for name, tail in (("impulse", 0), ("step", 1)):
        x = [Q(1)] + [Q(tail)] * (length - 1)
        y = direct_i(a, b, x)
        if y != transposed_ii(a, b, x) or y != normalized_lattice(k, c, ladder, x):
            raise ValueError("structure mismatch for " + name)
        record[name] = _strings(y)
    return record


def records():
    filters = [
        fir(["1/8", "1/8", "1/2", "1/8", "1/8"], [1, -2, "3/2", 2]),
        fir(["1/8", "3/8", "3/8", "1/8"], ["2/3", -1, "1/2", 0, 2]),
        fir(["1/4", "-1/2", 0, "1/2", "-1/4"], ["3/4", "-1/2"]),
        fir(["1/8", "-3/8", "3/8", "-1/8"], [1, -2, "3/2"]),
    ]
    banks = [parseval(name, item["convolution"])
             for name, item in zip(("hadamard", "haar", "chebyshev"), filters)]
    return filters + banks + [
        alias([0, 2] * 4),
        lattice(["3/5", "-5/13"], ["1/2", "-1/3", "1/7"]),
        lattice(["-4/5", "5/13", "-3/5"], [1, 0, "-1/4", "1/2"]),
        lattice(["3/5", "-4/5", "5/13", "8/17"], ["1/8", "1/2", 0, "-1/2", "-1/8"]),
    ]


def verify(record):
    """Recompute from the declared inputs. Every output field must match."""
    if type(record) is not dict:
        raise ValueError("expected an object")

    def read(key):
        values = record.get(key)
        if type(values) is not list or not 1 <= len(values) <= 32:
            raise ValueError("invalid " + key)
        if any(type(v) is not str or len(v) > 64
               or not fullmatch(r"-?[0-9]+(?:/[1-9][0-9]*)?", v) for v in values):
            raise ValueError("invalid rational vector")
        return values

    kind = record.get("kind")
    try:
        if kind == "fir":
            expected = fir(read("taps"), read("samples"))
        elif kind == "parseval":
            expected = parseval(record.get("bank"), read("samples"))
        elif kind == "alias":
            expected = alias(read("samples"))
        elif kind == "lattice":
            expected = lattice(read("reflection"), read("numerator"))
        else:
            raise ValueError("unknown structure")
    except ZeroDivisionError as exc:
        raise ValueError("invalid denominator") from exc
    if record != expected:
        raise ValueError("invalid structure certificate")
