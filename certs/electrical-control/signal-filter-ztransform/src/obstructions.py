"""Coefficient rounding can move poles. State rounding can sustain oscillations."""

import json
import re
import sys
from fractions import Fraction as Q
from math import comb, lcm
from pathlib import Path

if __package__:
    from .stability import jury, step_up, vector
else:
    if __name__ == "__main__":
        sys.path.insert(0, str(Path(__file__).resolve().parent))
    from stability import jury, step_up, vector


def fixed12(x):
    """Signed 12-bit coefficient with eight fractional bits, nearest even."""
    code = round(Q(x) * 256)
    if not -2048 <= code < 2048:
        raise ValueError("fixed-point overflow")
    return Q(code, 256)


def binary32(x):
    """Round a rational to a finite binary32 value without intermediate floats."""
    x = Q(x)
    if not x:
        return x
    e = x.numerator.bit_length() - x.denominator.bit_length()
    if abs(x) < Q(2) ** e:
        e -= 1
    # Subnormal spacing stays constant below the smallest normal exponent.
    unit = Q(2) ** (max(-126, e) - 23)
    rounded = round(x / unit) * unit
    if abs(rounded) >= 2**128:
        raise ValueError("binary32 overflow")
    return rounded


def _impulse_floors(a, indices):
    """Exact floor of the all-pole impulse response at selected positive times."""
    scale = lcm(*(v.denominator for v in a))
    # For u[t] = scale**t h[t], the recurrence has integer coefficients.
    taps = [-int(v * scale**j) for j, v in enumerate(a) if j]
    state = [1] + [0] * (len(taps) - 1)
    result = []
    for t in range(1, max(indices) + 1):
        u = sum(x * y for x, y in zip(state, taps))
        state = [u] + state[:-1]
        if t in indices:
            result.append(u // scale**t)
    return result


def escape(order, pole, fmt):
    """Compare three ways to quantize the denominator (1 - pole z^-1)^order."""
    if type(order) is not int or order not in (4, 6):
        raise ValueError("invalid order")
    if type(pole) is not Q or not 0 < pole < 1:
        raise ValueError("expected a rational pole in (0, 1)")
    if fmt not in ("fixed12", "binary32"):
        raise ValueError("unknown coefficient format")
    quantize = fixed12 if fmt == "fixed12" else binary32
    a = [comb(order, j) * (-pole)**j for j in range(order + 1)]
    direct = list(map(quantize, a))
    section = list(map(quantize, [1, -2 * pole, pole**2]))
    tables = {"a": jury(a), "direct": jury(direct), "section": jury(section)}
    k = [quantize(v) for v in reversed(tables["a"]["k"])]
    lattice = step_up(k)
    tables["lattice"] = jury(lattice)
    for key, table in tables.items():
        expected = "unstable" if key == "direct" else "stable"
        if table["status"] != expected:
            raise ValueError(f"{key} failed to show the stability contrast")
    if any(abs(v) >= 1 for v in k) or vector(k[::-1]) != tables["lattice"]["k"]:
        raise ValueError("invalid rounded reflections")

    def evaluate(z):
        p = Q(0)
        for v in direct:
            p = p * z + v
        return p

    lo, hi = Q(101, 100), Q(2)
    p1, left, right = evaluate(1), evaluate(lo), evaluate(hi)
    if p1 >= 0 or not left < 0 < right:
        raise ValueError("outside real pole was not bracketed")

    times = [256, 512, 1024]
    original = [(comb(t + order - 1, t) * pole**t) // 1 for t in times]
    rounded = _impulse_floors(direct, times)
    if not (rounded[2] > rounded[1] > rounded[0] > 0 and rounded[2] > original[2]):
        raise ValueError("missing impulse growth")
    return {
        "kind": "escape", "id": f"escape-{fmt}-{order}", "format": fmt,
        "order": order, "pole": str(pole), "a": vector(a), "direct": vector(direct),
        "section": vector(section), "k": vector(k), "lattice": vector(lattice),
        "jury": tables, "p1": str(p1), "bracket": vector([lo, hi]),
        "values": vector([left, right]), "times": times,
        "original_floor": original, "direct_floor": rounded,
    }


def cycle(initial):
    """State (y[t], y[t-1]) in integer quanta. Round once per zero-input update."""
    if (type(initial) is not list or len(initial) != 2 or
            any(type(v) is not int or not -2048 <= v < 2048 for v in initial)):
        raise ValueError("expected a pair of signed 12-bit states")
    p, q = Q(-3, 4), Q(-1, 4)
    a = [Q(1), -(p + q), p * q]
    table = jury(a)
    if table["status"] != "stable":
        raise ValueError("expected exact decay")
    y, prev = initial
    # C p**t + D q**t satisfies the recurrence since p and q are its roots.
    # Matching the two initial values fixes this solution for every t.
    c = p * (y - q * prev) / (p - q)
    d = y - c
    if c / p + d / q != prev or c + d != y:
        raise ValueError("invalid closed form")
    states = [initial.copy()]
    exact = [Q(prev), Q(y)]
    for t in range(1, 33):
        exact.append(-a[1] * exact[-1] - a[2] * exact[-2])
        if exact[-1] != c * p**t + d * q**t:
            raise ValueError("exact response mismatch")
        u, v = states[-1]
        sample = round(-a[1] * u - a[2] * v)
        if not -2048 <= sample < 2048:
            raise ValueError("state overflow")
        state = [sample, u]
        if state in states:
            start = states.index(state)
            states.append(state)
            break
        states.append(state)
    else:
        raise ValueError("no cycle within search bound")
    if t - start != 2 or not sample or state[1] != -sample:
        raise ValueError("expected a nonzero period-two orbit")
    return {
        "kind": "cycle", "id": "cycle-rounding", "initial": initial.copy(),
        "a": vector(a), "jury": table, "poles": vector([p, q]),
        "weights": vector([c, d]), "exact": vector(exact[1:]),
        "states": states, "start": start, "period": t - start,
    }


def records():
    cases = [(4, Q(6, 7), "fixed12"), (6, Q(8, 11), "fixed12"),
             (4, Q(105, 106), "binary32"), (6, Q(20, 21), "binary32")]
    return [escape(*case) for case in cases] + [cycle([4, -4])]


def verify(record):
    """Reconstruct and type-check all fields, including the claimed conclusions."""
    if type(record) is not dict:
        raise ValueError("expected an obstruction record")
    if record.get("kind") == "escape":
        pole = record.get("pole")
        if type(pole) is not str or not re.fullmatch(r"[1-9][0-9]{0,3}/[1-9][0-9]{0,3}", pole):
            raise ValueError("expected a bounded positive rational pole")
        expected = escape(record.get("order"), Q(pole), record.get("format"))
    elif record.get("kind") == "cycle":
        expected = cycle(record.get("initial"))
    else:
        raise ValueError("unknown obstruction")
    if json.dumps(record, sort_keys=True) != json.dumps(expected, sort_keys=True):
        raise ValueError("obstruction mismatch")
