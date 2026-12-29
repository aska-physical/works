"""Construct two Wardrop counterexamples and two finite, stiff nodal solves."""

from fractions import Fraction as Q
from struct import pack, unpack


def cubic(x):
    return x + x * (x - Q(1, 2)) * (x - 1)


def diamond(shortcut, delay):
    # Paths sat, sbt, then sabt. Edges sa, at, sb, bt, then ab.
    x = y = Q(0) if shortcut else Q(1, 2)
    z = Q(int(shortcut))
    route = [x, y]
    flow = [x + z, x, y, y + z]
    sa, bt = delay(flow[0]), delay(flow[3])
    costs = [sa + 1, 1 + bt]
    if shortcut:
        route.append(z)
        flow.append(z)
        costs.append(sa + bt)

    # Solve the linear comparison by series and parallel reduction.
    r = [Q(1), Q(2), Q(2), Q(1)]
    if shortcut:
        left = 1 / (1 / r[0] + 1 / r[2])
        right = 1 / (1 / r[1] + 1 / r[3])
        source, a, b = left + right, right, right
        r.append(Q(0))
    else:
        top, bottom = r[0] + r[1], r[2] + r[3]
        source = 1 / (1 / top + 1 / bottom)
        a, b = source * r[1] / top, source * r[3] / bottom
    i = [(source - a) / r[0], a / r[1], (source - b) / r[2], b / r[3]]
    if shortcut:
        i.append(i[0] - i[1])
    return {
        "path_flow": list(map(str, route)),
        "edge_flow": list(map(str, flow)),
        "path_cost": list(map(str, costs)),
        "latency": str(sum(f * c for f, c in zip(route, costs))),
        "ohmic_r": list(map(str, r)),
        "ohmic_u": list(map(str, [source, a, b, 0])),
        "ohmic_i": list(map(str, i)),
    }


def binary32(x):
    return unpack(">f", pack(">f", float(x)))[0]


def chain(r, cast):
    # 0 -> 1 -> ground. The optional third resistor also joins 1 to ground.
    g = [cast(1 / resistance) for resistance in r]
    short, weak = g[:2]
    shunt = g[2] if len(g) == 3 else cast(0)
    diagonal = cast(cast(short + weak) + shunt)
    # The lower elimination multiplier is exactly -1.
    pivot = cast(diagonal - short)
    y = cast(1 / pivot)
    x = cast(cast(1 + cast(short * y)) / short)
    drop = cast(x - y)
    i = [cast(drop * short), cast(y * weak), cast(y * shunt)]
    kcl = [cast(i[0] - 1), cast(cast(i[1] - i[0]) + i[2]),
           cast(1 - cast(i[1] + i[2]))]
    power = cast(cast(cast(drop * i[0]) + cast(y * i[1])) + cast(y * i[2]))
    # Re-evaluate with exact products to isolate the error in the solution.
    gap = (Q(x) - Q(y)) * Q(i[0]) + Q(y) * (Q(i[1]) + Q(i[2])) - Q(x)
    return {
        "pivot": str(Q(pivot)),
        "u": [str(Q(x)), str(Q(y)), "0"],
        "i": [str(Q(j)) for j in i[:len(r)]],
        "kcl": [str(Q(err)) for err in kcl],
        "power_gap": str(Q(cast(power - x))),
        "exact_product_gap": str(gap),
    }


def records():
    for kind, delay in (("braess", lambda x: x), ("braess_cubic", cubic)):
        before, after = diamond(False, delay), diamond(True, delay)
        yield {
            "kind": kind,
            "delay_at_quarter": str(delay(Q(1, 4))),
            "before": before,
            "after": after,
            "relative_increase": str(Q(after["latency"]) / Q(before["latency"]) - 1),
        }
    for kind, cast in (("binary32", binary32), ("binary64", float)):
        r = [Q(1, 10**8), Q(10**8)]
        if kind == "binary32":
            # Without this shunt the second pivot rounds to zero.
            r.append(Q(1, 9))
        a, b = 1 / r[0], sum(1 / resistance for resistance in r[1:])
        yield {
            "kind": kind,
            "r": list(map(str, r)),
            "condition_inf": str((2 * a + b)**2 / (a * b)),
            "exact": chain(r, Q),
            "rounded": chain(r, cast),
        }
