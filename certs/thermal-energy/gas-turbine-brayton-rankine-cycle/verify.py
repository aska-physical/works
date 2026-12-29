"""Check exact balances, sign claims and all native map words independently."""

from fractions import Fraction as Q
from itertools import zip_longest
import json
from math import isqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from binary32 import verify_witness
from designs import BACK_WORK, COUNTEREXAMPLES, CYCLES, map_points
from proofs import prove


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique_object(items):
    result = dict(items)
    require(len(items) == len(result), "duplicate certificate key")
    return result


def reject_number(text):
    raise ValueError(f"invalid numeric token {text}")


def read_report():
    return json.loads((ROOT / "data/certificates.json").read_bytes(),
                      object_pairs_hook=unique_object, parse_float=reject_number,
                      parse_constant=reject_number)


def sign(value):
    return (value > 0) - (value < 0)


def check_fields(name, row, **expected):
    require(type(row) is dict and row.keys() == expected.keys(), f"{name} fields")
    for key, value in expected.items():
        encoded = None if value is None else str(value)
        require(row[key] == encoded, f"{name} {key}")


def check_cycle(name, row, inputs):
    t, h, c, d, e = map(Q, inputs)
    require(t > 1 and h > 1 and all(0 < r <= 1 for r in (c, d, e)), name)
    # Start from the factored work and two outlet states, without importing
    # the cycle calculator. Verify heat by both the hot and cold balances.
    limit = c * d * h
    net = (t - 1) * (limit - t) / (c * t)
    t2 = (t + c - 1) / c
    t4 = h * (1 - d + d / t)
    heat = net + t4 - 1
    fired = (1 - e) * heat + e * (h - t4)
    require(net == (h - t4) - (t2 - 1) and heat == h - t2, f"{name} balance")
    require(sign(net) == sign(limit - t), f"{name} ceiling")
    peak = None
    if limit > 1:
        product = limit.numerator * limit.denominator
        if isqrt(product)**2 == product:
            peak = Q(isqrt(product), limit.denominator)
            require((peak - 1)**2 / c - net == (t - peak)**2 / (c * t), f"{name} peak")
    simple = regen = None
    if net > 0:
        require(min(heat, fired) > net, f"{name} heat")
        simple, regen = net / heat, net / fired
        require(sign(regen - simple) == sign(t4 - t2), f"{name} crossover")
        require(simple <= (t - 1) / t < (h - 1) / h, f"{name} efficiency")
        require((simple == (t - 1) / t) == (c * d == 1), f"{name} loss")
    if name in COUNTEREXAMPLES:
        direction = 1 if name == "real recovery above ideal crossover" else -1
        require(t*t > h and net > 0 and sign(regen - simple) == direction, name)
    check_fields(name, row, tau=t, theta=h, eta_c=c, eta_t=d, effectiveness=e,
                 t2=t2, t4=t4, compressor=t2 - 1, turbine=h - t4, net=net, ceiling=limit,
                 peak_tau=peak, bwr=t / limit, carnot=(h - 1) / h, heat=heat,
                 recovered=heat - fired, heat_regen=fired, efficiency=simple,
                 efficiency_regen=regen)


def check_back_work(rows):
    bounds = (20, Q(100, 3), 50)
    require(type(rows) is list and len(rows) == len(BACK_WORK) == len(bounds), "back work cases")
    for args, row, factor in zip(BACK_WORK, rows, bounds):
        t, h, c, d, v, pressure, p, steam = map(Q, args)
        gas = t / (c * d * h)
        liquid = gas / factor
        require(0 < p <= 1 and min(v, pressure, steam) > 0, "pump data")
        require(liquid * steam * p == v * pressure, "pump energy")
        require(Q(7, 20) <= gas <= Q(13, 20) and Q(13, 1000) <= liquid <= Q(7, 400),
                "back work interval")
        check_fields("back work", row, tau=t, theta=h, eta_c=c, eta_t=d,
                     v_f=v, delta_p=pressure, eta_p=p, steam_work=steam,
                     pump_work=liquid * steam, brayton_bwr=gas, rankine_bwr=liquid,
                     advantage=factor)


def check_report(report):
    require(type(report) is dict and set(report) == {
        "theorems", "cycles", "counterexamples", "back_work"}, "certificate sections")
    theorems = prove()
    require(len(theorems) == 12 and report["theorems"] == theorems, "theorem catalogue")
    cycles, examples = report["cycles"], report["counterexamples"]
    require(type(cycles) is dict and cycles.keys() == CYCLES.keys(), "cycle coverage")
    require(type(examples) is dict and examples.keys() == COUNTEREXAMPLES.keys() |
            {"binary32 sign reversal"}, "counterexample coverage")
    for name, inputs in CYCLES.items():
        check_cycle(name, cycles[name], inputs)
    for name, inputs in COUNTEREXAMPLES.items():
        check_cycle(name, examples[name], inputs)
    verify_witness(examples["binary32 sign reversal"])
    check_back_work(report["back_work"])


def check_point(point, words):
    """Use physical work, input heat and BWR with independent scale factors."""
    x, y, a, b = point
    require(65 <= x <= 512 and 65 <= y <= 512 and 1 <= a <= 64 and 1 <= b <= 64,
            "map domain")
    t, h, c, d = (Q(n, 64) for n in point)
    wc = (t - 1) / c
    wt = h * d * (1 - 1 / t)
    heat = h - 1 - wc
    work = wt - wc
    unit = c * t * 64**4
    bwr_unit = c * d * h * 64**3
    expected = (work * unit, unit, work * unit, heat * unit, (wc / wt) * bwr_unit,
                bwr_unit, sign(work), sign((h - wt) - (1 + wc)))
    require(tuple(words) == expected, f"incorrect map output at {point}")


def check_maps():
    seen = set()
    with (ROOT / "data/maps.txt").open(encoding="ascii") as rows:
        for point, line in zip_longest(map_points(), rows):
            require(point is not None and line is not None, "wrong map length")
            values = tuple(map(int, line.split()))
            require(len(values) == 12 and values[:4] == point and point not in seen,
                    "wrong map inputs, order or width")
            require(all(-2**31 <= v < 2**31 for v in values), "word overflow")
            check_point(point, values[4:])
            seen.add(point)
    require(len(seen) == 25228, "map coverage")
    return len(seen)


if __name__ == "__main__":
    data = read_report()
    check_report(data)
    print(f"{len(data['theorems'])} theorems, {len(data['counterexamples'])} counterexamples, "
          f"{len(data['cycles'])} cycle cases, {len(data['back_work'])} back-work comparisons, "
          f"{check_maps()} exact map rows")
