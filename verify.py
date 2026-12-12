"""Verify the certificate contents independently of file generation."""

from fractions import Fraction as F
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import identities
import rounding


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def invalid(token):
    raise ValueError(f"invalid number {token}")


def unique(items):
    result = dict(items)
    require(len(result) == len(items), "duplicate key")
    return result


def load():
    return {path.name: json.loads(path.read_bytes(), parse_float=invalid, parse_constant=invalid,
                                 object_pairs_hook=unique)
            for path in sorted((ROOT / "certificates").iterdir())}


def match(actual, expected, label="record"):
    """Strict schema, including types, list lengths and reduced rational strings."""
    if type(expected) is F:
        expected = str(expected)
    require(type(actual) is type(expected), f"{label} has wrong type")
    if type(expected) is dict:
        require(actual.keys() == expected.keys(), f"{label} fields differ")
        for key in expected:
            match(actual[key], expected[key], key)
    elif type(expected) is list:
        require(len(actual) == len(expected), f"{label} length differs")
        for x, y in zip(actual, expected):
            match(x, y, label)
    else:
        require(actual == expected, f"incorrect {label}")


def check_theorem(record, title, **fields):
    match(record, dict(name=title, kind="theorem", **fields), title)


def check_pi(record):
    # Reconstruct partial sums by a backwards recurrence. Doubling the tangent
    # twice and subtracting atan(1/239) must give tan(pi/4) in the first branch.
    x = F(1, 5)
    for _ in range(2):
        require(0 < x < 1, "tangent branch")
        x = 2*x / (1 - x*x)
    require((239*x - 1) / (239 + x) == 1, "Machin identity")

    def partial(d, terms):
        a = F(0)
        for j in reversed(range(terms)):
            a = F(1, 2*j + 1) - a / d**2
        return a / d

    lower = 16*partial(5, 16) - 4*partial(239, 5)
    upper = 16*partial(5, 17) - 4*partial(239, 4)
    lo, hi = F(3141592653589793238, 10**18), F(3141592653589793239, 10**18)
    left, right = F(103993, 33102), F(104348, 33215)
    require(left < lo < lower < upper < hi < right < F(355, 113), "invalid bounds for pi")
    check_theorem(record, "Rational enclosure of pi", machin=[lower, upper],
                  enclosure=[lo, hi], surrogate=F(355, 113), native_enclosure=[left, right])
    return lo, hi


def check_welding(records):
    require(type(records) is list and len(records) == 7, "welding coverage")
    pi, centre, cooling, times, preheat, heat, sheet = records
    lo, hi = check_pi(pi)
    # Q=2400 W, v=1/250 m/s, H=600000 J/m. Use the conserved
    # products (pi r) Δ = Q/(2k) and (pi t) Δ = H/(2k).
    spatial = F(2400, 70)
    temporal = spatial * 250
    samples, inverse, crossings = [], [], []
    for mm in (5, 10, 20):
        r = F(mm, 1000)
        samples.append(dict(r_m=r, xi_m=-r, sum_m=F(0), pi_rise_K=spatial / r))
    for tc in (500, 650, 800):
        time = temporal / (tc - 50)
        inverse.append(dict(critical_C=tc, pi_distance_m=time / 250))
        crossings.append(dict(critical_C=tc, pi_time_s=time, rate_over_pi=temporal / time**2))
    check_theorem(centre, "Trailing centreline and inverse isotherm",
                  power_W=3000, efficiency=F(4, 5), speed_m_s=F(1, 250), k_W_m_K=35,
                  net_W=F(2400), heat_J_m=F(600000), preheat_C=50,
                  samples=samples, isotherms=inverse)
    check_theorem(cooling, "Centreline cooling at a crossing", crossings=crossings)

    elapsed, ratios = [], []
    for base in (50, 200, 350):
        delta = 800 - base
        duration = temporal * 300 / (delta * (delta - 300))
        inside = 3 * hi < duration < 8 * lo
        require(inside or duration < 3 * lo or duration > 8 * hi, "ambiguous time")
        elapsed.append(dict(preheat_C=base, pi_t85_s=duration,
                            enclosure_s=[duration / hi, duration / lo], inside=inside))
        ratio = F(delta, 750)**2
        ratios.append(dict(preheat_C=base, rise_K=F(delta), ratio=ratio,
                           rate_over_pi=ratio * crossings[-1]["rate_over_pi"]))
    check_theorem(times, "Time from 800 to 500 degrees", window_s=[3, 8], trials=elapsed)
    check_theorem(preheat, "Quadratic preheat reduction", critical_C=800, trials=ratios)

    trials = []
    for base, speed in ((50, 4), (200, 4), (200, 6)):
        line = F(2400000, speed)
        boundary = F(70 * (800 - base)**2, 150)
        hot = line < lo * boundary
        require(hot or line > hi * boundary, "ambiguous heat input")
        trials.append(dict(preheat_C=base, speed_m_s=F(speed, 1000), heat_J_m=line,
                           critical_heat_over_pi=boundary, rate_over_pi=150 * boundary / line,
                           comparison="above" if hot else "below"))
    check_theorem(heat, "Heat input and the cooling limit", critical_C=800,
                  limit_K_s=150, trials=trials)

    crossover = F(20, 1000)**2
    require(crossover * 4000000 * (575 - 200) == 600000, "thickness units")
    thick = 375**2 / temporal
    rows = []
    for mm in (2, 20, 40):
        ratio = F(mm, 20)**2
        rows.append(dict(thickness_m=F(mm, 1000), tau_squared=ratio,
                         sheet_rate_over_pi=thick * ratio, thick_to_sheet=1 / ratio))
    require(hi * thick / 100 < 35 < lo * thick, "thin plate screen")
    check_theorem(sheet, "Thickness and the two limiting rates", preheat_C=200,
                  critical_C=575, capacity_J_m3_K=4000000,
                  critical_thickness_squared_m2=crossover, thick_rate_over_pi=thick, trials=rows)


def check_powder(records):
    require(type(records) is list and len(records) == 3, "powder coverage")
    partition, scaling, example = records
    flags = ("low energy", "narrow", "shallow", "keyhole")
    trials = []
    combinations = set()
    for p, v in ((200, 400), (100, 300), (400, 800), (400, 1000)):
        for w in (100, 99):
            for d in (50, 49):
                tests = (2 * p < v, w < 100, d < 50, p*p > 100*v)
                combinations.add(tests)
                trials.append(dict(power_W=p, speed_mm_s=v, width_um=w, depth_um=d,
                                   energy_J_mm3=F(200*p, v), enthalpy_squared=F(9*p*p, v),
                                   obstructions=[f for f, active in zip(flags, tests) if active]))
    require(len(combinations) == 16, "incomplete partition")
    check_theorem(partition, "Energy, overlap and enthalpy partition",
                  hatch_mm=F(1, 10), layer_mm=F(1, 20), coefficient=9,
                  floor_J_mm3=100, key_limit=30, trials=trials)

    ratios = [dict(factor=s, energy_ratio=F(1), enthalpy_squared_ratio=s,
                   aspect_ratio_factor=s, front_rate_ratio=s)
              for s in (F(i, 2) for i in range(1, 5))]
    check_theorem(scaling, "Simultaneous scaling of power and speed", trials=ratios)

    tracks = []
    for scale in (1, 2):
        power = 200 * scale
        speed = 400 * scale
        n2 = F(900 * scale)
        aspect = F(scale, 2)
        depth = F(60 * scale, 1000)
        require(n2 * speed == 9 * power**2 and 2*aspect * 30**2 == n2, "pool shape")
        require(depth >= F(1, 20) and depth == F(3, 25)*aspect, "overlap")
        require(power * 200 == 100 * speed, "energy density")
        tracks.append(dict(power_W=power, speed_mm_s=speed, line_energy_J_mm=F(1, 2),
                           energy_J_mm3=F(100), enthalpy_squared=n2, depth_mm=depth,
                           depth_to_width=aspect, front_rate_K_s=F(400000 * scale),
                           obstructions=["keyhole"] if n2 > 36**2 else []))
    require(900 < 36**2 < 1800, "missing keyhole transition")
    match(example, dict(name="Equal energy density across the keyhole limit",
                        kind="counterexample", hatch_mm=F(1, 10), layer_mm=F(1, 20),
                        coefficient=9, width_mm=F(3, 25), phi=30, gradient_K_mm=1000,
                        floor_J_mm3=100, key_limit=36, tracks=tracks))


def verify(documents):
    require(documents.keys() == {"welding.json", "powder.json", "rounding.json"}, "file set")
    check_welding(documents["welding.json"])
    check_powder(documents["powder.json"])
    rounding.verify(documents["rounding.json"])


def main():
    identities.verify()
    records = load()
    verify(records)
    kinds = [item["kind"] for items in records.values() for item in items]
    print(f"Verified symbolic identities, {kinds.count('theorem')} theorems "
          f"and {kinds.count('counterexample')} counterexamples")


if __name__ == "__main__":
    main()
