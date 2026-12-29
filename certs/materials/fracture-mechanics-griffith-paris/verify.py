"""Independent checks of the published witnesses. No generator or oracle import."""

import json
import re
import runpy
import sys
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
verify_words = runpy.run_path(str(ROOT / "binary32.py"))["verify"]


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def unique(items):
    result = dict(items)
    require(len(items) == len(result), "duplicate field")
    return result


def reject(value):
    raise ValueError(f"non-integer JSON number {value}")


def fields(row, names):
    require(type(row) is dict and set(row) == set(names.split()), f"expected {names}")


def rational(value):
    require(type(value) is str and len(value) <= 256, "expected rational string")
    require(re.fullmatch(r"-?[0-9]+(?:/[1-9][0-9]*)?", value), "invalid rational syntax")
    result = Q(value)
    require(str(result) == value, "non-canonical rational")
    return result


def match(row, **expected):
    """Require exact types and complete fields, including boolean/integer distinction."""
    fields(row, " ".join(expected))
    for key, value in expected.items():
        if type(value) is Q:
            value = str(value)
        require(type(row[key]) is type(value) and row[key] == value, f"incorrect {key}")


def pi_bounds(record):
    # tan(4 atan(1/5) - atan(1/239)) = 1 by two doublings.
    # The angle is in (0, 4/5), so this identifies pi/4 uniquely.
    t = Q(1, 5)
    for _ in range(2):
        t = 2*t / (1-t*t)
    require((239*t - 1) / (239+t) == 1, "Machin identity")

    def atan(q):
        term = Q(1, q)
        total = Q(0)
        for j in range(16):
            total += term / (2*j + 1)
            term /= -q*q
        return total, total + term / 33

    a, b = atan(5)
    c, d = atan(239)
    low, high = rational(record["lower"]), rational(record["upper"])
    match(record, lower=low, upper=high, native_lower=Q(333, 106), native_upper=Q(355, 113))
    require(Q(333, 106) < low < 16*a-4*d < 16*b-4*c < high < Q(355, 113),
            "pi outside enclosure")
    require(high-low == Q(1, 10**15) and (low * 10**15).denominator == 1, "pi grid")
    return low, high


def griffith(row, nu):
    fields(row, "inputs plane_stress plane_strain")
    match(row["inputs"], E=70000, sigma=50, gamma=Q(1, 10000), a=Q(1, 1000), nu=nu)
    free, fixed = row["plane_stress"], row["plane_strain"]
    for state, factor in ((free, 1), (fixed, 1-nu**2)):
        modulus = rational(state["E_prime"])
        g = rational(state["G_over_pi"])
        critical = rational(state["critical_sigma2_times_pi"])
        match(state, E_prime=modulus, G_over_pi=g, critical_G=Q(1, 5000),
              critical_sigma2_times_pi=critical)
        require(modulus * factor == 70000 and g * modulus * 1000 == 50**2, "Irwin")
        require(critical * 5 == modulus, "Griffith surface work")
    if nu:
        require(rational(free["E_prime"]) < rational(fixed["E_prime"]) and
                rational(free["G_over_pi"]) > rational(fixed["G_over_pi"]), "constraint")
    else:
        require(free == fixed, "zero Poisson ratio")


def size(row, low, high):
    fields(row, "inputs a initial doubled")
    match(row["inputs"], Y=Q(6, 5), sigma=100, toughness2=900, strength=450)
    require(rational(row["a"]) == Q(1, 100), "initial crack length")
    for name, length, state in (("initial", 1, "subcritical"), ("doubled", 2, "critical or above")):
        flaw = row[name]
        k = rational(flaw["K2_over_pi"])
        margin = rational(flaw["margin2_times_pi"])
        stress = rational(flaw["fracture_sigma2_times_pi"])
        transition = rational(flaw["transition_a_times_pi"])
        match(flaw, K2_over_pi=k, margin2_times_pi=margin, state=state,
              fracture_sigma2_times_pi=stress, transition_a_times_pi=transition)
        require(k * 100 == 120**2 * length and k * margin == 900, "squared margin")
        require(stress == 100**2 * margin and transition * 540**2 == 900, "critical values")
        require(transition * 100 < length * low and stress < 450**2 * low, "below yield")
        require(high < margin if length == 1 else low > margin, "fracture crossing")
    require(2*rational(row["doubled"]["margin2_times_pi"]) ==
            rational(row["initial"]["margin2_times_pi"]), "doubling")


def plasticity(row, counter):
    match(row["inputs"], Y=1, sigma=225, a=Q(1, 100), strength=450, limit=Q(1, 10))
    r = rational(row["stress_radius"])
    match(row, inputs=row["inputs"], stress_radius=r, strain_radius=r/3,
          stress_within_limit=False, strain_within_limit=True)
    require(200 * r * 450**2 == 225**2 and r/3 < Q(1, 1000) < r, "zone limit")
    net = rational(counter["net_stress"])
    match(counter, half_width=Q(1, 10), net_stress=net, stress_screen_passed=False)
    require(net * 9 == 225 * 10 and net < 450, "net-section counterexample")


def log_five():
    # Independent, unreduced series for 2 atanh(2/3) with a geometric tail.
    x = Q(2, 3)
    low = sum(2*x**k/k for k in range(1, 101, 2))
    return low, low + 2*x**101 / (101 * (1-x*x))


def integration(row, m, low, high):
    fields(row, "inputs primitive scaled_life cycles_lower cycles_upper")
    inverse = 10000 if m == 4 else 500
    C = Q(1, 10**(m+7))
    match(row["inputs"], m=m, C=C, Y=Q(6, 5), delta=80, a0=Q(1, inverse), ac=Q(1, 100))
    # Differentiate the claimed primitive in u = sqrt(a). In the logarithmic
    # case d log(u)/du = u^-1, otherwise d u^p/du = p u^(p-1).
    primitive = row["primitive"]
    p, factor = primitive["power"], rational(primitive["coefficient"])
    require(type(p) is int and p-1 == 1-m, "wrong exponent of u")
    match(primitive, power=p, coefficient=factor, logarithmic=p == 0)
    require(factor * (p if p else 1) == 2, "incorrect primitive")
    life = row["scaled_life"]
    k = rational(life["coefficient"])
    product = k * C * 96**m
    if m == 2:
        match(life, coefficient=k, log_argument=Q(5))
        require(2 * product == factor, "log coefficient")
        x, y = log_five()
        left, right = k*x/high, k*y/low
    elif m == 3:
        match(life, coefficient=k, first_radicand=Q(inverse), last_radicand=Q(100))
        require(product == -factor, "inverse root coefficient")
        # Enclose sqrt(500) - 10 and pi^(3/2) by squaring on a finer grid.
        scale = 10**25
        def bracket(value):
            n = isqrt((value * scale**2) // 1)
            return Q(n, scale), Q(n+1, scale)
        a, b = bracket(inverse)
        left = k*(a-10)/bracket(high**3)[1]
        right = k*(b-10)/bracket(low**3)[0]
    else:
        match(life, coefficient=k)
        require(product == factor * (100 - inverse), "reciprocal endpoints")
        left, right = k/high**2, k/low**2
    l, h = rational(row["cycles_lower"]), rational(row["cycles_upper"])
    require(0 < l <= left <= right <= h and h-l == Q(1, 10**6)
            and (l*10**6).denominator == 1, "cycle enclosure")
    return k


def fatigue(row, reverse):
    fields(row, "inputs cases")
    match(row["inputs"], Y=1, minimum=20, maximum=100, threshold2_over_pi=16)
    cases = row["cases"]
    require(type(cases) is list and len(cases) == 3, "threshold coverage")
    for sample, den in zip(cases, (500, 400, 320)):
        match(sample, a=Q(1, den), R=Q(1, 5), effective_range=Q(80),
              delta_K2_over_pi=Q(6400, den), arrested=6400 <= den * 16)
    match(reverse["inputs"], Y=1, minimum=-50, maximum=100, a=Q(1, 100), threshold2_over_pi=16)
    ratio = rational(reverse["naive_to_effective_rate_m4"])
    match(reverse, inputs=reverse["inputs"], R=Q(-1, 2), effective_range=Q(100),
          delta_K2_over_pi=Q(100), arrested=False, nominal_range=150,
          naive_to_effective_rate_m4=ratio)
    require(ratio > 1 and ratio * 100**4 == 150**4, "closure overprediction")


def wall(row, counter, low, high):
    fields(row, "inputs screens toughness2_over_pi boundary")
    match(row["inputs"], Y=Q(6, 5), sigma=100, toughness2=900)
    require(type(row["toughness2_over_pi"]) is int and row["toughness2_over_pi"] == 144,
            "scaled toughness")
    for key, count in (("screens", 2), ("boundary", 3)):
        require(type(row[key]) is list and len(row[key]) == count, "wall cases")
    limit = Q(900, 120**2)
    require(high/100 < limit < low/50, "wall crossover")
    for screen, den, state in zip(row["screens"], (100, 50), ("subcritical", "critical or above")):
        match(screen, t=Q(1, den), K2_over_pi=Q(14400, den), state=state,
              critical_t_times_pi=limit)
    for sample, length in zip(row["boundary"], (9, 10, 11)):
        match(sample, t=Q(length, 1000), margin_over_pi=Q(144*(10-length), 10),
              subcritical=length < 10)
    match(counter, state=row["screens"][0]["state"], leak_rate=Q(1, 2), detection_limit=1)
    require(rational(counter["leak_rate"]) < counter["detection_limit"], "leak sensitivity")


def verify(document):
    fields(document, "theorems counterexamples")
    t, c = document["theorems"], document["counterexamples"]
    fields(t, "pi_bounds griffith_irwin size_effect small_scale_yielding paris_2 paris_3 "
              "paris_4 initial_flaw_sensitivity fatigue_threshold leak_before_break_screen")
    fields(c, "zero_poisson failed_screen_below_net_yield finite_endpoint negative_R "
              "undetected_leak binary32")
    lo, hi = pi_bounds(t["pi_bounds"])
    griffith(t["griffith_irwin"], Q(3, 10))
    griffith(c["zero_poisson"], Q(0))
    size(t["size_effect"], lo, hi)
    plasticity(t["small_scale_yielding"], c["failed_screen_below_net_yield"])
    for m in (2, 3, 4):
        k = integration(t[f"paris_{m}"], m, lo, hi)
    match(t["initial_flaw_sensitivity"], infinite_endpoint_coefficient=k*100/99,
          finite_fraction=Q(99, 100), half_initial_ratio=2 + Q(1, 99))
    match(c["finite_endpoint"], a0=1, ac=2, ratio=Q(2*2-1, 2-1))
    fatigue(t["fatigue_threshold"], c["negative_R"])
    wall(t["leak_before_break_screen"], c["undetected_leak"], lo, hi)
    verify_words(c["binary32"])
    return len(t), len(c)


def read(raw):
    return json.loads(raw, object_pairs_hook=unique, parse_float=reject, parse_constant=reject)


if __name__ == "__main__":
    path = Path(sys.argv[1]) if len(sys.argv) == 2 else ROOT / "certs" / "fracture.json"
    try:
        require(len(sys.argv) <= 2, "expected at most one certificate path")
        counts = verify(read(path.read_bytes()))
    except (KeyError, ValueError, TypeError, ArithmeticError, OSError) as exc:
        sys.exit(f"rejected certificate: {exc}")
    print("Verified %d theorems and %d counterexamples" % counts)
