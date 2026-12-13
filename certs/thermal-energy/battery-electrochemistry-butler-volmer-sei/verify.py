"""Check exact identities, all table entries, counterexamples and native answers."""

from fractions import Fraction as Q
import json
from math import isqrt
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"
TABLES = runpy.run_path(str(ROOT / "domain.py"))["TABLES"]
verify_drift = runpy.run_path(str(ROOT / "drift.py"))["verify"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def reject_number(token):
    raise ValueError(f"non-integer JSON number {token}")


def decode(text):
    def unique(items):
        obj = dict(items)
        require(len(obj) == len(items), "duplicate field")
        return obj

    return json.loads(text, object_pairs_hook=unique, parse_float=reject_number,
                      parse_constant=reject_number)


def values(row, names, integers="", optional=""):
    keys = names.split()
    require(type(row) is dict and row.keys() == set(keys), "wrong fields")
    result = []
    for key in keys:
        value = row[key]
        if key in integers.split():
            require(type(value) is int, f"expected integer {key}")
        elif key != optional or value is not None:
            require(type(value) is str and str(Q(value)) == value, f"non-canonical {key}")
            value = Q(value)
        result.append(value)
    return result


def polarisation(case, row):
    j0, u, j, rev, low, high, power, error, tafel = values(
        row, "j0 u j reverse abs_x_lower abs_x_upper power_lower linear_relative_bound tafel_fraction")
    require((j0, u) == case and j0 >= 0 and u > 0, "symmetric inputs")
    p, q = u.numerator, u.denominator
    require(j * p * q == j0 * (p - q) * (p + q) and rev == -j, "symmetric law")
    require(j * (u - 1) >= 0 and (j == 0) == (j0 == 0 or p == q), "current sign")
    d, total = abs(p - q), p + q
    require(low * total == 4 * d and (high - low) * 3 * p * q * total == d**3,
            "logarithm enclosure")
    require(0 <= low <= high and j0 * high <= abs(j), "linear lower estimate")
    require(error * 4 * p * q == d**2 and abs(j) == j0 * low * (1 + error),
            "linear error bound")
    require(power == abs(j) * low and (power > 0) == (j != 0), "dissipation bound")
    require(tafel * max(p, q)**2 == min(p, q)**2 and
            abs(j) == j0 * max(u, 1 / u) * (1 - tafel), "Tafel fraction")
    return j


def rectification(case, row):
    a, b, z = case
    alpha, base, f, r, net, ratio, lo, hi, tail = values(
        row, "alpha z forward reverse rectified ratio match_lower match_upper tafel_fraction")
    require(alpha * b == a and z == base > 1 and 0 < a < b, "asymmetric inputs")
    factor = z**b - 1
    require(f * z**(b - a) == -r * z**a == factor and tail * z**b == 1,
            "asymmetric branches")
    require(net == f + r and ratio == z**(2 * a - b) and f == -ratio * r, "rectification")
    # Prove the bracket by cross multiplication. Check its width and lattice
    # without repeating the generator's bisection.
    require(1 <= lo < hi and (hi - lo) * 2**48 == z**b and
            ((lo - 1) / (hi - lo)).denominator == 1, "matching interval")
    require(lo**b - 1 < f * lo**a and hi**b - 1 >= f * hi**a, "matching residuals")
    if 2 * a == b:
        require(net == 0 and lo < z <= hi, "symmetric match")
    elif 2 * a > b:
        require(net > 0 and z < lo, "larger reverse polarisation")
    else:
        require(net < 0 and z > hi, "smaller reverse polarisation")


def plating(case, row):
    soc, temp, u, ra, bias, rc, wall, last, before, after = values(
        row, "soc temperature equilibrium anode_resistance loss transfer_resistance "
        "wall last_mA margin_before margin_after", "temperature loss last_mA", "margin_before")
    require((soc, temp, bias, rc * temp / 298) == case and ra * temp == 596 and
            u + 120 * soc == 180 and ra > 0 and rc >= 0, "charge inputs")

    def potential(amps):
        return u - ra * amps - (bias + rc * amps)

    require(potential(wall) == 0, "charge ceiling")
    require(after == potential(Q(last + 1, 1000)) <= 0, "first rejected current")
    if u > bias:
        require(last >= 0 and before == potential(Q(last, 1000)) > 0, "last accepted current")
    else:
        require(wall <= 0 and last == -1 and before is None, "no admissible current")


def log_bounds(u):
    # Direct series, without range reduction. Bound the positive tail by
    # pulling out its first denominator, then summing the geometric series.
    s = (u - 1) / (u + 1)
    low = 2 * sum(s**n / n for n in range(1, 128, 2))
    return low, low + 2 * s**129 / (129 * (1 - s**2))


def coupled(case, row):
    soc, temp, vt, e, ra, i0, low, high, last = values(
        row, "soc temperature thermal_voltage equilibrium anode_resistance exchange_amps "
        "u_lower u_upper last_mA", "temperature exchange_amps last_mA")
    require((soc, temp) == case and 2980 * vt == 257 * temp and e + 120 * soc == 180
            and ra * temp == 596 and i0 == 10, "coupled inputs")
    require(1 < low < high < 9 and (high - low) * 2**32 == 1 and
            (low * 2**32).denominator == 1, "dyadic interval")
    i_lo = i0 * (low**2 - 1) / low
    i_hi = i0 * (high**2 - 1) / high
    require(e - ra * i_lo > 2 * vt * log_bounds(low)[1] and
            e - ra * i_hi < 2 * vt * log_bounds(high)[0], "opposite voltage signs")
    require(last <= 1000 * i_lo < 1000 * i_hi <= last + 1, "non-linear current ceiling")


def growth(case, row):
    seed, k, m, root, t, length, retention = values(
        row, "initial k parameter root time length retention", "initial")
    require((seed, k, m) == case and 0 <= m and k > 0 and seed >= 0, "growth inputs")
    require(root >= 0 and root**2 == t and length >= seed and
            (length - seed) * (length + seed) == 2 * k * t, "parabolic growth")
    if seed:
        require(m**2 < 2 * k and (2 * k - m**2) * root == 2 * seed * m, "seeded grid")
    else:
        require(root == m, "unseeded grid")
    require(0 < retention <= 1 and 100 * (1 - retention) == length - seed, "retention")
    return t, length, retention


def balance(case, row):
    n, p, fraction, ratio, margin, surplus = values(
        row, "negative positive fraction ratio margin surplus", "negative positive")
    require((n, p, fraction) == case and n > 0 and p > 0 and 0 <= fraction <= 1, "capacities")
    require(ratio * p == n and margin == (ratio - fraction) * p, "capacity margin")
    require(surplus + min(n, p * fraction) == p * fraction and
            (surplus > 0) == (ratio < fraction), "charge conservation")


def ohmic(case, row):
    v, r, load, i, ce, energy, discharge, power, peak, maximum, g, dt, margin, rise = values(
        row, "ocv resistance load current coulombic energy discharge power peak_current "
        "peak_power conductance headroom heat_margin steady_rise", "headroom")
    require((v, r, load, ce, g, dt) == case and 0 < ce <= 1 and min(v, r, g) > 0
            and 0 <= i * r == v * load <= v and dt >= 0, "ohmic inputs")
    require(energy * (1 + load) == ce * (1 - load) and 0 <= energy <= 1
            and (energy == 1) == (i == 0 and ce == 1), "energy efficiency")
    require(discharge == 1 - load and power == v * i * discharge, "load power")
    require(2 * peak * r == v and 2 * maximum == peak * v
            and maximum - power == r * (i - peak)**2, "power optimum")
    if i == peak:
        require(2 * discharge == 1 and 3 * energy == ce, "efficiencies at peak power")
    require(g * rise == v * i - power and margin == g * (dt - rise)
            and (margin >= 0) == (i**2 <= g * dt / r), "thermal ceiling")


def verify_table(name, rows):
    previous = None
    slope = None
    count = 0
    for case, row in zip(TABLES[name](), rows, strict=True):
        count += 1
        try:
            result = globals()[name](case, row)
            if name == "polarisation":
                if previous and previous[0] == case[0]:
                    require(previous[1] < case[1] and
                            (previous[2] < result if case[0] else previous[2] == result),
                            "ordered current sweep")
                previous = (*case, result)
            if name == "growth":
                t, length, retention = result
                if case[2] == 0:
                    slope = None
                    require(t == 0, "initial time")
                else:
                    t0, length0, retention0 = previous
                    require(t > t0 and length > length0, "ordered growth")
                    new = (retention - retention0) / (t - t0)
                    require(new * (length + length0) * 100 == -2 * case[1] and new < 0
                            and (slope is None or slope < new), "convexity in time")
                    slope = new
                previous = result
        except ValueError as error:
            raise ValueError(f"{name} row {count}: {error}") from error
    return count


def counterexamples(examples):
    expected = {"odd_for_every_alpha", "finite_drive_always_dissipates", "wall_is_admissible",
                "full_transfer_always_fits", "square_time_implies_rational_thickness",
                "half_round_trip_at_peak", "positive_output_implies_thermal_margin",
                "binary32_preserves_charge"}
    require(type(examples) is dict and examples.keys() == expected, "counterexample coverage")
    a, z, f, r, lo, hi = values(examples["odd_for_every_alpha"],
                                "alpha z forward reverse match_lower match_upper",
                                "z match_lower match_upper")
    require(a == Q(2, 3) and z == 2 and f * z == z**3 - 1 == -r * z**2 and f + r != 0,
            "rectification witness")
    require(z < lo < hi == lo + 1 and lo**3 - 1 < f * lo**2 and hi**3 - 1 > f * hi**2,
            "matched-current witness")
    j0, u, j = values(examples["finite_drive_always_dissipates"], "j0 u current", "j0 u current")
    require(u == 3 and j0 == j == 0 and j * u == j0 * (u**2 - 1), "passivation witness")
    names = "equilibrium loss resistance at_wall above_wall above_margin"
    e, loss, ra, wall, above, margin = values(examples["wall_is_admissible"], names, names)
    require((e, loss, ra) == (120, 30, 3) and e - loss == wall * ra and above == wall + 1
            and margin == e - loss - above * ra < 0, "plating boundary witness")
    names = "negative positive surplus"
    n, p, extra = values(examples["full_transfer_always_fits"], names, names)
    require((n, p) == (2900, 3000) and 0 < extra == p - n, "capacity witness")
    names = "initial k time square"
    seed, k, t, square = values(examples["square_time_implies_rational_thickness"], names, names)
    require(seed == k == t == 1 and square == seed**2 + 2 * k * t and
            isqrt(square)**2 < square, "irrational thickness witness")
    v, r, i, out, energy = values(examples["half_round_trip_at_peak"],
                                   "ocv resistance amps discharge energy", "ocv amps")
    require(v == 4 and r == Q(1, 10) and 2 * i * r == v and out * v == v - i * r
            and energy * (v + i * r) == v - i * r and out != energy, "peak witness")
    v, r, i, cooling, heat = values(examples["positive_output_implies_thermal_margin"],
                                    "ocv resistance amps cooling heat", "ocv amps cooling heat")
    require(v == 4 and r == Q(1, 10) and i == 10 and v > i * r and
            heat == i**2 * r == cooling + 1, "thermal witness")
    verify_drift(examples["binary32_preserves_charge"])
    return len(expected)


def check_point(row):
    require(len(row) == 22 and all(type(x) is int for x in row), "native row schema")
    p, q, j0, n, cap, u, amps, ra, eta, length, seed, k, t, r, cooling = row[:15]
    num, den, capacity, voltage, residual, thermal, mask = row[15:]
    require(1 <= p <= 1000 and 1 <= q <= 1000 and 0 <= j0 <= 2000 and
            1 <= n <= 1000000 and 1 <= cap <= 1000000 and
            0 <= u <= 1000000 and 0 <= amps <= 1000 and 1 <= ra <= 2000 and
            0 <= eta <= 1000000 and 0 <= length <= 30000 and 0 <= seed <= 30000 and
            0 <= k <= 1000 and 0 <= t <= 500000 and 1 <= r <= 2000 and
            0 <= cooling <= 2000000000, "native bounds")
    require(num == j0 * (p - q) * (p + q) and den == p * q, "cleared current")
    require(capacity + cap == n and voltage + amps * ra + eta == u, "charge margins")
    require(residual + seed**2 + 2 * k * t == length**2 and thermal + amps**2 * r == cooling,
            "growth and heat")
    require(mask == (int(capacity >= 0) + 2 * (voltage > 0) + 4 * (residual == 0)
                     + 8 * (thermal >= 0)), "decision bits")


def native_answers():
    masks = set()
    count = 0
    with (DATA / "points.tsv").open(encoding="ascii") as stream:
        for count, line in enumerate(stream, 1):
            row = tuple(map(int, line.split("\t")))
            check_point(row)
            masks.add(row[-1])
    require(count == 16387 and masks == set(range(16)), "point coverage")
    return count


def main():
    names = runpy.run_path(str(ROOT / "identities.py"))["prove"]()
    require(len(set(names)) == len(names) == 15, "theorem coverage")
    total = 0
    for name in TABLES:
        with (DATA / (name + ".jsonl")).open(encoding="ascii") as stream:
            total += verify_table(name, map(decode, stream))
    require(total == 1718, "table coverage")
    count = counterexamples(decode((DATA / "counterexamples.json").read_text(encoding="ascii")))
    print(f"Verified {len(names)} theorems, {count} counterexamples, {total} rational rows, "
          f"{native_answers()} native points")


if __name__ == "__main__":
    main()
