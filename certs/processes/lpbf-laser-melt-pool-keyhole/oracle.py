"""Reconstruct the certificates in memory and compare their canonical bytes."""

import hashlib
import json
import struct
from fractions import Fraction as Q
from math import isqrt


def require(test, detail):
    if not test:
        raise ValueError(detail)


# Power (10 W), absorption (tenths), sensible heat (GJ/m³), diffusivity
# (mm²/s), speed (100 mm/s), radius (10 µm), boiling/melting (tenths),
# hatch, layer, width, depth, length (µm), melting point (K).
FIELDS = "p a g alpha u s k h t w d l tm".split()
MAXIMA = (50, 10, 10, 80, 30, 10, 30, 200, 200, 200, 200, 1000, 3000)
BASE = dict(zip(FIELDS, (12, 3, 7, 4, 8, 5, 18, 90, 30, 150, 45, 400, 1700)))
ROWS = 262143


def validate(row):
    require(type(row) is dict and row.keys() == set(FIELDS), "invalid fields")
    for field, cap in zip(FIELDS, MAXIMA):
        minimum = {"tm": 301, "k": 11}.get(field, 1)
        x = row[field]
        require(type(x) is int and minimum <= x <= cap, "invalid " + field)


def arctan_bounds(q):
    # Alternating series for arctan(1/q), consecutive partial sums.
    even = sum(Q((-1)**j, (2*j + 1) * q**(2*j + 1)) for j in range(24))
    return even, even + Q(1, 49 * q**49)


def pi_bounds():
    a, b = arctan_bounds(5)
    c, d = arctan_bounds(239)
    low, high = 16*a - 4*d, 16*b - 4*c
    scale = 10**24
    n = low * scale // 1
    require(n < low * scale < high * scale < n + 1, "Machin enclosure")
    return Q(n, scale), Q(n + 1, scale)


PI_LO, PI_HI = pi_bounds()


def constants():
    # The oracle never uses either native surrogate to classify a row.
    high = Q(1077136747, 33398)
    max_ap2 = (MAXIMA[0] * MAXIMA[1])**2
    error = high - 10**6 / PI_HI**3
    require(10**6 / PI_LO**3 < high, "upper heat bound")
    require(0 < error * high.denominator * max_ap2 < 1, "heat separation")
    lower, upper = Q(333, 106), Q(355, 113)
    require(lower < PI_LO < PI_HI < upper, "track enclosure")
    require(355*106 - 333*113 == 1 and MAXIMA[9] < 106+113, "Farey gap")
    p, a, g, alpha, u, s, k, h, t, w, d, length, tm = MAXIMA
    factors = [(p*a)**2, high.numerator, (g*k*s)**2, alpha*u*s*high.denominator]
    products = [factors[0]*factors[1], factors[2]*factors[3]]
    short = [(h*d)**2 + (t*w)**2, (w*d)**2, length*113, w*355, 2*d, alpha*(tm-300)]
    require(max(factors + short) < 2**32 and max(products) < 2**63, "lane overflow")
    return dict(pi=[PI_LO, PI_HI], machin_terms=[24, 25],
                heat_upper=high, max_scaled_error=error*high.denominator*max_ap2,
                ball_bracket=[lower, upper], minimum_interior_denominator=106+113,
                max_factors=factors, max_products=products, max_short=short)


def above(x, lo, hi):
    """Strict comparison with a constant strictly between lo and hi."""
    require(x <= lo or x >= hi, "unresolved interval")
    return x >= hi


def analyse(row):
    validate(row)
    p, a, g, alpha, u, s, k, h, t, w, d, length, tm = (row[f] for f in FIELDS)
    # Work in SI before clearing pi from the square of normalised enthalpy.
    power, absorbed, hs = 10*p, Q(a, 10), 10**9*g
    diffusivity, speed, radius = Q(alpha, 10**6), Q(u, 10), Q(s, 10**5)
    heat = (absorbed * power)**2 / (hs**2 * diffusivity * speed * radius**3)
    ratio = Q(k, 10)
    key = above(heat / ratio**2, PI_LO**3, PI_HI**3)
    score = Q(h, w)**2 + Q(t, d)**2
    gap = (w*d)**2 - (h*d)**2 - (t*w)**2
    require(1 - score == Q(gap, (w*d)**2), "overlap clearing")
    ball = above(Q(length, w), PI_LO, PI_HI)
    lack = score > 1
    defects = int(key) + 2*lack + 4*ball
    rate = (tm - 300) * diffusivity / Q(d, 10**6)**2
    mask = (defects or 8) + 16*(Q(d, w) > Q(1, 2)) + 32*(rate > 10**6)
    return dict(grid=row, pi_times_enthalpy_squared=heat,
                enthalpy_squared_bounds=[heat / PI_HI, heat / PI_LO],
                critical_squared_bounds=[(ratio*PI_LO)**2, (ratio*PI_HI)**2],
                boiling_K=ratio*tm, conduction=not key, keyhole=key,
                energy_J_mm3=Q(power, 100*u) / (Q(h, 1000)*Q(t, 1000)),
                overlap=score, overlap_slack_um4=gap, lack_of_fusion=lack,
                depth_width=Q(d, w), length_width=Q(length, w), balling=ball,
                cooling_K_s=rate, feasible=not defects, mask=mask)


def limits(row):
    """Last admissible grid values when varying one coordinate at a time."""
    data = analyse(row)
    w, d, t = row["w"], row["d"], row["t"]
    hmax = isqrt(max(0, w*w*(d*d-t*t) // (d*d)))
    lmax = int(w*PI_LO)
    require(lmax == int(w*PI_HI), "track floor")
    c = (Q(row["k"], 10)*row["p"])**2 / data["pi_times_enthalpy_squared"]
    pmax = isqrt(int(c * PI_LO**3))
    require(pmax == isqrt(int(c * PI_HI**3)), "power floor")
    return {"p": min(pmax, MAXIMA[0]), "h": hmax, "l": lmax}


def process_window():
    inputs = {"sound": BASE, "keyhole": dict(BASE, p=24, u=16),
              "lack": dict(BASE, h=135, t=20), "balling": dict(BASE, l=472),
              "contact": dict(BASE, t=36), "semicircle": dict(BASE, d=75, t=60),
              "below_pi": dict(BASE, w=106, l=333, h=60),
              "above_pi": dict(BASE, w=113, l=355, h=60)}
    cases = {label: analyse(row) for label, row in inputs.items()}
    for label, defect in zip(inputs, (0, 1, 2, 4, 0, 0, 0, 4)):
        require(cases[label]["mask"] & 7 == defect, "wrong regime " + label)
    for label in ("sound", "keyhole", "lack"):
        require(cases[label]["energy_J_mm3"] == Q(500, 9), "energy invariance")
    for label in ("contact", "semicircle"):
        require(cases[label]["overlap"] == 1, "exact contact")
    # Near the thermal boundary, a change of one in the denominator of
    # the native multiplier exposes the wrong side on one of these rows.
    cases["close_conduction"] = analyse(dict(BASE, p=17, a=5, g=2, k=28, s=6, alpha=43))
    cases["close_keyhole"] = analyse(dict(BASE, p=17, g=4, k=16, s=8, alpha=10, u=4))
    require(cases["close_conduction"]["mask"] == 40, "near conduction")
    require(cases["close_keyhole"]["mask"] == 33, "near keyhole")
    cap = limits(BASE)
    for f, defect in (("p", 1), ("h", 2), ("l", 4)):
        for step in (0, 1):
            witness = analyse(dict(BASE, **{f: cap[f]+step}))
            require(witness["mask"] & 7 == step*defect, "grid boundary " + f)
            cases[f + ("_outside" if step else "_inside")] = witness
    # Combining individually admissible coordinates preserves all tests here
    # because each test depends on just one of these three coordinates.
    corner = dict(BASE, **cap)
    require(analyse(corner)["feasible"], "joint boundary")
    cases["corner"] = analyse(corner)
    bad = dict(corner, p=cap["p"]+1, h=cap["h"]+1, l=cap["l"]+1)
    cases["all_three"] = analyse(bad)
    require(cases["all_three"]["mask"] & 7 == 7, "joint failure")
    # Even the smallest legal hatch fails when t = D. The other two
    # coordinates cannot restore overlap, so this entire slice is empty.
    empty = dict(BASE, t=BASE["d"], h=1)
    require(limits(empty)["h"] == 0, "empty hatch interval")
    cases["no_hatch"] = analyse(empty)
    require(cases["no_hatch"]["lack_of_fusion"], "no positive hatch")
    require(limits(dict(BASE, a=1, k=30))["p"] == MAXIMA[0], "power cap")
    return dict(maxima=cap, empty_slice_maxima=limits(empty), cases=cases)


def properties():
    # Illustrative dimensioned inputs. Geometries are supplied inputs
    # for a conditional comparison, never an inference from the alloy name.
    rows = {
        "IN718": dict(BASE, alpha=3, tm=1600, d=60, l=330, k=19),
        "316L": dict(BASE, d=55, l=360),
        "Ti-6Al-4V": dict(BASE, alpha=6, tm=1900, d=50, l=390, g=5, a=4),
        "AlSi10Mg": dict(BASE, alpha=50, tm=850, d=45, l=420, g=2, a=2, k=30)
    }
    samples = {}
    for label, row in rows.items():
        data = analyse(row)
        # Hold the geometry fixed to isolate the two thermal inputs.
        fixed = analyse(dict(row, d=50, l=400))
        data["fixed_geometry_K_s"] = fixed["cooling_K_s"]
        deeper = analyse(dict(row, d=2*row["d"]))
        require(deeper["cooling_K_s"] * 4 == data["cooling_K_s"], "depth scaling")
        require(deeper["depth_width"] == 2*data["depth_width"], "aspect scaling")
        require(analyse(dict(row, alpha=row["alpha"]+1))["cooling_K_s"]
                > data["cooling_K_s"], "diffusivity order")
        samples[label] = data
    order = list(rows)
    for x, y in zip(order, order[1:]):
        for field in ("cooling_K_s", "fixed_geometry_K_s", "length_width"):
            require(samples[x][field] < samples[y][field], field + " order")
        require(samples[x]["depth_width"] > samples[y]["depth_width"], "depth order")
    scaling = {}
    for label, params, expected in (
            ("power", {"p": 24}, Q(4)), ("speed", {"u": 16}, Q(1, 2)),
            ("radius", {"s": 10}, Q(1, 8)),
            ("combined", {"p": 18, "u": 12, "s": 6}, Q(125, 144))):
        row = dict(BASE, **params)
        result = analyse(row)["pi_times_enthalpy_squared"]
        change = result / analyse(BASE)["pi_times_enthalpy_squared"]
        require(change == expected, "enthalpy scaling " + label)
        scaling[label] = dict(changes=params, squared_ratio=change)
    return dict(samples=samples, increasing_rate_order=order, scaling_from_sound=scaling)


def binary32(x):
    """Round a positive, normal-range rational to nearest with ties to even."""
    exponent = x.numerator.bit_length() - x.denominator.bit_length()
    if x < Q(2)**exponent:
        exponent -= 1
    scaled = x * Q(2)**(23 - exponent)
    significand, remainder = divmod(scaled.numerator, scaled.denominator)
    halfway = 2 * remainder == scaled.denominator
    if 2 * remainder > scaled.denominator or (halfway and significand % 2):
        significand += 1
    if significand == 1 << 24:
        significand >>= 1
        exponent += 1
    require(-126 <= exponent <= 127 and 2**23 <= significand < 2**24, "normal range")
    bits = ((exponent + 127) << 23) | (significand - 2**23)
    return significand * Q(2)**(exponent - 23), f"{bits:08x}"


def rounding():
    require(binary32(1 + Q(1, 2**24))[0] == 1, "even tie")
    require(binary32(1 + Q(3, 2**24))[0] == 1 + Q(1, 2**22), "odd tie")
    witness = analyse(dict(BASE, h=140, w=198, t=99, d=140))
    trace = []

    def rounded(label, x):
        result, word = binary32(x)
        trace.append(dict(operation=label, exact=x, rounded=result, bits=word))
        return result

    row = witness["grid"]
    x = rounded("h/W", Q(row["h"], row["w"]))
    y = rounded("t/D", Q(row["t"], row["d"]))
    xx = rounded("x*x", x*x)
    yy = rounded("y*y", y*y)
    total = rounded("xx+yy", xx+yy)
    require(witness["overlap_slack_um4"] == -4, "rounding witness gap")
    require(total == 1 - Q(1, 2**24) < 1 < witness["overlap"], "rounded overlap")
    require(witness["mask"] & 7 == 2, "only overlap fails")
    return dict(exact=witness, trace=trace, rounded_feasible=total <= 1)


# The large batch uses arbitrary-precision integer interval comparisons.
# These are the cubed endpoints themselves, with no fit to machine words.
CUBE_LO, CUBE_HI = PI_LO**3, PI_HI**3


def integer_mask(row):
    p, a, g, alpha, u, s, k, h, t, w, d, length, tm = row
    # AP in W, v in mm/s, spot in micrometres. Compare pi^3 with
    # 10^9 (AP)^2 / (g^2 alpha v sigma^3 (k/10)^2).
    num = 10**11 * (p*a)**2
    den = g*g * alpha * (100*u) * (10*s)**3 * k*k
    key = num * CUBE_HI.denominator >= den * CUBE_HI.numerator
    require(key or num * CUBE_LO.denominator <= den * CUBE_LO.numerator,
            "heat interval unresolved")
    ball = length * PI_HI.denominator >= w * PI_HI.numerator
    require(ball or length * PI_LO.denominator <= w * PI_LO.numerator,
            "length interval unresolved")
    lack = h**2 * d**2 > (d**2 - t**2) * w**2
    decision = key + 2*lack + 4*ball
    return (decision or 8) + 16*(d+d > w) + 32*(alpha*tm > d*d + 300*alpha)


def edge_rows(window, alloys, rounded):
    for data in [*window["cases"].values(), *alloys["samples"].values(), rounded["exact"]]:
        yield tuple(data["grid"][f] for f in FIELDS)
    for change in alloys["scaling_from_sound"].values():
        row = dict(BASE, **change["changes"])
        yield tuple(row[f] for f in FIELDS)
    yield MAXIMA
    yield (1,)*6 + (11,) + (1,)*5 + (301,)
    # Extrinsic diagnostics exactly on both thresholds and adjacent to them.
    for d in (49, 50, 51):
        for tm in (924, 925, 926):
            row = dict(BASE, w=100, d=d, tm=tm)
            yield tuple(row[f] for f in FIELDS)
    # Both nearest tracks about pi for every permitted width.
    for w in range(1, 201):
        for length in (int(w*PI_LO), int(w*PI_HI)+1):
            yield (12, 3, 7, 4, 8, 5, 18, 1, 1, w, 100, length, 1700)


def batch(edges):
    # A counter digest gives reproducible independent input columns. Half
    # the rows use small h,t to keep sound tracks well represented.
    columns = [[] for _ in range(len(FIELDS)+1)]
    histogram = {}
    for i in range(ROWS):
        if i < len(edges):
            row = edges[i]
        else:
            words = struct.unpack("<16H", hashlib.sha256(struct.pack("<I", i)).digest())
            row = [1 + x % bound for x, bound in zip(words, MAXIMA)]
            row[6] = 11 + words[6] % 20
            row[-1] = 301 + words[12] % 2700
            if i % 2:
                row[7] = 1 + words[7] % 60
                row[8] = 1 + words[8] % 45
        mask = integer_mask(row)
        if i < len(edges) or i % 509 == 0:
            exact = analyse(dict(zip(FIELDS, row)))
            require(mask == exact["mask"], "batch disagreement")
        histogram[mask] = histogram.get(mask, 0) + 1
        for column, value in zip(columns, row):
            column.append(value)
        columns[-1].append(mask)
    require(set(histogram) == {x+y for x in range(1, 9) for y in (0, 16, 32, 48)},
            "incomplete masks")
    blob = struct.pack("<8sI", b"LPBFv001", ROWS) + b"".join(
        struct.pack(f"<{ROWS}I", *column) for column in columns)
    return dict(rows=ROWS, edges=len(edges), columns=FIELDS+["expected"],
                histogram=histogram, sha256=hashlib.sha256(blob).hexdigest()), blob


def canonical(data):
    return (json.dumps(data, indent=2, sort_keys=True, default=str) + "\n").encode()


def artefacts():
    window, alloys, rounded = process_window(), properties(), rounding()
    for name, data in (("bounds", constants()), ("window", window),
                       ("properties", alloys), ("binary32", rounded)):
        yield "certificates/" + name + ".json", canonical(data)
    info, blob = batch(list(edge_rows(window, alloys, rounded)))
    yield "certificates/batch.json", canonical(info)
    yield "build/batch.bin", blob


def compare(path, data):
    with open(path, "rb") as source:
        require(source.read() == data, "different bytes in " + path)


def write(path, data):
    with open(path, "wb") as target:
        target.write(data)


def replay(install=False, table=False):
    emit = write if install else compare
    sums = []
    for name, data in artefacts():
        if name == "build/batch.bin":
            if table:
                write(name, data)
        else:
            emit(name, data)
            sums.append(f"{hashlib.sha256(data).hexdigest()}  {name}\n")
    emit("SHA256SUMS", "".join(sorted(sums, key=lambda s: s.split()[1])).encode())
    print(f"Exact oracle passed, {len(sums)} certificates, {ROWS} rows")


if __name__ == "__main__":
    replay()
