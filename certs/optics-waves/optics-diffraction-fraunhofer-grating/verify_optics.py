"""Check grating, envelope, reflection and spectral certificates over Q."""

import json
from collections import Counter
from copy import deepcopy
from fractions import Fraction as Q
from itertools import product
from math import isqrt
from pathlib import Path

DATA = Path(__file__).with_name("data")


class Invalid(ValueError):
    """The witness failed an exact check."""


def require(ok, rule):
    if not ok:
        raise Invalid(rule)


def fields(obj, names):
    require(type(obj) is dict and obj.keys() == set(names.split()), "record fields")


def integer(x):
    require(type(x) is int, "integer required")
    return x


def rational(x):
    require(type(x) is str, "rational string required")
    try:
        y = Q(x)
    except (ValueError, ZeroDivisionError) as exc:
        raise Invalid("invalid fraction") from exc
    require(str(y) == x, "fraction must be canonical")
    return y


def geometry(row):
    d, s = rational(row["d"]), rational(row["incident"])
    require(d > 0 and abs(s) <= 1, "incident geometry")
    return d, s


def phase_match(d, s, m, lam, out):
    require(lam > 0 and (out - s)*d == m*lam, "grating equation")


def grating(row, counts):
    fields(row, "d a incident wavelength lo hi count orders")
    d, s = geometry(row)
    a, lam = rational(row["a"]), rational(row["wavelength"])
    require(0 < a < d and lam > 0, "dimensions")
    # |m| lambda > 2d cannot occur between two sines in [-1,1].
    # The scan compares signed tangential path lengths, without solving for angle.
    radius = (2*d) // lam
    require(radius <= 24, "geometry outside certificate grid")
    allowed = [m for m in range(-radius, radius + 1) if -d <= s*d + m*lam <= d]
    lo, hi = integer(row["lo"]), integer(row["hi"])
    require((lo, hi, integer(row["count"])) == (allowed[0], allowed[-1], len(allowed)),
            "order scan")
    require(hi <= d*(1-s)/lam < hi+1 and lo-1 < -d*(1+s)/lam <= lo, "floor and ceil")
    if s == 0 and d < lam:
        require(allowed == [0] and 1 - (lam/d)**2 < 0, "all nonzero orders decay")
        counts["subwave"] += 1
    orders = row["orders"]
    require(type(orders) is list and len(orders) == len(allowed) + 4, "scan guards")
    period, step = (d/a).as_integer_ratio()
    for m, rec in enumerate(orders, lo - 2):
        fields(rec, "m sine kz2_over_k2 alpha_over_pi missing sinc2_bounds")
        require(integer(rec["m"]) == m, "order sequence")
        out = rational(rec["sine"])
        phase_match(d, s, m, lam, out)
        kz = rational(rec["kz2_over_k2"])
        require(kz * d*d == (d - d*s - m*lam)*(d + d*s + m*lam), "dispersion")
        require((kz < 0) == (m not in allowed) == (abs(out) > 1), "cutoff")
        require((kz == 0) == (abs(out) == 1), "grazing")
        phase = rational(rec["alpha_over_pi"])
        require(phase * lam == a*(out - s), "single-slit phase")
        extinguished = m != 0 and m % period == 0
        require(rec["missing"] is extinguished, "missing order")
        require((phase != 0 and phase % 1 == 0) == extinguished, "sinc zero")
        bounds = rec["sinc2_bounds"]
        require(type(bounds) is list and len(bounds) == 2, "envelope interval")
        low, high = map(rational, bounds)
        if m == 0:
            require(low == high == 1, "central limit")
        elif extinguished:
            require(low == high == 0, "extinction")
        else:
            # By concavity sin(pi r) >= 2r for 0 <= r <= 1/2, and pi < 4.
            # Use integer residues to compute the distance to the nearest integer.
            j = m * step
            residue = min(j % period, -j % period)
            require(0 < low < high == 1 and 4*j*j*low == residue**2, "positive envelope")
        counts["orders"] += 1
        counts["evanescent"] += kz < 0
        counts["grazing"] += kz == 0
        counts["missing_in_band"] += extinguished and kz >= 0
    return d, lam, d/a, s


def irrational(row, counts):
    fields(row, "ratio_squared m phase_squared lower")
    r, m = rational(row["ratio_squared"]), integer(row["m"])
    require(r > 1 and m != 0, "noncentral order")
    require(isqrt(r.numerator)**2 != r.numerator or isqrt(r.denominator)**2 != r.denominator,
            "irrational ratio")
    h, k = rational(row["phase_squared"]), integer(row["lower"])
    require(r*h == m*m and k >= 0 and k*k < h < (k+1)**2, "strictly between envelope zeros")
    return r, m


def rayleigh(row, counts):
    fields(row, "n m wavelength d incident power delta fsr edge_sine trials")
    d, s = geometry(row)
    n, m = integer(row["n"]), integer(row["m"])
    lam, delta, width = map(rational, (row["wavelength"], row["delta"], row["fsr"]))
    require(n >= 2 and m != 0 and lam > 0 and delta > 0 and width > 0, "spectral domain")
    power = integer(row["power"])
    require(power * delta == lam and power == abs(m)*n, "resolving power")
    # At this angle the long end in order m meets the short end in the
    # next order of the same sign. Check both grating equations separately.
    edge = rational(row["edge_sine"])
    require(abs(edge) <= 1, "FSR edge outside propagating range")
    phase_match(d, s, m, lam + width, edge)
    phase_match(d, s, m + (1 if m > 0 else -1), lam, edge)
    require(width*abs(m) == lam, "spectral width")
    trials = row["trials"]
    require(type(trials) is list and len(trials) == 6, "trial count")
    for trial, step in zip(trials, (-3, -2, -1, 1, 2, 3)):
        fields(trial, "wavelength sine position")
        other, out = rational(trial["wavelength"]), rational(trial["sine"])
        require(2*(other - lam) == step*delta, "doublet spacing")
        require(abs(out) <= 1, "unobservable second peak")
        phase_match(d, s, m, other, out)
        # Evaluate line one's beta/pi at the direction of line two's peak.
        u = d*(out - s)/lam
        distance = n*abs(u - m)
        require(distance == power*abs(other - lam)/lam, "phase displacement")
        if distance == 1:
            require((n*u).denominator == 1 and u.denominator != 1, "first null")
            position = "null"
        else:
            position = "inside" if distance < 1 else "outside"
        require(trial["position"] == position, "Rayleigh classification")
        counts[position] += 1
    return n, m, lam, d, s


def overlap(row, counts):
    fields(row, "d incident lambda1 lambda2 m1 m2 sine1 sine2 same")
    d, s = geometry(row)
    i, j = integer(row["m1"]), integer(row["m2"])
    a, b = rational(row["lambda1"]), rational(row["lambda2"])
    x, y = rational(row["sine1"]), rational(row["sine2"])
    require(max(abs(x), abs(y)) <= 1, "nonpropagating pair")
    phase_match(d, s, i, a, x)
    phase_match(d, s, j, b, y)
    require((x == y) == (i*a == j*b) and row["same"] is (x == y), "angle overlap")
    counts["coincident"] += x == y
    return a, b, i, j, s, d


def unit(v):
    require(type(v) is list and len(v) == 2, "vector shape")
    x, z = map(rational, v)
    require(x*x + z*z == 1, "unit direction")
    return x, z


def blaze(row, counts):
    fields(row, "d m facet incoming outgoing wavelength littrow")
    d, lam, m = rational(row["d"]), rational(row["wavelength"]), integer(row["m"])
    x, z = unit(row["facet"])
    u, v = unit(row["incoming"])
    w, h = unit(row["outgoing"])
    require(v < 0 < h and z > 0 and x*u + z*v < 0 and d > 0, "ray orientation")
    require(z*(u-w) == x*(v-h) and x*(u+w) == -z*(v+h), "facet reflection")
    phase_match(d, u, m, lam, w)
    littrow = (w, h) == (-u, -v)
    require(row["littrow"] is littrow and littrow == (w == -u), "Littrow")
    if littrow:
        require(w == x and m*lam == 2*d*x, "Littrow blaze wavelength")
        counts["littrow"] += 1
    return x, u, m, d


def domains():
    # Pin the input sets independently of filenames, hashes and derived outputs.
    big = 1 << 70
    dimensions = [(250, 500), (450, 500), (500, 500), (1600, 400),
                  (Q("3500/3"), Q("1200/7")), (3600, 300),
                  (Q(big-1, big), 1), (Q(big+1, big), 1)]
    ratios = [2, 3, Q("5/2"), Q("7/3"), Q("6/5")]
    incidence = [-1, Q("-2/5"), Q("-1/3"), 0, Q("1/3"), Q("2/5"), 1]
    yield "grating", grating, {
        (d, wavelength, r, s)
        for (d, wavelength), r, s in product(dimensions, ratios, incidence)
    }
    yield "irrational", irrational, {(r, m) for r in (2, 3, Q("5/2"), Q("17/13"))
                                     for m in range(-24, 25) if m}
    yield "rayleigh", rayleigh, set(product(range(2, 25), (-7, -2, -1, 1, 2, 7),
                                            (400, Q("1375/3")), [10000], [Q("1/4")]))
    pairs = [(400, 800), (400, 400), (400, 600), (Q("1500/7"), Q("1000/7")),
             (400, Q(800*(1 << 65) + 1, 1 << 65))]
    yield "overlap", overlap, {(a, b, i, j, s, 4800) for (a, b), i, j, s in
                               product(pairs, range(-3, 4), range(-3, 4), [0, Q("-1/3")])}
    yield "blaze", blaze, {(sign*x, -sign*u, sign*m, Q("2500/3"))
                           for x in [Q("3/5"), Q("5/13")] for u in (x, Q("16/65"), 0)
                           for sign in (-1, 1) for m in range(1, 5)}


def decode(line):
    def reject_number(_):
        raise Invalid("noninteger JSON number")

    row = json.loads(line, parse_constant=reject_number, parse_float=reject_number)
    canonical = json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
    require(line == canonical.encode("ascii"), "noncanonical JSON")
    return row


def check_dataset(rows, verify, inputs, counts):
    pending = inputs.copy()
    for number, row in enumerate(rows, start=1):
        try:
            key = verify(row, counts)
            require(key in pending, "duplicate or unexpected input")
            pending.remove(key)
        except Invalid as exc:
            raise Invalid(f"{verify.__name__} line {number} {exc}") from exc
    require(not pending, f"incomplete {verify.__name__} grid")


def perturbations(item):
    """One fault per leaf, including nested order, trial and vector entries."""
    if type(item) in (dict, list):
        pairs = item.items() if type(item) is dict else enumerate(item)
        for key, value in pairs:
            for perturbed in perturbations(value):
                copy = item.copy()
                copy[key] = perturbed
                yield copy
    elif type(item) is bool:
        yield not item
    elif type(item) is int:
        yield item + 1
    elif item in ("inside", "null", "outside"):
        yield "null" if item != "null" else "inside"
    else:
        yield str(Q(item) + 1)


def reject(function, *args):
    try:
        function(*args)
    except Invalid:
        return 1
    raise RuntimeError(f"corruption accepted by {function.__name__}")


def mutations(rows, verify, inputs):
    # Also check truncation, duplication, schema extension and missing keys.
    killed = reject(check_dataset, rows[:-1], verify, inputs, Counter())
    killed += reject(check_dataset, [rows[0], *rows], verify, inputs, Counter())
    killed += reject(verify, {**rows[0], "unknown": 1}, Counter())
    partial = rows[0].copy()
    partial.pop(next(iter(partial)))
    killed += reject(verify, partial, Counter())
    for row in (rows[0], rows[len(rows)//2], rows[-1]):
        # A zero-order direction alone cannot distinguish wavelengths.
        # Pin the original geometry as well as verifying the mutated claims.
        expected = {verify(row, Counter())}
        for changed in perturbations(row):
            killed += reject(check_dataset, [changed], verify, expected, Counter())
    if verify is grating:
        example = deepcopy(next(r for r in rows if r["a"] == "800" and r["incident"] == "0"))
        for order in example["orders"]:
            if order["m"] == 0:
                order["missing"] = True  # forget the removable sinc limit
        killed += reject(verify, example, Counter())
        killed += reject(verify, {**rows[0], "count": True}, Counter())
        killed += reject(verify, {**rows[0], "d": "500/2"}, Counter())
    return killed


def main():
    counts = Counter()
    killed = reject(decode, b'{"m":1,"m":1}\n') + reject(decode, b'{"m":1.0}\n')
    for name, verify, inputs in domains():
        path = DATA / (name + ".jsonl")
        rows = [decode(line) for line in path.read_bytes().splitlines(keepends=True)]
        check_dataset(rows, verify, inputs, counts)
        counts[name] = len(rows)
        killed += mutations(rows, verify, inputs)
    print("optics PASS", " ".join(f"{k}={v}" for k, v in sorted(counts.items())),
          f"mutations={killed}/{killed}")


if __name__ == "__main__":
    main()
