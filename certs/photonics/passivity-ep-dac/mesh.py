"""Matched Haar targets, adjacent two-mode eliminations and phase readout."""
from cmath import phase, rect
from fractions import Fraction as Q
import json
from math import atan2, cos, sin, sqrt, tau
from random import Random
import re

SEEDS = 24
BITS = (4, 6, 8, 10)
LAYOUTS = ("Reck", "Clements")
CASES = ("dac", "thermal", "signed", "dither", "iid", "dac_loss")
READOUT = 2**24


def check(condition, label):
    if not condition:
        raise RuntimeError(label)


def identity(n):
    return [[complex(i == j) for j in range(n)] for i in range(n)]


def inner(x, y):
    return sum(a.conjugate()*b for a, b in zip(x, y, strict=True))


def distance2(a, b):
    return sum(abs(x-y)**2 for u, v in zip(a, b, strict=True)
               for x, y in zip(u, v, strict=True))


def haar(n, seed):
    rng = Random(seed)
    rows = []
    for _ in range(n):
        x = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(n)]
        for _ in range(2):
            for y in rows:
                projection = inner(y, x)
                x = [a-projection*b for a, b in zip(x, y)]
        length = sqrt(inner(x, x).real)
        rows.append([a/length for a in x])
    check(distance2([[inner(x, y) for y in rows] for x in rows], identity(n))
          < 1e-24, "Haar orthogonality")
    return rows


def left(a, j, theta, phi, transmission=1.0):
    # T = R(theta) diag(exp(i phi),1).
    p = rect(transmission, phi)
    c, s = cos(theta), sin(theta)
    for k, (x, y) in enumerate(zip(a[j], a[j+1])):
        a[j][k] = c*p*x - s*transmission*y
        a[j+1][k] = s*p*x + c*transmission*y


def null_left(a, row, col):
    x, y = a[row-1][col], a[row][col]
    theta, phi = atan2(abs(y), abs(x)), phase(-y*x.conjugate())
    left(a, row-1, theta, phi)
    check(abs(a[row][col]) < 1e-12, "row elimination")
    return row-1, theta, phi


def null_right(a, row, col):
    x, y = a[row][col:col+2]
    theta, phi = atan2(abs(x), abs(y)), phase(x*y.conjugate())
    c, s, p = cos(theta), sin(theta), rect(1, -phi)
    for line in a:
        x, y = line[col:col+2]
        line[col], line[col+1] = c*p*x - s*y, s*p*x + c*y
    check(abs(a[row][col]) < 1e-12, "column elimination")
    return col, theta, phi


def factor(target, layout):
    n = len(target)
    check(layout in LAYOUTS, "unknown layout")
    a = [row[:] for row in target]
    rows, gates = [], []
    if layout == "Reck":
        for col in range(n-1):
            for row in range(n-1, col, -1):
                rows.append(null_left(a, row, col))
    else:
        for d in range(n-1):
            for j in range(d+1):
                if d % 2:
                    rows.append(null_left(a, n-1-d+j, j))
                else:
                    gates.append(null_right(a, n-1-j, d-j))
    diagonal = [phase(a[j][j]) for j in range(n)]
    for j, t, p in reversed(rows):
        # Move the output diagonal through each adjoint, T* D = D' T'.
        x, y = diagonal[j:j+2]
        gates.append((j, t, phase(rect(-1, x-y))))
        diagonal[j] = phase(rect(-1, y-p))
    layers = []
    ready = [0]*n
    for j, theta, phi in gates:
        slot = max(ready[j:j+2])
        if slot == len(layers):
            layers.append([])
        layers[slot].append((j, theta, phi))
        ready[j] = ready[j+1] = slot+1
    check(len(gates) == n*(n-1)//2 and
          len(layers) == (2*n-3 if layout == "Reck" else n), "depth")
    for layer in layers:
        check(len({r for j, _, _ in layer for r in (j, j+1)}) == 2*len(layer),
              "disjoint pairs")
    return layers, diagonal


def propagate(program, case, bits, seed):
    check(case in (*CASES, "ideal", "loss"), "unknown experiment")
    layers, diagonal = program
    a = identity(len(diagonal))
    step = tau/2**bits
    rng = Random(seed)

    def drive(x):
        if case in ("ideal", "loss"):
            return x
        if case == "iid":
            return x + (rng.random()-0.5)*step
        offset = (rng.random()-0.5)*step if case == "dither" else 0.0
        return round((x+offset)/step)*step - offset

    for layer in layers:
        controls = [(j, drive(t), drive(p)) for j, t, p in layer]
        heat = {j: (t % tau + p % tau)/(2*tau) for j, t, p in controls}
        for j, t, p in controls:
            if case in ("thermal", "signed"):
                shift = step/2 * (heat.get(j-2, 0) + heat.get(j+2, 0))
                p += shift if case == "thermal" or rng.random() < 0.5 else -shift
            left(a, j, t, p, 0.97 if case in ("dac_loss", "loss") else 1.0)
    # A single phase per output rail must be shared by every input.
    bank = [rect(1, drive(p)) for p in diagonal]
    return [[p*x for x in row] for p, row in zip(bank, a)]


def reciprocal(v):
    # Pair the Haar null V with the symmetric unitary V^T V.
    return [[sum(row[j]*row[k] for row in v) for k in range(len(v))]
            for j in range(len(v))]


def snapshot(a):
    return [(round(x.real*READOUT), round(x.imag*READOUT)) for row in a for x in row]


def metrics(target, output):
    # All inner products from here on have integer components.
    length = power = re = im = error = 0
    for (x, y), (u, v) in zip(target, snapshot(output), strict=True):
        length += x*x+y*y
        power += u*u+v*v
        re += x*u+y*v
        im += x*v-y*u
        error += (x-u)**2+(y-v)**2
    den = length*power
    gap = den-re*re-im*im
    check(den > 0 and 0 <= gap <= den and error == length+power-2*re,
          "readout inner product")
    return error, power, gap, den, Q(gap, den)


def summarise(samples, n):
    check(len(samples) == SEEDS, "pair count")
    entries = []
    for side in zip(*samples, strict=True):
        error, power, gap, den, inf = zip(*side)
        mean = sum(inf)/SEEDS
        variance = sum((x-mean)**2 for x in inf)/(SEEDS-1)
        scale = SEEDS*n*READOUT**2
        entries.append([round(sqrt(sum(error)/scale), 9), round(float(mean), 12),
                        round(sqrt(variance), 12), round(sum(power)/scale, 9),
                        sum(error), sum(power), sum(gap), sum(den)])
    wins = sum(c[-1] < r[-1] for r, c in samples)
    return [*entries, wins]


def panel(n, ensemble):
    data = {}
    for seed in range(SEEDS):
        key = 10000*n + seed
        v = haar(n, key)
        u = v if ensemble == "Haar" else reciprocal(v)
        target = snapshot(u)
        programs = [factor(u, layout) for layout in LAYOUTS]
        for program in programs:
            check(distance2(propagate(program, "ideal", 10, key), u) < 1e-24,
                  ("synthesis", n, seed, ensemble))
        for b in BITS:
            for case in CASES:
                pair = []
                for program in programs:
                    output = propagate(program, case, b, key+1000*b)
                    if case != "dac_loss":
                        gram = [[inner(x, y) for y in output] for x in output]
                        check(distance2(gram, identity(n)) < 1e-24, "lossless unitarity")
                    pair.append(metrics(target, output))
                data.setdefault(f"{b:02}_{case}", []).append(pair)
        pair = [metrics(target, propagate(program, "loss", 10, key))
                for program in programs]
        data.setdefault("loss", []).append(pair)
    return {case: summarise(samples, n) for case, samples in data.items()}


def main():
    result = {"seeds": SEEDS, "scale": READOUT,
              "row": [*LAYOUTS, "Clements_strictly_lower_infidelity_count"],
              "columns": ["rms_relative_F", "mean_infidelity", "sd_infidelity",
                          "mean_output_power", "sum_error", "sum_power",
                          "sum_gap", "sum_den"]}
    for ensemble in ("reciprocal", "Haar"):
        result[ensemble] = {n: panel(n, ensemble) for n in (4, 8, 16)}
    # Keep each layout's statistics together on one line.
    encoded = json.dumps(result, sort_keys=True, allow_nan=False, indent=2)
    print(re.sub(r"\[[^\[\]]*\]", lambda m: re.sub(r"\n *", "", m[0]), encoded))


if __name__ == "__main__":
    main()
