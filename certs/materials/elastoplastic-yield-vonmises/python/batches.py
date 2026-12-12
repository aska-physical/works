"""Integer oracle and reproducible input stream for the native kernels."""

import argparse
import json
import sys
from itertools import product
from pathlib import Path


DATA = Path(__file__).resolve().parents[1] / "data" / "batches.jsonl"
N = 4099
AXES = range(3)
PAIRS = ((0, 1), (1, 2), (2, 0))


def expand(stress):
    x, y, z, xy, yz, zx = stress
    return ((x, xy, zx), (xy, y, yz), (zx, yz, z))


def inner(a, b):
    return sum(a[i][j] * b[i][j] for i in AXES for j in AXES)


def multiply(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in AXES) for j in AXES)
                 for i in AXES)


def commutator(a, u, v):
    # [A,E] = AE + (AE)^T for symmetric A and E = e_u e_v^T - e_v e_u^T.
    ae = tuple(tuple(a[i][u] * (j == v) - a[i][v] * (j == u) for j in AXES)
               for i in AXES)
    return tuple(tuple(ae[i][j] + ae[j][i] for j in AXES) for i in AXES)


def tresca(a, limit):
    """Test Y² ||E||² >= ||[A,E]||² on the entire skew subspace.

    In a principal frame the three squared gains are the squared spectral
    gaps. The skew basis has Gram matrix 2I. Check all seven nonempty
    principal minors of the difference of the two quadratic forms.
    """
    columns = [commutator(a, i, j) for i, j in PAIRS]
    m = [[2 * limit**2 * (i == j) - inner(columns[i], columns[j])
          for j in AXES] for i in AXES]
    singles = [m[i][i] for i in AXES]
    pairs = [m[i][i] * m[j][j] - m[i][j]**2 for i, j in PAIRS]
    determinant = sum(m[0][i] * (m[1][j] * m[2][k] - m[1][k] * m[2][j])
                      for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)))
    return min(*singles, *pairs, determinant) >= 0


def third(value):
    q, r = divmod(value, 3)
    if r:
        raise ArithmeticError("nonintegral scaled invariant")
    return q


def sign(value):
    return (value > 0) - (value < 0)


def record(a6, b6, c6, limit):
    if max(map(abs, a6 + b6 + c6)) > 32 or not 1 <= limit <= 128:
        raise ValueError("batch bounds")
    a, b, c = map(expand, (a6, b6, c6))
    trace = sum(a[i][i] for i in AXES)
    d = tuple(tuple(3 * a[i][j] - trace * (i == j) for j in AXES) for i in AXES)
    # D = 3 dev(A). For traceless D, tr(D³) = 3 det(D).
    k = third(inner(d, d))
    h = third(inner(multiply(d, d), d))
    vm_ok = int(k <= 2 * limit**2)
    tr_ok = int(tresca(a, limit))
    if tr_ok > vm_ok:
        raise ArithmeticError("envelope containment")
    ab = inner(d, b)
    ac = inner(d, c)
    bc = 3 * inner(b, c) - sum(b[i][i] for i in AXES) * sum(c[i][i] for i in AXES)
    return a6 + b6 + c6 + (limit, 3 * trace, k, h, vm_ok, tr_ok,
                           ab, ac, ac - bc, sign(ac), sign(ac - bc))


def spectra():
    # The rows of R/3 form a proper orthonormal frame. With eigenvalues
    # divisible by nine even the rotated components are integers.
    r = ((1, 2, 2), (2, 1, -2), (-2, 2, -1))
    for p in product((-27, -9, 0, 9, 27), repeat=3):
        gap = max(p) - min(p)
        rotated = tuple(sum(r[i][k] * (p[k] // 9) * r[j][k] for k in AXES)
                        for i, j in ((0, 0), (1, 1), (2, 2), *PAIRS))
        for a in (p + (0, 0, 0), rotated):
            for limit in sorted({1, 128, max(1, gap - 1), max(1, gap), gap + 1}):
                yield a, limit, gap
    for axis in AXES:
        for tau in (-32, -11, -1, 1, 11, 32):
            a = (0, 0, 0) + tuple(tau * (axis == i) for i in AXES)
            for limit in range(1, 2 * abs(tau) + 2):
                yield a, limit, 2 * abs(tau)


def plastic_probes():
    """Integer boundary stresses with prescribed flow and admissible comparators."""
    # All four directions are traceless and have equivalent stress nine.
    directions = ((6, -3, -3, 0, 0, 0), (-3, 6, -3, 0, 0, 0),
                  (-3, -3, 6, 0, 0, 0), (-2, 1, 1, 2, 4, 2))

    def stress(unit, scale, pressure):
        return tuple(scale*x + (pressure if j < 3 else 0) for j, x in enumerate(unit))

    for scale, pressure in ((1, -8), (2, 0), (3, 8)):
        for i, flow in enumerate(directions):
            a = stress(flow, scale, pressure)
            for target in (flow, (0,)*6, tuple(-x for x in flow), directions[(i+1) % 4]):
                b = stress(target, scale, -pressure)
                row = record(a, b, flow, 9*scale)
                if row[20] != 2*(9*scale)**2 or row[-2:] != (1, int(flow != target)):
                    raise ArithmeticError("associated flow probe")
                yield row
    # The tilted flow does positive work but violates the supporting plane.
    tilted = record((2, -1, -1, 0, 0, 0), (1, 1, -2, 0, 0, 0),
                    (2, 1, -3, 0, 0, 0), 3)
    if tilted[-4:] != (18, -9, 1, -1):
        raise ArithmeticError("tilted flow probe")
    yield tilted


def sequence():
    state = 787
    while True:
        state = (1664525 * state + 1013904223) % (1 << 32)
        yield state


def records():
    numbers = sequence()

    def tensor():
        return tuple(next(numbers) % 65 - 32 for _ in range(6))

    zero = (0,) * 6
    count = 0
    for a, limit, gap in spectra():
        row = record(a, tensor(), tensor(), limit)
        if row[23] != int(gap <= limit):
            raise ArithmeticError("skew test disagrees with prescribed spectrum")
        yield row
        count += 1
    for a in product((-32, 32), repeat=6):
        opposite = tuple(-x for x in a)
        flow = a if a[0] > 0 else opposite
        for b, c, limit in ((a, flow, 1), (zero, opposite, 64),
                            (opposite, a, 96), (opposite, zero, 128)):
            yield record(a, b, c, limit)
            count += 1
    for row in plastic_probes():
        yield row
        count += 1
    while count < N - 3:
        yield record(tensor(), tensor(), tensor(), 1 + (next(numbers) >> 25))
        count += 1

    # Distinct signs and decisions in the remainder of both vector widths.
    shear = (0, 0, 0, 32, 0, 0)
    high = (32, -32, -32, 32, -32, 32)
    pressure = (32, 32, 32, 0, 0, 0)
    yield record(shear, zero, shear, 56)
    yield record(high, zero, tuple(-x for x in high), 1)
    yield record(pressure, pressure, shear, 128)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--write", action="store_true", help="regenerate the JSON lines")
    group.add_argument("--stream", action="store_true", help="emit verified rows to stdout")
    args = parser.parse_args()
    rows = list(records())
    if len(rows) != N or any(len(row) != 29 for row in rows):
        raise SystemExit("invalid batch dimensions")
    if {r[-2:] for r in rows} != set(product((-1, 0, 1), repeat=2)):
        raise SystemExit("incomplete sign coverage")
    payload = "".join(json.dumps(row, separators=(",", ":")) + "\n" for row in rows)
    if args.write:
        DATA.parent.mkdir(exist_ok=True)
        DATA.write_bytes(payload.encode("ascii"))
    elif DATA.read_bytes() != payload.encode("ascii"):
        raise SystemExit("batch data differ from integer oracle")
    if args.stream:
        for row in rows:
            print(*row)
    else:
        print(f"integer oracle rows={N} fields=29")


if __name__ == "__main__":
    main()
