"""Build deterministic certificates from the reaction network fixtures."""

import argparse
from fractions import Fraction
from itertools import product
import json
from math import lcm, prod
from pathlib import Path


def transpose(matrix):
    return [list(row) for row in zip(*matrix, strict=True)]


def subtract(row, multiple, pivot):
    return [x - multiple * y for x, y in zip(row, pivot, strict=True)]


def kernel(matrix):
    """Return rank and an integral basis over Q, one vector per free column."""
    work = [list(map(Fraction, row)) for row in matrix]
    width = len(work[0])
    pivots = []
    for col in range(width):
        i = len(pivots)
        choice = next((j for j in range(i, len(work)) if work[j][col]), None)
        if choice is None:
            continue
        work[i], work[choice] = work[choice], work[i]
        work[i] = [x / work[i][col] for x in work[i]]
        for j, row in enumerate(work):
            if j != i and row[col]:
                work[j] = subtract(row, row[col], work[i])
        pivots.append(col)

    basis = []
    for free in range(width):
        if free in pivots:
            continue
        scale = lcm(*(row[free].denominator for row in work))
        vector = [0] * width
        vector[free] = scale
        for i, col in enumerate(pivots):
            vector[col] = -int(work[i][free] * scale)
        basis.append(vector)
    return len(pivots), basis


def identity(size):
    return [[int(i == j) for j in range(size)] for i in range(size)]


def clear_column(matrix, transform, k):
    """Eliminate below pivot k. Return early on a strictly smaller pivot."""
    for i in range(k + 1, len(matrix)):
        if matrix[i][k]:
            q, rem = divmod(matrix[i][k], matrix[k][k])
            for rows in (matrix, transform):
                rows[i] = subtract(rows[i], q, rows[k])
                if rem:
                    rows[i], rows[k] = rows[k], rows[i]
            if rem:
                return False
    return True


def diagonalize(matrix):
    """Find unimodular U,V with U matrix V diagonal. No ordering is needed."""
    work = [row[:] for row in matrix]
    rows, cols = len(work), len(work[0])
    u, vt = identity(rows), identity(cols)
    diagonal = []
    for k in range(min(rows, cols)):
        candidates = ((abs(work[i][j]), i, j) for i in range(k, rows)
                      for j in range(k, cols) if work[i][j])
        pivot = min(candidates, default=None)
        if pivot is None:
            break
        _, i, j = pivot
        for mat in (work, u):
            mat[i], mat[k] = mat[k], mat[i]
        for row in work:
            row[j], row[k] = row[k], row[j]
        vt[j], vt[k] = vt[k], vt[j]

        # A column operation on work is a row operation on its transpose.
        # Each restart strictly decreases the absolute value of work[k][k].
        while True:
            if not clear_column(work, u, k):
                continue
            transposed = transpose(work)
            done = clear_column(transposed, vt, k)
            work = transpose(transposed)
            if done:
                break
        if work[k][k] < 0:
            for mat in (work, u):
                mat[k] = [-x for x in mat[k]]
        diagonal.append(work[k][k])
    return diagonal, u, transpose(vt)


def exact_root(n, degree):
    """Find a positive integral root or certify that none exists."""
    if degree == 1 or n == 1:
        return n
    if degree >= n.bit_length():
        return None
    low, high = 1, 1 << ((n.bit_length() + degree - 1) // degree)
    while low + 1 < high:
        mid = (low + high) // 2
        if mid ** degree <= n:
            low = mid
        else:
            high = mid
    return low if low ** degree == n else None


def monomial(values, exponents):
    return prod((x ** p for x, p in zip(values, exponents, strict=True)), start=Fraction(1))


def detailed_balance(net, basis, ratios):
    products = [monomial(ratios, cycle) for cycle in basis]
    result = dict(products=list(map(str, products)), equilibrium=None,
                  obstruction=None, real_power=None)
    if any(value != 1 for value in products):
        return result

    # Writing c = y^V gives independent equations y_i^d_i = K^U_i.
    # The remaining rows are cycles, and free y coordinates may equal one.
    diagonal, u, v = diagonalize(transpose(net))
    y = [Fraction(1)] * len(net)
    for i, d in enumerate(diagonal):
        value = monomial(ratios, u[i])
        a = exact_root(value.numerator, d)
        b = exact_root(value.denominator, d)
        if a is None or b is None:
            result["obstruction"] = [u[i], d]
            # All positive real solutions in these coordinates have the same
            # constrained roots. Clear every root degree in one operation.
            degree = lcm(*diagonal)
            powers = [monomial(ratios, row) ** (degree // exponent)
                      for row, exponent in zip(u, diagonal)]
            powers.extend([Fraction(1)] * (len(net) - len(powers)))
            result["real_power"] = [degree, [str(monomial(powers, row)) for row in v]]
            return result
        y[i] = Fraction(a, b)
    result["equilibrium"] = [str(monomial(y, row)) for row in v]
    return result


def reachable(start, graph):
    seen, stack = {start}, [start]
    while stack:
        for neighbor in graph[stack.pop()]:
            if neighbor not in seen:
                seen.add(neighbor)
                stack.append(neighbor)
    return seen


def graph_data(reactions):
    index = {}
    for source, target, _, _ in reactions:
        for side in (source, target):
            index.setdefault(tuple(side), len(index))
    graph = [set() for _ in index]
    undirected = [set() for _ in index]
    incidence = [[0] * len(reactions) for _ in index]
    for j, (source, target, _, backward) in enumerate(reactions):
        a, b = index[tuple(source)], index[tuple(target)]
        incidence[a][j] -= 1
        incidence[b][j] += 1
        graph[a].add(b)
        if backward:
            graph[b].add(a)
        undirected[a].add(b)
        undirected[b].add(a)
    remaining = set(range(len(index)))
    classes = []
    weak = True
    while remaining:
        component = reachable(min(remaining), undirected)
        remaining.difference_update(component)
        classes.append(sorted(component))
        if any(reachable(i, graph) != component for i in component):
            weak = False
    return transpose(index), incidence, classes, weak


def apply(matrix, vector):
    return [sum(a * b for a, b in zip(row, vector, strict=True)) for row in matrix]


def mass_action(reactions, incidence, point):
    concentrations = list(map(Fraction, point))
    forward = [kp * monomial(concentrations, a) for a, _, kp, _ in reactions]
    backward = [km * monomial(concentrations, b) for _, b, _, km in reactions]
    flux = subtract(forward, 1, backward)
    sign_test = None
    if all(backward):
        sign_test = [str((a - b) * (a / b - 1)) for a, b in zip(forward, backward, strict=True)]
    return dict(forward=list(map(str, forward)), backward=list(map(str, backward)),
                complex_net=list(map(str, apply(incidence, flux))), sign_test=sign_test)


def certificate(case):
    reactions = [(a, b, Fraction(kp), Fraction(km)) for a, b, kp, km in case["reactions"]]
    net = transpose([subtract(b, 1, a) for a, b, _, _ in reactions])
    rank, right = kernel(net)
    _, left = kernel(transpose(net))
    composition, incidence, classes, weak = graph_data(reactions)
    delta = len(incidence) - len(classes) - rank
    initial = list(map(Fraction, case["c0"]))
    change = apply(net, list(map(Fraction, case["xi"])))
    c = list(map(str, subtract(initial, -1, change)))

    points = case["probes"][:]
    db = None
    if all(km for _, _, _, km in reactions):
        db = detailed_balance(net, right, [kp / km for _, _, kp, km in reactions])
        if db["equilibrium"] is not None:
            points.append(db["equilibrium"])
    states = [mass_action(reactions, incidence, point) for point in points]
    return dict(id=case["id"], N=net, Y=composition, I=incidence, rank=rank,
                left=left, right=right, classes=classes, weak=weak, delta=delta,
                c=c, db=db, states=states)


def check_two_by_two():
    """Exhaust the 7^4 small matrices against a closed-form criterion."""
    # The 3- and 5-adic valuations of these two ratios form the identity.
    # A rational solution therefore requires an integral inverse of N^T.
    k, h = Fraction(3, 2), Fraction(5, 11)
    for a, b, c, d in product(range(-3, 4), repeat=4):
        net = [[a, c], [b, d]]
        det = a * d - b * c
        rank, basis = kernel(net)
        expected = 2 if det else int(any((a, b, c, d)))
        if rank != expected or len(basis) != 2 - expected:
            raise ValueError(f"rank test failed for {net}")
        db = detailed_balance(net, basis, [k, h])
        point, failure = db["equilibrium"], db["obstruction"]
        if det == 0:
            # Every nontrivial dependency violates the cycle condition.
            if point is None and failure is None and "1" not in db["products"]:
                continue
        elif abs(det) == 1:
            x = k ** (d // det) * h ** (-b // det)
            y = k ** (-c // det) * h ** (a // det)
            if point == [str(x), str(y)] and failure is None:
                continue
        elif point is None and failure is not None:
            (s, t), q = failure
            degree, powers = db["real_power"]
            xp, yp = map(Fraction, powers)
            if (q > 1 and (s % q or t % q)
                    and xp**a * yp**b == k**degree and xp**c * yp**d == h**degree
                    and (a * s + c * t) % q == 0 and (b * s + d * t) % q == 0):
                continue
        raise ValueError(f"determinant test failed for {net} with {db}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true",
                        help="compare generated bytes without writing and test the solver")
    options = parser.parse_args()
    data = Path(__file__).resolve().parent / "data"
    target = data / "certificates.jsonl"
    rows = (data / "networks.jsonl").read_bytes().splitlines()
    encoded = [json.dumps(certificate(json.loads(row)), sort_keys=True, separators=(",", ":"))
               for row in rows]
    payload = "".join(line + "\n" for line in encoded).encode("ascii")
    if options.check:
        if target.read_bytes() != payload:
            raise SystemExit("certificates differ from regeneration")
        check_two_by_two()
        print("Passed 2401 two-by-two determinant tests")
        print(f"Matched {len(rows)} regenerated certificates byte for byte")
    else:
        target.write_bytes(payload)


if __name__ == "__main__":
    main()
