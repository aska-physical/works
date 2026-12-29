"""Check route complementarity and replay every rounded operation in Q."""

from copy import deepcopy
from fractions import Fraction as F


def require(ok, message):
    if not ok:
        raise ValueError(message)


def scalar(value):
    require(type(value) is str and str(F(value)) == value, "noncanonical rational")
    return F(value)


def vector(row, field, n):
    values = row[field]
    require(type(values) is list and len(values) == n, "bad length for " + field)
    return list(map(scalar, values))


def fields(row, keys):
    require(type(row) is dict and row.keys() == set(keys.split()), "unexpected fields")


def delay(x, cubic):
    # The cubic derivative is 3/4 + 3 t² > 0. Both laws obey f(1-x) = 1-f(x).
    t = x - F(1, 2)
    return F(1, 2) + F(3, 4) * t + t**3 if cubic else x


def wardrop(row, shortcut, cubic):
    fields(row, "path_flow edge_flow path_cost latency ohmic_r ohmic_u ohmic_i")
    edges = [(0, 1), (1, 3), (0, 2), (2, 3)]
    paths = [[0, 1], [2, 3]]
    if shortcut:
        edges.append((1, 2))
        paths.append([0, 4, 3])
    f = vector(row, "path_flow", len(paths))
    require(min(f) >= 0 and sum(f) == 1, "infeasible demand")
    loads = [sum(x for path, x in zip(paths, f) if k in path) for k in range(len(edges))]
    require(loads == vector(row, "edge_flow", len(edges)), "bad edge assignment")
    costs = [delay(loads[0], cubic), 1, 1, delay(loads[3], cubic), 0]
    times = [sum(costs[k] for k in path) for path in paths]
    require(times == vector(row, "path_cost", len(paths)), "bad path latency")
    latency = scalar(row["latency"])
    require(min(times) == latency, "cheaper alternative")
    require(all(x * (t - latency) == 0 for x, t in zip(f, times)), "costly used path")
    if shortcut:
        excess = [delay(x, cubic) for x in f[:2]]
        require([t - times[2] for t in times[:2]] == excess == [0, 0], "shortcut split")
    else:
        require(f == [F(1, 2)] * 2, "baseline split")

    # KCL and v = r i remain valid for an ideal short. Never divide by r_ab.
    r = vector(row, "ohmic_r", len(edges))
    require(r == [1, 2, 2, 1, 0][:len(edges)], "wrong linear comparison")
    u, i = vector(row, "ohmic_u", 4), vector(row, "ohmic_i", len(edges))
    net = [F(0)] * 4
    for (a, b), resistance, current in zip(edges, r, i):
        require(u[a] - u[b] == resistance * current, "voltage drop")
        net[a] += current
        net[b] -= current
    require(net == [1, 0, 0, -1] and u[3] == 0, "ground or injections")
    return latency, u[0]


def check_braess(row, cubic):
    fields(row, "kind before after relative_increase delay_at_quarter")
    kind = "braess_cubic" if cubic else "braess"
    require(row["kind"] == kind, "missing Wardrop example")
    quarter = scalar(row["delay_at_quarter"])
    require(quarter == delay(F(1, 4), cubic), "wrong off-equilibrium delay")
    require((2 * quarter != delay(F(1, 2), cubic)) == cubic, "wrong latency law")
    old, r_old = wardrop(row["before"], False, cubic)
    new, r_new = wardrop(row["after"], True, cubic)
    require((old, new) == (F(3, 2), 2), "latency comparison")
    require(new / old - 1 == scalar(row["relative_increase"]) == F(1, 3), "increase")
    require((r_old, r_new) == (F(3, 2), F(4, 3)), "resistance comparison")


def round_binary(x, precision):
    """Round a rational to nearest, ties to even. All nonzeros here are normal."""
    if x == 0:
        return F(0)
    scale = x.numerator.bit_length() - x.denominator.bit_length()
    if abs(x) < F(2)**scale:
        scale -= 1
    require(-126 <= scale <= 126, "outside the replay exponent range")
    step = F(2)**(scale + 1 - precision)
    return step * round(x / step)


def replay(record, r, precision):
    fields(record, "pivot u i kcl power_gap exact_product_gap")

    def op(x):
        return round_binary(x, precision) if precision else x

    edges = [(0, 1)] + [(1, 2)] * (len(r) - 1)
    conductance = [op(1 / resistance) for resistance in r]
    demand = [F(1), F(0), F(-1)]
    # Assemble the full Laplacian, ground node 2 and eliminate node 0.
    matrix = [[F(0)] * 3 for _ in demand]
    for (a, b), g in zip(edges, conductance):
        for j, k in ((a, b), (b, a)):
            matrix[j][j] = op(matrix[j][j] + g)
            matrix[j][k] = op(matrix[j][k] - g)
    (a, b, _), (c, d, _), _ = matrix
    factor = op(c / a)
    pivot = op(d - op(factor * b))
    require(pivot == scalar(record["pivot"]) > 0, "invalid final pivot")
    y = op(op(demand[1] - op(factor * demand[0])) / pivot)
    x = op(op(demand[0] - op(b * y)) / a)
    u = vector(record, "u", 3)
    require(u == [x, y, 0], "wrong solution")
    currents = vector(record, "i", len(edges))
    divergence = [F(0)] * 3
    power = exact_power = F(0)
    for (j, k), g, i in zip(edges, conductance, currents):
        v = op(u[j] - u[k])
        require(i == op(g * v), "wrong current")
        divergence[j] = op(divergence[j] + i)
        divergence[k] = op(divergence[k] - i)
        power = op(power + op(v * i))
        exact_power += (u[j] - u[k]) * i
    residual = [op(s - t) for s, t in zip(divergence, demand)]
    gap, exact_gap = op(power - x), exact_power - x
    require(vector(record, "kcl", 3) == residual, "KCL mismatch")
    require(scalar(record["power_gap"]) == gap, "power mismatch")
    require(scalar(record["exact_product_gap"]) == exact_gap, "recomputed power mismatch")
    if precision:
        require(abs(residual[0]) > F(2, 5), "insufficient current error")
        require(min(abs(gap), abs(exact_gap)) > x / 10, "insufficient power error")
    else:
        require(not any(residual) and gap == exact_gap == 0, "exact baseline failed")
        det = a * d - b * c
        return max(a - b, d - c) * max(d - b, a - c) / det
    return None


def check_chain(row, bits):
    fields(row, "kind r condition_inf exact rounded")
    require(row["kind"] == f"binary{bits}", "wrong format")
    target = [F(1, 10**8), 10**8]
    if bits == 32:
        target.append(F(1, 9))
    r = vector(row, "r", len(target))
    require(r == target, "wrong stiffness")
    condition = replay(row["exact"], r, 0)
    require(condition == scalar(row["condition_inf"]) > 10**7, "condition number")
    replay(row["rounded"], r, 24 if bits == 32 else 53)


def validate(rows):
    require(len(rows) == 4, "missing or extra example")
    check_braess(rows[0], False)
    check_braess(rows[1], True)
    check_chain(rows[2], 32)
    check_chain(rows[3], 64)


def corruptions(node):
    """Perturb each scalar, preserving rational syntax."""
    for key in (node if isinstance(node, dict) else range(len(node))):
        value = node[key]
        if isinstance(value, (list, dict)):
            yield from corruptions(value)
        else:
            node[key] = "unknown" if key == "kind" else str(F(value) + 1)
            yield
            node[key] = value


def verify(rows):
    validate(rows)
    altered = deepcopy(rows)
    count = 0
    for _ in corruptions(altered):
        try:
            validate(altered)
        except ValueError:
            count += 1
        else:
            raise RuntimeError("surviving example mutation")

    # A feasible, cost-consistent split with a cheaper unused path.
    for row, cubic in zip(altered[:2], (False, True)):
        row["after"].update(path_flow=["1/2", "1/2", "0"],
                            edge_flow=["1/2"] * 4 + ["0"],
                            path_cost=["3/2", "3/2", "1"], latency="3/2")
        try:
            wardrop(row["after"], True, cubic)
        except ValueError as error:
            require(str(error) == "cheaper alternative", "wrong rejection")
            count += 1
        else:
            raise RuntimeError("accepted a non-equilibrium")
    return count
