"""Independent certificate checker. No imports from any generator."""

import argparse
import json
import math
import re
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

DATA = Path(__file__).resolve().parent / "data"


class Invalid(ValueError):
    """A malformed input or failed certificate obligation."""


def require(ok, reason):
    if not ok:
        raise Invalid(reason)


def keys(obj, names):
    require(type(obj) is dict and set(obj) == set(names.split()), f"fields {names}")


def integers(v, n):
    require(type(v) is list and len(v) == n and all(type(x) is int for x in v),
            "integer vector")


def fraction(x):
    require(type(x) is str and str(Q(x)) == x, "noncanonical rational")
    return Q(x)


def rationals(v, n, positive=False):
    require(type(v) is list and len(v) == n, "rational vector")
    values = [fraction(x) for x in v]
    require(not positive or min(values) > 0, "strict positivity")
    return values


def transpose(a):
    return list(map(list, zip(*a, strict=True)))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def apply(a, x):
    return [dot(row, x) for row in a]


def monomial(c, powers):
    return math.prod(x**k for x, k in zip(c, powers, strict=True))


def bareiss(rows):
    """Rank and, for square matrices, determinant. Skip dependent columns."""
    if not rows:
        return 0, 1
    a = [row[:] for row in rows]
    m, n = len(a), len(a[0])
    previous, sign, rank = 1, 1, 0
    for j in range(n):
        i = next((t for t in range(rank, m) if a[t][j]), None)
        if i is None:
            continue
        if i != rank:
            a[i], a[rank] = a[rank], a[i]
            sign = -sign
        p = a[rank][j]
        for t in range(rank+1, m):
            for k in range(j+1, n):
                num = p*a[t][k] - a[t][j]*a[rank][k]
                a[t][k], rem = divmod(num, previous)
                require(rem == 0, "inexact Bareiss division")
        previous, rank = p, rank+1
    return rank, sign*previous if rank == m == n else 0


def rank(rows):
    return bareiss(rows)[0]


def minor(a, i, j):
    return [row[:j]+row[j+1:] for k, row in enumerate(a) if k != i]


def linkage(a):
    """Transitive closures on the directed and underlying undirected graphs."""
    n = len(a)
    reaches = [{k for k in range(n) if a[k][i]} | {i} for i in range(n)]
    connected = [s | {k for k in range(n) if i in reaches[k]}
                 for i, s in enumerate(reaches)]
    for sets in (connected, reaches):
        for k in range(n):
            for s in sets:
                if k in s:
                    s.update(sets[k])
    classes = [sorted(s) for i, s in enumerate(connected) if i == min(s)]
    return classes, reaches == connected


def zero_deficiency(complexes, classes, a):
    """Construct a positive complex-balanced point as exact powers of rationals."""
    n = len(a)
    tree = [0]*n
    for group in classes:
        block = [[-a[i][j] for j in group] for i in group]
        for k, i in enumerate(group):
            tree[i] = bareiss(minor(block, k, k))[1]
    require(min(tree) > 0 and not any(apply(a, tree)), "positive tree kernel")

    # Solve B w = log(tree) with a square column minor. Use the adjugate
    # multiplicatively, so the coordinates store exp(|det| * w), all rational.
    b = [y + [int(i in group) for group in classes] for i, y in enumerate(complexes)]
    powered = [Q(1)]*len(b[0])
    for subset in combinations(range(len(powered)), n):
        block = [[row[j] for j in subset] for row in b]
        det = bareiss(block)[1]
        if det:
            break
    else:
        raise Invalid("deficiency-zero log system lacks full row rank")
    for j, index in enumerate(subset):
        cofactors = [(-1)**(i+j) * bareiss(minor(block, i, j))[1] for i in range(n)]
        powered[index] = monomial(map(Q, tree), cofactors)**(1 if det > 0 else -1)
    require(all(monomial(powered, row) == t**abs(det) for t, row in zip(tree, b)),
            "complex equilibrium powers")
    return powered[:len(complexes[0])], abs(det)


def check_basis(basis, matrix, length, s):
    require(type(basis) is list and len(basis)+s == length, "rank-nullity")
    for v in basis:
        integers(v, length)
        require(not any(apply(matrix, v)), "kernel residual")
    require(rank(basis) == len(basis), "dependent kernel vectors")


def perfect_power(x, d):
    # Build the integer floor root one bit at a time.
    root = 0
    for shift in reversed(range((x.bit_length()+d-1)//d)):
        y = root | (1 << shift)
        if y**d <= x:
            root = y
    return root**d == x


def detailed_balance(db, N, right, ratios):
    if not ratios:
        require(db is None, "irreversible network")
        return "irreversible", None
    keys(db, "products equilibrium obstruction real_power")
    products = [monomial(ratios, v) for v in right]
    require(db["products"] == list(map(str, products)), "cycle product")
    point, witness = db["equilibrium"], db["obstruction"]
    powers = db["real_power"]
    if any(p != 1 for p in products):
        require(point is None and witness is None and powers is None, "violated Wegscheider identity")
        return "cycle_blocked", None
    if point is not None:
        require(witness is None and powers is None, "conflicting rationality claims")
        c = rationals(point, len(N), positive=True)
        require([monomial(c, col) for col in transpose(N)] == ratios, "mass-action ratios")
        return "rational", c
    require(type(witness) is list and len(witness) == 2, "missing rational obstruction")
    u, d = witness
    integers(u, len(ratios))
    require(type(d) is int and d > 1 and all(x % d == 0 for x in apply(N, u)),
            "invalid divisibility")
    value = monomial(ratios, u)
    require(not (perfect_power(value.numerator, d) and perfect_power(value.denominator, d)),
            "no root obstruction")
    require(type(powers) is list and len(powers) == 2, "missing real equilibrium")
    degree, values = powers
    require(type(degree) is int and degree > 1, "root degree")
    raised = rationals(values, len(N), positive=True)
    require([monomial(raised, col) for col in transpose(N)] == [k**degree for k in ratios],
            "positive algebraic equilibrium")
    return "real_only", None


def atom_counts(species, element):
    parts = re.findall(r"([A-Z][a-z]?)([0-9]*)", species)
    require("".join(a+b for a, b in parts) == species, "elemental formula")
    return sum(int(b or 1) for a, b in parts if a == element)


class Network:
    def __init__(self, spec):
        keys(spec, "id species reactions laws fluxes c0 xi probes")
        self.name = spec["id"]
        species = spec["species"]
        require(type(self.name) is str and self.name and type(species) is list, "network identity")
        require(type(spec["laws"]) is dict and
                all(type(spec[k]) is list for k in ("reactions", "fluxes", "probes")), "schema")
        m, r = len(species), len(spec["reactions"])
        require(m and r and len(set(species)) == m and
                all(type(s) is str and s for s in species), "species")
        self.m, self.r = m, r
        self.edges, complexes, columns = [], [], []
        for source, target, kp, km in spec["reactions"]:
            for z in (source, target):
                integers(z, m)
                require(min(z) >= 0, "negative multiplicity")
                if z not in complexes:
                    complexes.append(z)
            f, b = fraction(kp), fraction(km)
            require(source != target and f > 0 and b >= 0, "reaction")
            self.edges.append((complexes.index(source), complexes.index(target), f, b))
            columns.append([y-x for x, y in zip(source, target)])
        self.complexes = complexes
        self.N = transpose(columns)
        self.s = rank(self.N)
        self.ratios = ([f/b for _, _, f, b in self.edges]
                       if all(b for _, _, _, b in self.edges) else [])
        n = len(complexes)
        self.I = [[0]*r for _ in range(n)]
        laplacian = [[Q(0)]*n for _ in range(n)]
        for j, (u, v, f, b) in enumerate(self.edges):
            self.I[u][j], self.I[v][j] = -1, 1
            for src, dst, k in ((u, v, f), (v, u, b)):
                laplacian[dst][src] += k
                laplacian[src][src] -= k
        self.A = laplacian
        self.classes, self.weak = linkage(laplacian)
        link_rank = n-len(self.classes)
        self.delta = link_rank-self.s
        require(self.delta >= 0 and rank(self.I) == link_rank, "incidence rank")
        self.scale = math.lcm(*(q.denominator for row in laplacian for q in row))
        a = [[int(x*self.scale) for x in row] for row in laplacian]
        if self.weak:
            require(rank(a) == link_rank, "kinetic matrix rank")
            if not self.delta:
                self.cb_powers = zero_deficiency(complexes, self.classes, a)
        self.initial = rationals(spec["c0"], m, positive=True)
        self.extent = rationals(spec["xi"], r)
        self.final = [x+y for x, y in zip(self.initial, apply(self.N, self.extent))]
        require(min(self.final) >= 0, "infeasible extent endpoint")
        self.laws = list(spec["laws"].values())
        elements = {"combustion-reforming": "CHO", "nitrogen-oxidation": "NHO"}
        if self.name in elements:
            require(set(spec["laws"]) == set(elements[self.name]), "element coverage")
            for element, law in spec["laws"].items():
                require(law == [atom_counts(f, element) for f in species], "atom counts")
        for law in self.laws:
            integers(law, m)
            require(min(law) >= 0 and any(law) and not any(apply(columns, law)), "moiety")
            require(dot(law, self.initial) == dot(law, self.final), "extent conservation")
        self.fluxes = spec["fluxes"]
        for v in self.fluxes:
            integers(v, r)
            require(any(v) and not any(apply(self.N, v)), "flux residual")
            require(all(x >= 0 or edge[3] for x, edge in zip(v, self.edges)), "flux cone")
        self.probes = [rationals(p, m, positive=True) for p in spec["probes"]]
        self.expected = [self.state(c) for c in self.probes]

    def state(self, c, detailed=False):
        psi = [monomial(c, z) for z in self.complexes]
        forward = [f*psi[u] for u, _, f, _ in self.edges]
        backward = [b*psi[v] for _, v, _, b in self.edges]
        net = [x-y for x, y in zip(forward, backward)]
        balance = apply(self.A, psi)
        require(balance == apply(self.I, net), "kinetic matrix action")
        derivative = apply(self.N, net)
        require(derivative == apply(transpose(self.complexes), balance), "species derivative")
        if not self.delta:
            require(bool(any(derivative)) == bool(any(balance)), "zero deficiency")
            require(self.weak or any(derivative), "non-weakly-reversible steady state")
        if detailed:
            require(not any(net) and not any(balance), "detailed equilibrium")
        signs = None
        if self.ratios:
            terms = [(x-y)*(x/y-1) for x, y in zip(forward, backward)]
            require(min(terms) >= 0 and all((t == 0) == (v == 0) for t, v in zip(terms, net)),
                    "entropy sign")
            signs = list(map(str, terms))
        return dict(forward=list(map(str, forward)), backward=list(map(str, backward)),
                    complex_net=list(map(str, balance)), sign_test=signs)

    def verify(self, cert):
        keys(cert, "id N Y I rank left right classes weak delta c db states")
        require(self.name == cert["id"], "network id")
        for key, actual in (("N", self.N), ("I", self.I), ("Y", transpose(self.complexes)),
                            ("classes", self.classes)):
            require(cert[key] == actual, key)
            for row in cert[key]:
                integers(row, len(row))
        require([apply(cert["Y"], col) for col in transpose(cert["I"])] == transpose(self.N),
                "Y I factorization")
        for key, value in (("weak", self.weak), ("rank", self.s), ("delta", self.delta)):
            require(type(cert[key]) is type(value) and cert[key] == value, key)
        check_basis(cert["left"], transpose(self.N), self.m, self.s)
        check_basis(cert["right"], self.N, self.r, self.s)
        require(rank([apply(self.I, v) for v in cert["right"]]) == self.delta,
                "deficiency as dimension of I(ker N)")
        require(cert["c"] == list(map(str, self.final)), "extent")
        status, eq = detailed_balance(cert["db"], self.N, cert["right"], self.ratios)
        states = self.expected + ([self.state(eq, detailed=True)] if eq else [])
        require(cert["states"] == states, "flux, complex balance or entropy")
        return status, eq


def examples(net, cert):
    """Check claims specific to the examples, including fixed-total uniqueness."""
    name = net.name
    require(rank(net.laws) == net.m-net.s, "incomplete moiety span in fixture")
    points = set(map(tuple, net.probes))
    require(len(points) == len(net.probes), "repeated probe")
    if net.ratios and cert["db"]["equilibrium"]:
        require(tuple(map(Q, cert["db"]["equilibrium"])) not in points, "repeated equilibrium")
    if name.startswith("graph-"):
        first = cert["states"][0]
        require(first["forward"] == first["backward"], "second detailed-balance class")
    if name in ("driven-triangle", "driven-square", "irreversible-triangle"):
        p = net.m
        require(net.complexes == [[int(i == j) for i in range(p)] for j in range(p)],
                "unimolecular cycle")
        require(net.weak and net.delta == 0 and len(net.classes) == 1, "cycle rank")
        a = [[int(x*net.scale) for x in row] for row in net.A]
        require(rank(a + [[1]*p]) == p, "steady state uniqueness at fixed total")
        row = cert["states"][0]
        require(row["complex_net"] == ["0"]*p, "separation point")
        current = [Q(x)-Q(y) for x, y in zip(row["forward"], row["backward"])]
        require(current == [1]*p, "unit steady current")
        if net.ratios:
            require(math.prod(net.ratios) == p+1 and all(Q(x) > 0 for x in row["sign_test"]),
                    "affinity obstruction")
            require(sum(net.probes[0]) == p*(p+1)//2, "driven total")
    if name == "schlogl":
        coeff = [Q(0)]*4
        for j, (u, v, f, b) in enumerate(net.edges):
            coeff[net.complexes[u][0]] += net.N[0][j]*f
            coeff[net.complexes[v][0]] -= net.N[0][j]*b
        require(net.delta == 1 and coeff == [6, -11, 6, -1], "Schlogl polynomial")
        for i, slope in enumerate((-2, 1, -2)):
            x, = net.probes[i]
            require(x == i+1 and sum(c*x**k for k, c in enumerate(coeff)) == 0,
                    "Schlogl root")
            require(sum(k*c*x**(k-1) for k, c in enumerate(coeff)) == slope,
                    "Schlogl stability")
            require(any(map(Q, cert["states"][i]["complex_net"])), "unbalanced steady state")
    if name in ("lotka-volterra", "futile-cycle", "brusselator"):
        row = cert["states"][0]
        net_flux = [Q(x)-Q(y) for x, y in zip(row["forward"], row["backward"])]
        require(not any(apply(net.N, net_flux)) and any(net_flux), "steady flux")
    if name == "stiff-triangle":
        for drift in records("drift"):
            require(drift["c0"] == net.initial and
                    drift["forward"] == [str(e[2]) for e in net.edges] and
                    drift["backward"] == [str(e[3]) for e in net.edges] and
                    drift["exact_extent"] == list(map(str, net.extent)), "stiff inputs")
            require(drift["exact_c"] == cert["c"] and
                    drift["exact_gamma"] == cert["db"]["products"][0], "stiff cross-check")


def mutations(parent):
    """Alter one leaf at a time, including absent witnesses and empty lists."""
    for key in list(parent) if isinstance(parent, dict) else range(len(parent)):
        value = parent[key]
        if isinstance(value, (dict, list)) and value:
            for path in mutations(value):
                yield (key,)+path
            continue
        if type(value) is int:
            bad = value+1
        elif type(value) is str:
            bad = value+"!" if key == "id" else str(Q(value)+1)
        elif type(value) is bool:
            bad = not value
        else:
            bad = [None]
        parent[key] = bad
        yield (key,)
        parent[key] = value


def challenge(net, cert):
    rejected = 0
    for path in mutations(cert):
        # A different vector can still certify the same root obstruction.
        # Test the entire divisibility claim with a zero vector instead.
        if path[:3] == ("db", "obstruction", 0):
            continue
        try:
            net.verify(cert)
        except Invalid:
            rejected += 1
        else:
            raise Invalid(f"surviving mutation {net.name} {path}")
    if cert["db"] and cert["db"]["obstruction"]:
        u, d = cert["db"]["obstruction"]
        false = dict(cert["db"], obstruction=[[0]*len(u), d])
        try:
            net.verify(dict(cert, db=false))
        except Invalid:
            rejected += 1
        else:
            raise Invalid("accepted a perfect power as obstruction")
    for side in ("left", "right"):
        basis = cert[side]
        if len(basis) > 1:
            try:
                net.verify(dict(cert, **{side: [basis[0]] + basis[:-1]}))
            except Invalid:
                rejected += 1
            else:
                raise Invalid("accepted dependent basis")
    net.verify(cert)
    return rejected


def challenge_inputs(spec):
    rejected = 0
    for v in [*spec["laws"].values(), *spec["fluxes"]]:
        for i in range(len(v)):
            v[i] += 1
            try:
                Network(spec)
            except Invalid:
                rejected += 1
            else:
                raise Invalid("undetected moiety or flux corruption")
            v[i] -= 1
    return rejected


def native_rows(net, cert, equilibrium):
    """Translate eligible results to integer inputs and expected signed residuals."""
    def padded(v):
        require(len(v) <= 8, "native dot width")
        return v + [0]*(8-len(v))

    def fits(x):
        return 0 <= x < 2**63

    for law in net.laws:
        for col in transpose(net.N):
            yield ["L", 0, *padded(law), *padded(col)]
        concentrations = net.final + net.initial
        scale = math.lcm(*(x.denominator for x in concentrations))
        coords = [int(x*scale) for x in concentrations]
        if all(map(fits, coords)) and fits(dot(law, coords[:net.m])+dot(law, coords[net.m:])):
            yield ["M", 0, *padded(law), *padded(coords[:net.m]), *padded(coords[net.m:])]
    for cycle in net.fluxes + cert["right"]:
        for row in net.N:
            yield ["R", 0, *padded(row), *padded(cycle)]
    points = net.probes + ([equilibrium] if equilibrium else [])
    for point, state in zip(points, cert["states"], strict=True):
        for j, (u, v, f, b) in enumerate(net.edges):
            if not b or max(sum(net.complexes[t]) for t in (u, v)) > 3:
                continue
            # Preserve one separate numerator per reactant occurrence.
            factors = [[rate] + [x for x, e in zip(point, net.complexes[t]) for _ in range(e)]
                       for t, rate in ((u, f), (v, b))]
            denominators = [math.prod(x.denominator for x in group) for group in factors]
            common = math.lcm(*denominators)
            inputs = []
            for group, divisor in zip(factors, denominators):
                side = [x.numerator for x in group]
                side[0] *= common//divisor
                inputs.extend(side+[1]*(4-len(side)))
            if fits(math.prod(inputs[:4])) and fits(math.prod(inputs[4:])):
                expected = common*(Q(state["forward"][j])-Q(state["backward"][j]))
                require(expected.denominator == 1, "integer flux scale")
                yield ["J", int(expected), *inputs]


def records(name):
    data = (DATA / f"{name}.jsonl").read_bytes()
    require(data.endswith(b"\n"), "missing final newline")
    for line in data.split(b"\n")[:-1]:
        obj = json.loads(line)
        require(json.dumps(obj, sort_keys=True, separators=(",", ":")).encode() == line,
                "noncanonical record")
        yield obj


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rows", type=Path, help="export integer cross-checks")
    options = parser.parse_args()
    counts, seen, stream = Counter(), set(), []
    for spec, cert in zip(records("networks"), records("certificates"), strict=True):
        net = Network(spec)
        require(net.name not in seen, "duplicate network")
        seen.add(net.name)
        status, equilibrium = net.verify(cert)
        examples(net, cert)
        counts[status] += 1
        counts.update(networks=1, reactions=net.r, states=len(cert["states"]),
                      laws=len(net.laws), fluxes=len(net.fluxes), left=len(cert["left"]),
                      right=len(cert["right"]), weak=int(net.weak), zero=int(net.delta == 0),
                      weak_zero=int(net.weak and net.delta == 0),
                      mutations=challenge(net, cert)+challenge_inputs(spec))
        stream.extend(native_rows(net, cert, equilibrium))
    require(len(seen) == 58 and sum(s.startswith("graph-") for s in seen) == 38,
            "incomplete suite")
    require({row[0] for row in stream} == set("LRMJ") and
            {(r[1] > 0) - (r[1] < 0) for r in stream if r[0] == "J"} == {-1, 0, 1},
            "native coverage")
    if options.rows:
        options.rows.write_bytes("".join(" ".join(map(str, row))+"\n" for row in stream).encode())
    print(" ".join(f"{key}={counts[key]}" for key in sorted(counts)))


if __name__ == "__main__":
    main()
