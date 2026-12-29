"""Build the reaction specifications. A reversible pair occupies one column."""

import argparse
import json
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

OUTPUT = Path(__file__).resolve().parent / "data" / "networks.jsonl"


def network(name, names, edges, *, laws=None, fluxes=(), probes=(), c0=None, xi=None):
    species = names.split()

    def vector(complex_name):
        # Repeated tokens encode multiplicity. The empty string denotes zero.
        parts = complex_name.split()
        if set(parts).difference(species):
            raise ValueError(complex_name)
        return [parts.count(s) for s in species]

    def stringify(nums):
        return [str(Q(x)) for x in nums]

    reactions = [[vector(a), vector(b), str(Q(f)), str(Q(r))] for a, b, f, r in edges]
    if xi is None:
        xi = [Q((-1 if reverse != "0" and j % 2 else 1) * (j+1), 31)
              for j, (_, _, _, reverse) in enumerate(reactions)]
    sample = list(range(2, 2+len(species)))
    while sample in probes:
        sample = [x+1 for x in sample]
    return dict(id=name, species=species, reactions=reactions, laws=laws or {},
                fluxes=list(fluxes), c0=stringify(c0 or range(9, 9+len(species))),
                xi=stringify(xi), probes=[stringify(p) for p in (*probes, sample)])


def biochemical():
    binding = ("E S", "ES", 2, 1)
    for name, backward in (("michaelis-menten", 0), ("reversible-enzyme", "1/3")):
        yield network(name, "E S ES P", [binding, ("ES", "E P", 1, backward)],
                      laws={"enzyme": [1, 0, 1, 0], "substrate": [0, 1, 1, 1]})
    yield network("futile-cycle", "S SP E F ES FSP",
                  [binding, ("ES", "E SP", 1, 0),
                   ("F SP", "FSP", 2, 1), ("FSP", "F S", 1, 0)],
                  laws={"substrate": [1, 1, 0, 0, 1, 1], "kinase": [0, 0, 1, 0, 1, 0],
                        "phosphatase": [0, 0, 0, 1, 0, 1]},
                  fluxes=[[1]*4], probes=[[1]*6])
    yield network("brusselator", "X Y",
                  [("", "X", 1, 0), ("X", "Y", 3, 0),
                   ("X X Y", "X X X", 1, 0), ("X", "", 1, 0)],
                  fluxes=[[1, 0, 0, 1], [0, 1, 1, 0]], probes=[[1, 3]])
    yield network("lotka-volterra", "X Y",
                  [("X", "X X", 1, 0), ("X Y", "Y Y", 1, 0), ("Y", "", 1, 0)],
                  fluxes=[[1, 1, 1]], probes=[[1, 1]])
    yield network("schlogl", "X", [("X X", "X X X", 6, 1), ("", "X", 6, 11)],
                  fluxes=[[1, -1]], probes=[[1], [2], [3], [4]])


def elemental():
    yield network("combustion-reforming", "CH4 O2 CO2 H2O CO H2",
                  [("CH4 O2 O2", "CO2 H2O H2O", 1, 1), ("CO CO O2", "CO2 CO2", 1, 1),
                   ("H2 H2 O2", "H2O H2O", 1, 1), ("CH4 H2O", "CO H2 H2 H2", 1, 1)],
                  laws={"C": [1, 0, 1, 0, 1, 0], "H": [4, 0, 0, 2, 0, 2],
                        "O": [0, 2, 2, 1, 1, 0]}, fluxes=[[2, -1, -3, -2]])
    yield network("nitrogen-oxidation", "NH3 O2 NO H2O NO2 N2",
                  [("NH3 "*4 + "O2 "*5, "NO "*4 + "H2O "*6, 1, 0),
                   ("NO NO O2", "NO2 NO2", 1, 0),
                   ("NH3 "*4 + "NO "*6, "N2 "*5 + "H2O "*6, 1, 0)],
                  laws={"N": [1, 0, 1, 0, 1, 2], "H": [3, 0, 0, 2, 0, 0],
                        "O": [0, 2, 1, 1, 2, 0]})


def ring(name, rates, steady, **kwargs):
    size = len(rates)
    names = "ABCD"[:size]
    edges = [(names[j], names[(j+1) % size], f, b)
             for j, (f, b) in enumerate(rates)]
    return network(name, " ".join(names), edges, laws={"total": [1]*size},
                   fluxes=[[1]*size], probes=[steady], **kwargs)


def rings():
    for p, shape in ((3, "triangle"), (4, "square")):
        points = [Q(i, i+1) for i in range(1, p+1)]
        yield ring(shape, list(zip(points[1:]+points[:1], points)), points)
        yield ring("driven-" + shape, [(p+1, 1)] + [(1, 1)]*(p-1),
                   [1] + list(range(p, 1, -1)))
    yield ring("irreversible-triangle", [(1, 0)]*3, [1]*3)
    yield ring("stiff-triangle", [(10**9, 1), (1, "1e-9"), ("1e-9", 10**9)],
               [1, 10**9, 10**18], c0=[4, 2, 1],
               xi=[Q(4*10**9-2, 3*10**9), Q(2-Q(1, 10**9), 3*10**9),
                   Q(Q(1, 10**9)-4*10**9, 3*10**9)])


def arithmetic():
    yield network("sqrt-two", "X", [("", "X X", 2, 1)])
    yield network("rational-root", "X", [("", "X X", 9, 25)])
    yield network("even-cycle", "X", [("", "X X", 2, 1), ("X X", "X "*4, 2, 1),
                                        ("X "*4, "", 1, 4)], fluxes=[[1]*3])
    yield network("coupled-root", "X Y", [("", "X Y", 2, 1), ("X", "Y", 3, 1)])
    yield network("coprime", "X Y", [("X X", "Y Y Y", 2, 1)],
                  laws={"total": [3, 2]}, probes=[[2, 2]])
    big = 2**157 + 213
    yield network("large-integers", "A B", [("A", "B", big, big-1),
                                            ("B B", "A A", (big-1)**2, big**2)],
                  laws={"total": [1, 1]}, fluxes=[[2, 1]],
                  c0=[big, big], xi=[Q(big, 3), Q(1, big)], probes=[[big-1, big]])


def four_species():
    """All connected labeled simple graphs on A, B, C, D with a known DB point."""
    names = "ABCD"
    pairs = list(combinations(range(4), 2))
    for mask in range(1 << len(pairs)):
        links = [(a, b) for i, (a, b) in enumerate(pairs) if mask & (1 << i)]
        reached = {0}
        for _ in range(3):
            for a, b in links:
                if a in reached or b in reached:
                    reached.update((a, b))
        if len(reached) != 4:
            continue
        point = [Q(2+i, 3+mask % (i+2)) for i in range(4)]
        edges = [(names[a], names[b], point[b], point[a]) for a, b in links]
        yield network(f"graph-{mask:02d}", " ".join(names), edges,
                      laws={"total": [1]*4}, probes=[[11*x for x in point]])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    rows = [*biochemical(), *elemental(), *rings(), *arithmetic(), *four_species()]
    content = "".join(json.dumps(row, sort_keys=True, separators=(",", ":")) + "\n"
                      for row in rows).encode()
    if args.check:
        if OUTPUT.read_bytes() != content:
            raise SystemExit("networks.jsonl differs from specifications")
    else:
        OUTPUT.write_bytes(content)
    print(f"networks={len(rows)}")


if __name__ == "__main__":
    main()
