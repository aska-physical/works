"""Verify submitted values by conservation, signs and uniqueness.

This reader does not import the table generator. Checks run unchanged under
optimisation. Mutations enter after parsing and bypass file hashes.
"""

from fractions import Fraction as Q
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import binary32
import cases as c
from theorems import prove


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def rational(s):
    require(type(s) is str, "a rational must be a string")
    try:
        x = Q(s)
    except (ValueError, ZeroDivisionError) as error:
        raise ValueError(f"invalid rational {s}") from error
    require(str(x) == s, f"non-canonical rational {s}")
    return x


def fields(row, names="", **fixed):
    """Check the row schema, pin inputs and return rational outputs in order."""
    keys = names.split()
    require(type(row) is dict and row.keys() == set(keys) | fixed.keys(), "unexpected fields")
    for key, value in fixed.items():
        require(type(row[key]) is type(value) and row[key] == value, f"wrong {key}")
    return tuple(rational(row[key]) for key in keys)


def invariants(rows):
    for d, row in zip(c.DIAGRAMS, rows, strict=True):
        fields(row, name=d.name, temperature_C=d.temperature, components=2,
               phases=list(d.phases), freedom=0, constituent=d.constituent,
               wt_percent=list(map(str, (d.a, d.e, d.b))))
        require(0 <= d.a < d.e < d.b <= 100, "invalid diagram")
        p = len(set(row["phases"]))
        require(p == 3 and row["components"] + 1 == p + row["freedom"], "phase rule")


def balance(d, x, u, v):
    # The determinant b-a is positive, so this linear system has one solution.
    require(u + v == 1 and u*d.a + v*d.b == x, "tie-line mass or solute imbalance")


def partitions(rows):
    inputs = ((d, x) for d in c.DIAGRAMS for x in d.charges())
    for (d, x), row in zip(inputs, rows, strict=True):
        phase = "none" if x == d.e else d.phases[0 if x < d.e else 2]
        u, v, p, r, left, right = fields(
            row, "low high primary reacted reacted_low reacted_high",
            name=d.name, bulk=str(x), phase=phase)
        balance(d, x, u, v)
        require(min(p, r, left, right, u, v) >= 0, "negative phase amount")
        require(p + r == 1 and left + right == r, "constituent mass")
        require((p == 0) == (x == d.e), "primary at invariant")
        endpoint = d.a if x <= d.e else d.b
        require(p*endpoint + r*d.e == x and left*d.a + right*d.b == r*d.e,
                "constituent solute")
        extra_low, extra_high = (p, 0) if x <= d.e else (0, p)
        require(left + extra_low == u and right + extra_high == v, "regrouping")


def outside(rows):
    inputs = ((d, x) for d in c.DIAGRAMS for x in d.outside)
    for (d, x), row in zip(inputs, rows, strict=True):
        u, v = fields(row, "low high", name=d.name, bulk=str(x), kind="counterexample",
                      single_phase=d.phases[0 if x < d.a else 2])
        balance(d, x, u, v)
        require((0 <= x < d.a and v < 0 and u > 1)
                or (d.b < x <= 100 and u < 0 and v > 1), "missing outside obstruction")


def solidification(rows):
    for (d, x, limit), row in zip(c.PATHS, rows, strict=True):
        require(type(row) is dict and type(row.get("steps")) is list and row["steps"],
                "missing freezing history")
        steps = row["steps"]
        k, eq, end, excess = fields(row, "k equilibrium remaining excess", name=d.name,
                                    bulk=str(x), limit=str(limit), steps=steps)
        require(d.phases[1] == "liquid" and 0 < k < 1 and k*d.e == d.a, "partition coefficient")
        require(0 <= eq < 1 and (1-eq)*d.a + eq*d.e == x, "equilibrium liquid")
        l, cl, trapped, deficit = Q(1), x, Q(0), Q(0)
        for i, step in enumerate(steps):
            r, m, cs, new_l, new_cl = fields(
                step, "r frozen solid_concentration liquid liquid_concentration")
            require(0 < r <= limit < 1 and m == r*l and new_l + m == l, "increment mass")
            require(cs == k*cl and 0 < cs < cl < new_cl <= d.e, "enrichment")
            require(new_l*new_cl + m*cs == l*cl, "local solute")
            trapped += m*cs
            deficit += m*(d.a - cs)
            require(trapped + new_l*new_cl == x, "cumulative solute")
            if i + 1 < len(steps):
                require(r == limit and new_cl < d.e, "premature step truncation")
            l, cl = new_l, new_cl
        require(cl == d.e and l == end and 0 < end < 1, "terminal liquid")
        require(0 < deficit == excess*(d.e-d.a) and end - eq == excess,
                "strict liquid excess")


def strength(rows):
    previous = None
    for t, row in zip(c.ROOTS, rows, strict=True):
        fine = t < c.CRITICAL_ROOT
        over = 6*(c.BASE*t + c.SLOPE) > c.MODULUS*t
        d, hp, y = fields(row, "diameter classical strength", root=str(t),
                          regime="sliding" if fine else "Hall–Petch",
                          kind="counterexample" if over else "instance")
        require(t > 0 and t*t == d and (hp-c.BASE)*t == c.SLOPE, "classical branch")
        if fine:
            require((y-c.BASE)*c.CRITICAL_ROOT**2 == c.SLOPE*t, "inverse branch")
            require(y < hp, "missing reversal")
        else:
            require(y == hp, "wrong branch")
        if over:
            require(6*hp > c.MODULUS, "expected shear bound violation")
        require(0 < 8*y < c.MODULUS, "strength outside conservative bound")
        if previous is not None:
            old_d, old_y = previous
            require(d < old_d and (y < old_y if fine else y > old_y), "monotonicity")
        previous = d, y


def holds(rows):
    require(0 < c.START < c.FINISH and c.HOLD_TEMP < c.STEEL.temperature, "hold range")
    for time, row in zip(c.TIMES, rows, strict=True):
        bounds = (0, 0) if time <= c.START else (1, 1) if time >= c.FINISH else (0, 1)
        fields(row, temperature_C=c.HOLD_TEMP, bulk=str(c.STEEL.e), seconds=str(time),
               start_s=c.START, finish_s=c.FINISH, pearlite_min=bounds[0], pearlite_max=bounds[1])


CHECKS = dict(invariants=invariants, partitions=partitions, outside=outside,
              solidification=solidification, strength=strength, holds=holds,
              binary32=binary32.verify)


def reject_number(s):
    raise ValueError(f"non-integer JSON number {s}")


def parse(data):
    rows = [json.loads(line, parse_float=reject_number, parse_constant=reject_number)
            for line in data.splitlines()]
    require(c.serialise(rows) == data, "non-canonical JSON")
    return rows


def leaves(obj):
    """Locations of every scalar claim, including all intermediate steps."""
    for key, value in (obj.items() if isinstance(obj, dict) else enumerate(obj)):
        if isinstance(value, (dict, list)):
            yield from leaves(value)
        else:
            yield obj, key, value


def corrupt(value):
    if type(value) is int:
        return value + 1
    if value[0] in "-0123456789":
        return str(rational(value) + 1)
    return value + "!"


def require_rejection(check, rows, description):
    try:
        check(rows)
    except ValueError:
        return 1
    raise RuntimeError(f"surviving mutation in {check.__name__} ({description})")


def mutations(check, rows):
    killed = 0
    for container, key, value in leaves(rows):
        container[key] = corrupt(value)
        try:
            killed += require_rejection(check, rows, key)
        finally:
            container[key] = value
    for subset in (rows[1:], rows + rows[:1], list(reversed(rows))):
        killed += require_rejection(check, subset, "coverage or order")
    check(rows)
    return killed


def main():
    total = counterexamples = killed = 0
    theorems = prove()
    require(tuple(CHECKS) == c.TABLES, "coverage mismatch")
    for name, check in CHECKS.items():
        rows = parse((c.ROOT / "data" / f"{name}.jsonl").read_bytes())
        check(rows)
        killed += mutations(check, rows)
        total += len(rows)
        counterexamples += sum(row.get("kind") == "counterexample" for row in rows)
    print(f"{theorems} theorems, {total-counterexamples} instances, "
          f"{counterexamples} counterexamples, {total} records")
    print(f"Python mutations killed {killed}/{killed} (100%)")


if __name__ == "__main__":
    main()
