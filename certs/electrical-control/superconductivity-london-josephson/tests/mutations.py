"""Corrupt parsed certificates so rejection cannot rely on file hashes."""

from fractions import Fraction
import json
from pathlib import Path
import runpy


ROOT = Path(__file__).resolve().parents[1]
DEPENDENT = {
    "slab": "inv r ratio next_ratio bound interior next_interior",
    "gl": "k2 upper2 ratio2 gap tag",
    "junction": "c s phi0 ej current u0 tilt slope margin freq tag",
    "squid": "c1 s1 c2 s2 diff current sym peak2 sym2 min2 max2 span",
    "ring": "phi0 flux circulation fluxoid lo hi energy shifted",
    "lower": "lower ratio ratio2 gibbs_below gibbs_above",
    "binary32": "exact total_bits bias_bits critical_bits ratio_bits square_bits margin_bits",
}


def corruptions(name, row, index):
    if index == 0:
        yield "extra", dict(row, extra="0")
        for key in row:
            incomplete = row.copy()
            del incomplete[key]
            yield f"missing {key}", incomplete
            yield f"null {key}", {**row, key: None}
        yield "noncanonical", {**row, DEPENDENT[name].split()[0]: "2/2"}
        yield "zero denominator", {**row, DEPENDENT[name].split()[0]: "1/0"}
    for field in DEPENDENT[name].split():
        old = row[field]
        if field.endswith("_bits"):
            bad = f"{int(old, 16) ^ 1:08x}"
        elif field == "tag":
            bad = {"I": "II", "II": "boundary", "boundary": "I",
                   "critical": "sub", "sub": "over", "over": "critical"}[old]
        elif type(old) is int:
            bad = old + 1
        else:
            bad = str(Fraction(old) + 1)
        yield field, {**row, field: bad}
    if name == "slab":
        for field in ("B", "J"):
            values = row[field]
            yield f"short {field}", {**row, field: values[:-1]}
            for slot in sorted({0, len(values)//2, len(values)-1}):
                damaged = values.copy()
                damaged[slot] = str(Fraction(damaged[slot]) + Fraction(1, 101))
                yield f"{field}[{slot}]", {**row, field: damaged}
    if name == "ring":
        yield "fractional winding", dict(row, n="1/2")
        yield "boolean winding", dict(row, n=True)
        yield "wrong winding", dict(row, n=row["n"]+1)


def main():
    primary = runpy.run_path(str(ROOT / "verify.py"))["check_record"]
    limits = runpy.run_path(str(ROOT / "verify_limits.py"))["check_record"]
    count = 0
    for name in DEPENDENT:
        check = limits if name in ("binary32", "lower") else primary
        with (ROOT / "data" / f"{name}.jsonl").open(encoding="ascii") as stream:
            for index, line in enumerate(stream):
                row = json.loads(line)
                check(name, row)
                for fault, broken in corruptions(name, row, index):
                    try:
                        check(name, broken)
                    except ValueError:
                        count += 1
                    else:
                        raise SystemExit(f"undetected {name} mutation at row {index+1} ({fault})")
    print(f"Python mutations rejected={count} escaped=0")


if __name__ == "__main__":
    main()
