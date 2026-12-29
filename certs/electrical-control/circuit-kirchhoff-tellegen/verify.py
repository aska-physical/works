"""Verify the sealed corpus. This entry point loads no generation code."""

from fractions import Fraction
import hashlib
import json
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parent
FILES = ("examples", "native", "networks", "stars")
ORDER = ("u", "i", "g", "r", "external", "divergence", "drop", "tellegen", "power", "residual")


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def read_data():
    data = {}
    sums = ""
    folder = ROOT / "data"
    require(sorted(f.stem for f in folder.glob("*.jsonl")) == list(FILES), "file coverage")
    for name in FILES:
        raw = (folder / (name + ".jsonl")).read_bytes()
        sums += f"{hashlib.sha256(raw).hexdigest()}  data/{name}.jsonl\n"
        rows = []
        for line in raw.decode("ascii").splitlines(keepends=True):
            obj = json.loads(line)
            require(json.dumps(obj, allow_nan=False, sort_keys=True, separators=(",", ":"))
                    + "\n" == line, "noncanonical JSON")
            rows.append(obj)
        data[name] = rows
    require((ROOT / "SHA256SUMS").read_bytes() == sums.encode("ascii"), "checksum mismatch")
    return data


def native_input(batches, rows):
    """Flatten authenticated integer rows into the C reader's order."""
    sources = {r["name"]: r for r in rows if r["name"].endswith("-unit")}
    require(len(batches) == len(sources) and {b["name"] for b in batches} == set(sources),
            "native topology coverage")
    lines = [str(len(batches))]
    total = solutions = 0
    tails = set()
    for batch in batches:
        require(set(batch) == {"name", "n", "pairs", "scale", "cases"}, "batch schema")
        n, pairs, cases, scale = (batch[k] for k in ("n", "pairs", "cases", "scale"))
        row = sources[batch["name"]]
        require(type(n) is int and n == row["n"] and pairs == [e[:2] for e in row["edges"]]
                and all(type(x) is int for pair in pairs for x in pair), "native topology")
        require(type(scale) is int and scale > 0 and 8 <= len(cases) <= 1024, "lane count")
        m = len(pairs)
        tails.add(len(cases) % 8)
        lines.append(f"{n} {m} {len(cases)}")
        lines.extend(f"{a} {b}" for a, b in pairs)
        for k, case in enumerate(cases):
            require(set(case) == set(ORDER), "lane schema")
            words = []
            for key, length in zip(ORDER, (n, m, m, m, n, n, m, None, None, n), strict=True):
                field = case[key]
                if length is None:
                    field = [field]
                else:
                    require(type(field) is list and len(field) == length, "lane shape")
                require(all(type(x) is int and -2**63 < x < 2**63 for x in field), "int64 range")
                words.extend(field)
            if k == 0:
                for key, source in (("u", "u"), ("i", "i"), ("external", "external"),
                                    ("drop", "v")):
                    require(case[key] == [Fraction(x) * scale for x in row[source]], "scaling")
                require(case["power"] == Fraction(row["power"]) * scale**2, "power scaling")
            if k % 2 == 0:
                weight = 1 if k == 0 else 60
                require(all(g * r == weight and i == g * v for g, r, i, v in
                            zip(case["g"], case["r"], case["i"], case["drop"])), "scaled Ohm")
                require(case["divergence"] == case["external"] and not any(case["residual"])
                        and case["power"] == weight * case["tellegen"], "solution lane")
                solutions += 1
            else:
                require(any(case["residual"]), "missing nonzero residual")
            lines.append(" ".join(map(str, words)))
            total += 1
    require(tails == set(range(8)), "SIMD remainder coverage")
    print(f"integer lanes={total} solutions={solutions} independent_inputs={total-solutions}")
    return "\n".join(lines) + "\n"


def main(export):
    data = read_data()
    checks = runpy.run_path(str(ROOT / "check_networks.py"))
    killed = checks["verify"](data["networks"], data["stars"])
    examples = runpy.run_path(str(ROOT / "check_examples.py"))
    killed += examples["verify"](data["examples"])
    print("Wardrop affine+cubic=3/2->2 ohmic=3/2->4/3 binary32+binary64 drift=PASS")
    payload = native_input(data["native"], data["networks"])
    if export:
        (ROOT / "build").mkdir(exist_ok=True)
        (ROOT / "build" / "native.txt").write_bytes(payload.encode("ascii"))
    print(f"Python mutations_rejected={killed} PASS")


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--export"]):
        raise SystemExit("usage: verify.py [--export]")
    main(bool(sys.argv[1:]))
