"""Verify committed witnesses independently of generation. Test corruption in memory."""

import argparse
from collections import Counter
from fractions import Fraction
import hashlib
import json
from math import lcm
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from checker import obstructions, physics, spectrum


FILES = {
    "dispersion": (physics, dict(forward=140, cutoff=28, decay=137)),
    "fronts": (physics, dict(cone=4)),
    "obstructions": (obstructions, dict(tm_axis=35, te00=15, tem=36)),
    "rounding": (physics, dict(rounding=12)),
    "spectrum": (spectrum, dict(bandwidth=24, lattice=219)),
}


def corpus(root=ROOT):
    directory = root / "data"
    paths = sorted(directory.iterdir())
    if [p.name for p in paths] != [f"{key}.jsonl" for key in sorted(FILES)]:
        raise ValueError("missing or unexpected data file")
    blobs = {p: p.read_bytes() for p in paths}
    manifest = "".join(hashlib.sha256(buf).hexdigest() + "  data/" + p.name + "\n"
                       for p, buf in blobs.items())
    if (root / "SHA256SUMS").read_bytes() != manifest.encode("ascii"):
        raise ValueError("incomplete or mismatched checksums")
    for path, buf in blobs.items():
        module, expected = FILES[path.stem]
        lines = buf.splitlines(keepends=True)
        if len(lines) != len(set(lines)):
            raise ValueError(f"duplicate record in {path.name}")
        counts = Counter()
        for number, line in enumerate(lines, 1):
            try:
                row = json.loads(line)
                canonical = json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False)
                if line != (canonical + "\n").encode("ascii"):
                    raise ValueError("noncanonical JSON")
                module.verify(row)
                counts[row["kind"]] += 1
            except ValueError as exc:
                raise ValueError(f"{path.name} line {number} failed: {exc}") from exc
            yield module, row
        if counts != expected:
            raise ValueError(f"incomplete {path.name}")


def corrupt_fields(value):
    """Replace each leaf in turn and truncate each nonempty list."""
    if type(value) is dict:
        for key, item in value.items():
            for altered in corrupt_fields(item):
                yield {**value, key: altered}
    elif type(value) is list:
        yield value[:-1] if value else [None]
        for i, item in enumerate(value):
            for altered in corrupt_fields(item):
                yield value[:i] + [altered] + value[i+1:]
    else:
        yield None


def reject(module, row):
    try:
        module.verify(row)
    except ValueError:
        return 1
    raise ValueError(f"accepted corruption: {row!r}")


def native_record(row):
    """Lift k0, m/a and n/b to a common integer scale, preserving exact claims."""
    k = Fraction(row["k0"])
    x, y = row["m"] / Fraction(row["a"]), row["n"] / Fraction(row["b"])
    scale = lcm(k.denominator, x.denominator, y.denominator)
    delta = Fraction(row["kz2"]) * scale**2
    if delta.denominator != 1:
        raise ValueError("nonintegral scaled dispersion")
    state = {"forward": 1, "cutoff": 0, "decay": -1}[row["kind"]]
    values = [int(v * scale) for v in (k, x, y)]
    values.extend((delta.numerator, state, len(row.get("flow", {}))))
    if state == 1:
        c, eta = Fraction(row["c"]), Fraction(row["eta"])
        values.extend((c.numerator, eta.numerator))
        # Change speed and impedance units independently so both references are integers.
        for key, base in (("vp", c), ("vg", c), ("zte", eta), ("ztm", eta)):
            value = Fraction(row[key]) * base.denominator
            values.extend((value.numerator, value.denominator))
    else:
        values.extend([0] * 10)
    return " ".join(map(str, values)) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", metavar="FILE", type=Path, help="write validated C replay rows")
    args = parser.parse_args()
    rows = list(corpus())
    replay = []
    counts = Counter()
    targeted = malformed = flows = te = tm = 0
    for module, row in rows:
        counts[row["kind"]] += 1
        if "kz2" in row:
            replay.append(native_record(row))
        flows += len(row.get("flow", {}))
        te += row.get("te", 0)
        tm += row.get("tm", 0)
        targeted += sum(reject(module, bad) for bad in module.mutations(row))
        malformed += sum(reject(module, bad) for bad in corrupt_fields(row))
        malformed += reject(module, dict(row, surplus=0))
        for key in row:
            malformed += reject(module, {k: v for k, v in row.items() if k != key})
    if args.export:
        args.export.write_bytes("".join(replay).encode("ascii"))
    print("certificates", len(rows), " ".join(f"{k}={v}" for k, v in sorted(counts.items())))
    print(f"positive_flows={flows} lattice_te={te} lattice_tm={tm} lattice_total={te+tm}")
    print(f"rejected targeted={targeted} structural={malformed} total={targeted+malformed}")


if __name__ == "__main__":
    main()
