"""Rebuild the four JSONL streams and seal their bytes."""

from fractions import Fraction
from hashlib import sha256
from itertools import count
import json
from math import lcm
from pathlib import Path
import runpy
import sys

ROOT = Path(__file__).resolve().parent


def draw_numbers(tag):
    """Stable across interpreter versions, with no dependence on ambient state."""
    for j in count():
        block = sha256(f"{tag}/{j}".encode("ascii")).digest()
        for k in range(0, len(block), 4):
            yield int.from_bytes(block[k:k + 4], "big")


def integer_cases(row, lanes):
    """First lane embeds the actual unit-conductance rational certificate."""
    n = row["n"]
    pairs = [e[:2] for e in row["edges"]]
    m = len(pairs)
    draw = draw_numbers(row["name"])
    B = [[(a == j) - (b == j) for a, b in pairs] for j in range(n)]

    def multiply(A, x):
        return [sum(q * t for q, t in zip(line, x, strict=True)) for line in A]

    def sample(num, limit):
        return [next(draw) % (2 * limit + 1) - limit for _ in range(num)]

    scale = lcm(*(Fraction(q).denominator for q in row["u"] + row["i"]))

    def scaled(key):
        return [int(Fraction(x) * scale) for x in row[key]]

    cases = []
    for lane in range(lanes):
        if lane == 0:
            u, i, ext = map(scaled, ("u", "i", "external"))
            g, r = [1] * m, [1] * m
        elif lane % 2 == 0:
            u = sample(n, 8000)
            g = [1 + next(draw) % 5 for _ in pairs]
            r = [60 // w for w in g]
            i = [(u[a] - u[b]) * w for (a, b), w in zip(pairs, g)]
            ext = multiply(B, i)
        else:
            # Independent inputs reveal sign errors hidden by exact solutions.
            u, i, ext = sample(n, 10**6), sample(m, 10**6), sample(n, 10**11)
            g = [1 + next(draw) % 10000 for _ in pairs]
            r = [1 + next(draw) % 10000 for _ in pairs]
            if lane == 1:
                u = [(-1)**j * 10**6 for j in range(n)]
                i = [(-1)**j * 10**6 for j in range(m)]
                ext = [(-1)**j * 10**12 for j in range(n)]
                g, r = [10000] * m, [10000] * m
        drop = multiply(zip(*B), u)
        div = multiply(B, i)
        Lu = multiply(B, [v * w for v, w in zip(drop, g)])
        cases.append(dict(u=u, i=i, g=g, r=r, external=ext, divergence=div, drop=drop,
                          tellegen=sum(q * t for q, t in zip(u, div)),
                          power=sum(w * x**2 for w, x in zip(r, i)),
                          residual=[q - t for q, t in zip(Lu, ext)]))
    return dict(name=row["name"], n=n, pairs=pairs, scale=scale, cases=cases)


def streams():
    networks = runpy.run_path(str(ROOT / "generate.py"))
    examples = runpy.run_path(str(ROOT / "examples.py"))
    rows = list(networks["networks"]())
    unit = [row for row in rows if row["name"].endswith("-unit")]
    yield "networks", rows
    yield "stars", networks["stars"]()
    yield "examples", examples["records"]()
    yield "native", (integer_cases(row, 128 + j % 8) for j, row in enumerate(unit))


def main(write):
    manifest = []
    for name, records in streams():
        path = ROOT / "data" / (name + ".jsonl")
        encoded = "".join(json.dumps(r, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False) + "\n" for r in records).encode("ascii")
        if write:
            path.write_bytes(encoded)
        elif path.read_bytes() != encoded:
            raise ValueError(f"stale data in {path.name}")
        manifest.append(f"{sha256(encoded).hexdigest()}  data/{path.name}\n")
    sums = ROOT / "SHA256SUMS"
    payload = "".join(sorted(manifest, key=lambda line: line[66:])).encode("ascii")
    if write:
        sums.write_bytes(payload)
    elif sums.read_bytes() != payload:
        raise ValueError("stale checksum manifest")
    print("deterministic data " + ("written" if write else "verified"))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--write"]):
        raise SystemExit("usage: make_data.py [--write]")
    main(bool(sys.argv[1:]))
