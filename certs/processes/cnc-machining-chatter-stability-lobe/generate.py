"""Regenerate all public records in memory. Writing requires --write."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import algebra
import chart
import dynamics as law
import grid
import rounding


def pair(interval):
    return list(map(str, interval))


def cases():
    rows = []
    for z in (0, Q(1, 256), Q(401, 80400), Q(17, 128), Q(3, 4)):
        for r in (Q(1, 2), Q(127, 128), Q(1), Q(201, 200), Q(9, 8), Q(3, 2), Q(2)):
            if z == 0 and r == 1:
                continue
            active = len(rows) % 4 + 1
            real, imag = law.receptance(r, z, 16384)
            limit = law.limit_depth(r, z, 16384, 2048, active)
            row = {
                "r": str(r), "zeta": str(z), "active": active,
                "re": str(real), "im": str(imag),
                "tangent": str(imag/real) if real else None,
                "floor_mm": str(law.floor_depth(z, 16384, 2048, active)),
                "limit_mm": None if limit is None else str(limit),
            }
            if z:
                row["minimum"] = {"r_squared": str(1+2*z),
                                  "re": str(-1/(4*16384*z*(1+z)))}
            if limit is not None:
                n = len(rows) % 5
                _, cosine, sine = law.phase(r, z)
                row["branch"] = {
                    "index": n, "cos": str(cosine), "sin": str(sine),
                    "rpm": pair(law.outward(law.speed_bounds(r, z, n, 1000, 4))),
                }
            rows.append(row)
    return rows


def pocket():
    z, q = Q(401, 80400), Q(1, 5)
    depth = q * law.depth_scale(16384, 2048, 2)
    floor = law.floor_depth(z, 16384, 2048, 2)
    bands = []
    for n in range(4):
        lo, hi = law.forbidden_band(z, q, n, 1000, 4)
        bands.append({"index": n, "low": pair(law.outward(lo)), "high": pair(law.outward(hi))})
    speeds = [Q(60300, 7), 12000, 13500, 15000, 20100]
    return {
        "zeta": str(z), "gain": str(q), "depth_mm": str(depth),
        "floor_mm": str(floor), "multiple": str(depth/floor),
        "edge_ratios": [pair(law.outward(bounds, 10**17)) for bounds in law.edge_ratios(z, q)],
        "forbidden_rpm": bands, "stable_rpm": [12000, 15000],
        "decisions": {str(v): law.classify(v, z, q, 1000, 4) for v in speeds},
    }


def reversals():
    records = []
    for witness in rounding.witnesses():
        r, z = Q(witness["frequency_ratio"]), Q(witness["damping"])
        rpm = law.outward(law.speed_bounds(r, z, 0, 1000, 4))
        records.append({"lobe": 0, "rpm": pair(rpm), "witness": witness})
    return records


def encode(data):
    return (json.dumps(data, sort_keys=True, indent=2, allow_nan=False) + "\n").encode("ascii")


def generate(write=False, emit_grid=False):
    report, samples, speeds = grid.build()
    records = {
        "algebra": algebra.certify(), "binary32": reversals(),
        "frequencies": cases(), "grid": report, "pocket": pocket(),
    }
    files = {f"data/{name}.json": encode(value) for name, value in records.items()}
    files["data/lobes.svg"] = chart.render(law.forbidden_band)
    sums = "".join(f"{sha256(blob).hexdigest()}  {name}\n" for name, blob in sorted(files.items()))
    files["SHA256SUMS"] = sums.encode("ascii")
    for name, blob in files.items():
        path = ROOT / name
        if write:
            path.write_bytes(blob)
        elif path.read_bytes() != blob:
            raise ValueError(f"regeneration differs at {name}")
    if emit_grid:
        (ROOT / "build").mkdir(exist_ok=True)
        (ROOT / "build/grid.txt").write_bytes(samples)
        (ROOT / "build/speeds.tsv").write_bytes(speeds)
    print("Regenerated", len(records), "records, chart and SHA256SUMS", "(written)" if write else "(byte-identical)")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace tracked records and their hashes")
    parser.add_argument("--grid", action="store_true", help="also write the native test inputs")
    options = parser.parse_args()
    generate(options.write, options.grid)
