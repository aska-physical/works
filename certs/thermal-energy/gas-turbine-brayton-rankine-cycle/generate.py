"""Regenerate the certificates in memory, or replace them with --write."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import binary32
import maps
from cycles import brayton, rankine
from designs import BACK_WORK, COUNTEREXAMPLES, CYCLES, map_points
from proofs import prove


def encode(row):
    return {name: None if value is None else str(value) for name, value in row.items()}


def comparison(inputs):
    t, h, c, d, v, pressure, p, steam = map(Q, inputs)
    gas = brayton(t, h, c, d)
    water = rankine(v, pressure, p, steam)
    return encode(dict(tau=t, theta=h, eta_c=c, eta_t=d, **water,
                       brayton_bwr=gas["bwr"], advantage=gas["bwr"] / water["rankine_bwr"]))


def certificates():
    return {
        "theorems": prove(),
        "cycles": {name: encode(brayton(*map(Q, args))) for name, args in CYCLES.items()},
        "back_work": [comparison(args) for args in BACK_WORK],
        "counterexamples": {
            **{name: encode(brayton(*map(Q, args))) for name, args in COUNTEREXAMPLES.items()},
            "binary32 sign reversal": binary32.witness(),
        },
    }


def regenerate(write=False):
    report = json.dumps(certificates(), sort_keys=True, indent=2, allow_nan=False)
    blobs = {"data/certificates.json": (report + "\n").encode(), "data/maps.txt": maps.table(map_points())}
    blobs["SHA256SUMS"] = "".join(
        f"{sha256(data).hexdigest()}  {path}\n" for path, data in blobs.items()
    ).encode("ascii")

    if write:
        (ROOT / "data").mkdir(exist_ok=True)
    for name, data in blobs.items():
        if write:
            (ROOT / name).write_bytes(data)
        elif data != (ROOT / name).read_bytes():
            raise ValueError(f"regeneration differs in {name}")
    print("Certificates, maps and SHA256SUMS", "written" if write else "match byte for byte")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace the committed artefacts")
    regenerate(parser.parse_args().write)
