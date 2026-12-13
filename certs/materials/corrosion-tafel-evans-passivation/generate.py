"""Reproduce all public numerical evidence without external data."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import binary32
import diagram
import examples
import stern


def records():
    return {"evans": examples.evans(), "stern": stern.generate(),
            "galvanic": examples.galvanic(), "passivation": examples.passivation(),
            "protection": examples.protection(), "binary32": binary32.generate()}


def encode(row):
    return (json.dumps(row, sort_keys=True, indent=2, allow_nan=False) + "\n").encode("ascii")


def files():
    evidence = records()
    outputs = {f"certificates/{name}.json": encode(row) for name, row in evidence.items()}
    outputs["docs/evans.svg"] = diagram.draw(evidence["evans"])
    sums = "".join(f"{sha256(data).hexdigest()}  {name}\n"
                   for name, data in sorted(outputs.items()))
    outputs["SHA256SUMS"] = sums.encode("ascii")
    return outputs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--write", action="store_true", help="replace public artefacts")
    options.add_argument("--check", action="store_true", help="compare in memory (default)")
    args = parser.parse_args()
    for name, data in files().items():
        path = ROOT / name
        if args.write:
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(data)
        elif path.read_bytes() != data:
            raise ValueError(f"regeneration mismatch in {name}")
    print("Certificates, Evans diagram and SHA256SUMS " +
          ("written" if args.write else "reproduced byte for byte"))


if __name__ == "__main__":
    main()
