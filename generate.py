"""Write the certificate corpus, or compare a fresh construction byte for byte."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from producer import obstructions, physics, spectrum


def build():
    groups = {
        "dispersion": physics.dispersion(),
        "fronts": physics.cones(),
        "obstructions": obstructions.generate(),
        "rounding": physics.rounding(),
        "spectrum": spectrum.generate(),
    }
    result = {}
    for name, rows in groups.items():
        lines = (json.dumps(r, sort_keys=True, separators=(",", ":")) + "\n" for r in rows)
        result[f"data/{name}.jsonl"] = "".join(lines).encode("ascii")
    result["SHA256SUMS"] = "".join(
        f"{hashlib.sha256(content).hexdigest()}  {path}\n"
        for path, content in sorted(result.items())
    ).encode("ascii")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", action="store_true", help="do not write any files")
    args = parser.parse_args()
    if not args.compare:
        (ROOT / "data").mkdir(exist_ok=True)
    for name, content in build().items():
        if args.compare:
            if (ROOT / name).read_bytes() != content:
                raise ValueError(f"{name} differs from the deterministic construction")
        else:
            (ROOT / name).write_bytes(content)
    print("Regeneration matched every byte." if args.compare else "Wrote data and SHA256SUMS.")


if __name__ == "__main__":
    main()
