"""Rebuild or byte-compare the committed JSON Lines corpus and its manifest."""

import argparse
import hashlib
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent


def artifacts():
    polar = runpy.run_path(str(ROOT / "polar.py"))
    interfaces = runpy.run_path(str(ROOT / "interfaces.py"))
    sources = {
        "drift": interfaces["drift"],
        "fresnel": interfaces["fresnel"],
        "polarization": polar["records"],
    }
    manifest = []
    for name, source in sources.items():
        path = f"data/{name}.jsonl"
        body = b"".join(
            (json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False)
             + "\n").encode("ascii")
            for row in source()
        )
        manifest.append(f"{hashlib.sha256(body).hexdigest()}  {path}\n")
        yield path, body
    yield "SHA256SUMS", "".join(manifest).encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace checked-in files")
    args = parser.parse_args()
    if args.write:
        (ROOT / "data").mkdir(exist_ok=True)
    for path, body in artifacts():
        if args.write:
            (ROOT / path).write_bytes(body)
        elif body != (ROOT / path).read_bytes():
            raise SystemExit(f"regeneration mismatch in {path}")
        print(f"{path}  {len(body)} bytes")


if __name__ == "__main__":
    main()
