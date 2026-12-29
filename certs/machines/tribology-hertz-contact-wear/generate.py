"""Rebuild all evidence in memory. Only --write changes tracked files."""

import argparse
import hashlib
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import binary32
import evidence
import shear


def encode(value):
    return (json.dumps(value, ensure_ascii=False, indent=2, sort_keys=True,
                       allow_nan=False) + "\n").encode("utf-8")


def generate():
    yield "binary32", binary32.generate()
    yield "contact", evidence.contact()
    yield "service", evidence.service()
    yield "shear", shear.generate()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--write", action="store_true", help="replace certificates and digests")
    action.add_argument("--check", action="store_true", help="compare bytes (default)")
    write = parser.parse_args().write
    directory = ROOT / "certificates"
    if write:
        directory.mkdir(exist_ok=True)
    files = {directory / (name + ".json"): encode(data) for name, data in generate()}
    existing = set(directory.iterdir())
    if existing - files.keys() or (not write and existing != files.keys()):
        raise ValueError("unexpected certificate inventory")
    files[ROOT / "SHA256SUMS"] = "".join(
        f"{hashlib.sha256(data).hexdigest()}  {path.relative_to(ROOT).as_posix()}\n"
        for path, data in files.items()).encode("ascii")
    for path, data in files.items():
        if write:
            path.write_bytes(data)
        elif path.read_bytes() != data:
            raise ValueError("regeneration mismatch in " + path.name)
    print("Wrote certificates and SHA256SUMS" if write else "Certificates and SHA256SUMS match byte for byte")


if __name__ == "__main__":
    main()
