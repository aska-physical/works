"""Emit or check the complete canonical certificate corpus."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys

# Isolated interpreters omit the script directory from the search path.
SOURCE = Path(__file__).resolve().parent
sys.path.insert(0, str(SOURCE))
import beam
import buckling
import oracle
import shear


DATA = SOURCE.parent / "data" / "certificates.jsonl"
INVENTORY = {
    "element": 3, "beam": 24, "betti": 8, "mechanism": 2, "asymmetry": 1,
    "effective_lengths": 1, "buckling": 12, "locking": 28, "binary32": 5, "kernel": 16,
}


class InvalidRecord(ValueError):
    """The submitted sequence differs from the recomputed corpus."""


def _standard(value):
    if type(value) is Fraction:
        return f"{value.numerator}/{value.denominator}"
    if type(value) in (int, str):
        return value
    if isinstance(value, (list, tuple)):
        return [_standard(v) for v in value]
    if isinstance(value, dict) and all(type(k) is str for k in value):
        return {k: _standard(v) for k, v in value.items()}
    raise TypeError("certificate values must be exact")


def encode(row):
    payload = json.dumps(_standard(row), sort_keys=True, separators=(",", ":"))
    return (payload + "\n").encode("ascii")


def recompute():
    """Use trusted parameters only. All algebraic checks run before comparison."""
    inventory = Counter()
    lines = []
    for module in (beam, buckling, shear, oracle):
        for row in module.records():
            inventory[row["kind"]] += 1
            lines.append(encode(row))
    if inventory != INVENTORY or len(set(lines)) != len(lines):
        raise ArithmeticError("unexpected certificate inventory")
    return tuple(lines)


def check_stream(stream, reference):
    """Bound input work by the canonical line lengths. Never parse untrusted JSON."""
    for i, line in enumerate(reference, start=1):
        if stream.readline(len(line) + 1) != line:
            raise InvalidRecord(f"certificate {i} missing, altered or noncanonical")
    if stream.read(1):
        raise InvalidRecord("unexpected bytes after final certificate")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--emit", action="store_true", help="write fresh JSON lines to stdout")
    cli.add_argument("path", nargs="?", type=Path, help="check this file instead of the corpus")
    args = cli.parse_args()
    if args.emit and args.path:
        cli.error("--emit takes no input file")
    reference = recompute()
    if args.emit:
        sys.stdout.buffer.writelines(reference)
        return
    try:
        with (args.path or DATA).open("rb") as stream:
            check_stream(stream, reference)
    except (InvalidRecord, OSError) as error:
        cli.exit(1, f"verification failed: {error}\n")
    print(f"verified {len(reference)} exact records in {len(INVENTORY)} families")


if __name__ == "__main__":
    main()
