"""Negative tests at the text boundary of the native verifier."""

import argparse
import subprocess
from pathlib import Path


BUILD = Path(__file__).resolve().parents[1] / "build"


def exercise(executable, payload, diagnostic):
    result = subprocess.run([executable], input=payload, capture_output=True, timeout=10)
    if result.returncode != 1 or diagnostic not in result.stderr:
        raise RuntimeError(f"expected rejection {diagnostic!r}, got "
                           f"{result.returncode} {result.stderr!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sanitized", action="store_true")
    args = parser.parse_args()
    executable = BUILD / ("sanitize" if args.sanitized else "verify")
    stream = (BUILD / "rows").read_bytes()
    first, rest = stream.split(b"\n", 1)
    fields = first.split()

    def replace(column, value):
        changed = fields.copy()
        changed[column] = value
        return b" ".join(changed) + b"\n" + rest

    malformed = [
        b"", b"\n" + rest, b" " * 1024 + stream, first + b"\x00\n" + rest,
        first + b" 0\n" + rest, b" ".join(fields[:-1]) + b"\n" + rest,
        stream[:-1], rest, stream + b"\n", replace(0, b"+"), replace(4, b"1.0"),
        replace(11, b"3x"), replace(18, b"0"), replace(18, b"129"),
        replace(20, b"9223372036854775808"), replace(26, b"-9223372036854775809"),
    ]
    malformed.extend(replace(i, boundary) for i in range(18) for boundary in (b"-33", b"33"))
    for payload in malformed:
        exercise(executable, payload, b"invalid input")

    # Flip one bit in each reference column of the final (partial-vector) row.
    head, last = stream[:-1].rsplit(b"\n", 1)
    for i in range(10):
        row = last.split()
        row[19+i] = str(int(row[19+i]) ^ 1).encode("ascii")
        diagnostic = f"differing_bits=1\nrow=4099 field={i+1} ".encode("ascii")
        exercise(executable, head + b"\n" + b" ".join(row) + b"\n", diagnostic)
    print(f"native stream rejections malformed={len(malformed)} one-bit=10")


if __name__ == "__main__":
    main()
