"""Demand specific input diagnostics so an unrelated failure cannot pass."""

from pathlib import Path
import subprocess

RANGES = (
    (1, 1000), (1, 1000), (1, 1000), (1, 2000), (1, 8), (1, 20000),
    (-5000, 5000), (-5000, 5000), (-5000, 5000),
    (1, 500), (1, 4000), (1, 1000), (1, 20000),
)
DOMAIN = b"Integer outside the kernel domain"
MISSING = b"Missing or invalid integer"


def reject(data, message):
    result = subprocess.run(["build/audit"], input=data, capture_output=True)
    if result.returncode != 1 or result.stderr.strip() != message:
        raise ValueError(f"expected {message!r}, got status {result.returncode} "
                         f"and {result.stderr!r}")


def main():
    data = Path("build/designs.txt").read_bytes()
    header, first, rest = data.split(b"\n", 2)
    words = first.split()

    def replaced(index, value):
        row = words.copy()
        row[index] = str(value).encode("ascii")
        return b"\n".join((header, b" ".join(row), rest))

    count = 0
    for j, (lo, hi) in enumerate(RANGES):
        for outside in (lo - 1, hi + 1):
            reject(replaced(j, outside), DOMAIN)
            count += 1

    malformed = [
        (b"", MISSING),
        (b"16398\n", DOMAIN),
        (b"16400\n", DOMAIN),
        (header + b"\n-", MISSING),
        (header + b"\n1/2", b"Unexpected character after integer"),
        (replaced(0, 2**31), b"Integer outside the fixture format"),
        (replaced(len(RANGES), -1), DOMAIN),
        (data.rsplit(None, 1)[0], MISSING),
        (data + b"1", b"Invalid end of fixture"),
    ]
    for case, message in malformed:
        reject(case, message)
    print(f"Rejected {count} out-of-range inputs and {len(malformed)} malformed fixtures")


if __name__ == "__main__":
    main()
