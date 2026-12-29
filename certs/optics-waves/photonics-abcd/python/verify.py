"""Validate canonical ASCII records before incorporating them in SHA-256."""
import hashlib
from pathlib import Path
import sys

# Isolated mode omits the script directory. Resolve only our local modules.
sys.path.insert(0, str(Path(__file__).resolve().parent))

import bragg
import cavity
from core import Q, check
import fresnel
import polar

LIMIT = (1 << 127) - 1
MAX_LINE = 32768
VERIFIERS = {name: module.verify for module, tags in (
    (fresnel, "FRESNEL BREWSTER TIR CRITICAL"),
    (bragg, "STACK AR DBR DEFECT FLANK DRIFT"),
    (cavity, "RAY CAVITY BOW"),
    (polar, "POLAR JONES REJECT"),
) for name in tags.split()}


def number(token):
    check(0 < len(token) <= 80, "numeric field length")
    parts = token.split("/")
    check(len(parts) <= 2, "invalid rational")
    x = Q(*map(int, parts))
    check(str(x) == token, "noncanonical rational")
    check(abs(x.numerator) <= LIMIT and x.denominator <= LIMIT, "field range")
    return x


def verify_line(line):
    check(len(line) <= MAX_LINE and line.endswith(b"\n"), "line framing")
    tag, *tokens = line[:-1].decode("ascii").split(" ")
    check(1 <= len(tokens) <= 256, "field count")
    values = [number(t) for t in tokens]
    if tag == "SWEEP":
        check(len(values) == 8 and values[0].denominator == 1, "sweep shape")
        i = int(values[0])
        check(0 <= i < 10000, "point index")
        bragg.verify_point(i, values[1:5])
        cavity.verify_point(i, values[5:])
    else:
        check(tag in VERIFIERS, "unknown tag")
        VERIFIERS[tag](tag, values)


def verify_files(paths):
    digest = hashlib.sha256()
    count = 0
    check(paths, "supply at least one certificate file")
    for path in paths:
        with open(path, "rb") as source:
            rows = 0
            while line := source.readline(MAX_LINE + 1):
                try:
                    verify_line(line)
                except (ValueError, ArithmeticError) as exc:
                    raise ValueError(f"{path} line {rows+1} rejected ({exc})") from exc
                digest.update(line)
                rows += 1
            check(rows, "empty file")
            count += rows
    return f"{digest.hexdigest()}  {count}"


if __name__ == "__main__":
    try:
        print(verify_files(sys.argv[1:]))
    except (ValueError, OSError) as error:
        sys.exit(f"rejected: {error}")
