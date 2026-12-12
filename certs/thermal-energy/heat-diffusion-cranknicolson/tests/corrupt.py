"""Require independent Python and native rejection of every false record."""

import argparse
from collections import Counter
from fractions import Fraction
import io
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import records


def changed(lines):
    for i, raw in enumerate(lines):
        fields = raw.decode("ascii").split()
        width, height = map(int, fields[2:4])
        n = width * height
        row = fields[6 + n:]
        # A single wrong tick at one input or output site.
        j = 6 + (i * 37) % (2 * n)
        value = Fraction(fields[j])
        perturbed = fields.copy()
        perturbed[j] = str(value + Fraction(1, value.denominator))
        yield "cell", (" ".join(perturbed) + "\n").encode("ascii")

        # All global invariants including energy survive this permutation.
        for k in range(1, n):
            if row[k] != row[0]:
                row[0], row[k] = row[k], row[0]
                yield "swap", (" ".join(fields[:6 + n] + row) + "\n").encode("ascii")
                break


def invalid():
    good = b"ftcs neumann 1 1 1/4 0 1 1\n"
    for raw in (b"", b"\n", good[:-1], good + b"\n", good + b"!",
                good.replace(b" ", b"  ", 1), good.replace(b" ", b"\t", 1),
                good.replace(b"\n", b"\r\n"), good[:-1] + b" \n", b" " + good,
                good[:-1] + b"\0\n", good[:7] + b"\xff" + good[7:],
                good[:-3] + b"\n", good[:-1] + b" 3\n", b"x" * 22000 + b"\n"):
        yield "syntax", raw
    for idx, values in (
        (0, ("FTCS", "rk", "be2")), (1, ("dirichlet", "Neumann")),
        (2, ("-1", "0", "257", "01", "9223372036854775808", "+1")),
        (3, ("-1", "0", "2", "001")),
        (4, ("-1/8", "3/5", "1/1000000001", "2/8", "0.25", "1e-1")),
        (5, ("-1/4", "1/4")),
        (6, ("-0", "+1", "01", "0/2", "1/1", "1/0", "1/00", "1/-1", "1/",
             "/1", "1/2/3", "1_0", "1.0", "nan", "inf", "-9223372036854775808",
             "1/9223372036854775808", "9" * 41, "1e999999999")),
    ):
        for value in values:
            fields = good.split()
            fields[idx] = value.encode("ascii")
            yield "field", b" ".join(fields) + b"\n"
    for row in (
        "be periodic 1 1 1 0 1 1", "cn periodic 1 1 1 0 1 1",
        "cn neumann 1 1 0 0 1 1", "be neumann 1 1 0 0 1 1",
        "cn neumann 1 2 1 0 1 1 1 1", "be neumann 1 2 1 0 1 1 1 1",
        "ftcs neumann 1 2 1/3 1/4 1 1 1 1", "ftcs periodic 1 2 1/2 -1/4 1 1 1 1",
        "ftcs neumann 3 1 1/4 0 4 0 0 2 1 0",
        "ftcs periodic 1 1 0 0 1000000001 1000000001",
        "be neumann 1 1 1000000001 0 1 1",
        "cn neumann 1 1 1 0 1/9223372036854775807 1/2",
        "ftcs periodic 2 1 0 0 1/4611686018427387905 1/4 1/4611686018427387905 1/4",
        "be neumann 10 1 100 0" + " 1000000000" * 20,
    ):
        yield "domain", (row + "\n").encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verifier", type=Path, default=ROOT / "build/verify")
    exe = parser.parse_args().verifier.resolve()
    corpus = (ROOT / "data/steps.txt").read_bytes()
    # First require both programs to accept the pristine file.
    count = records.verify_stream(io.BytesIO(corpus))
    pristine = subprocess.run([exe, "-"], input=corpus, check=True, capture_output=True)
    if pristine.stderr or pristine.stdout != f"verified {count} records\n".encode("ascii"):
        raise RuntimeError("unexpected response to the valid corpus")
    # A sanitizer failure can also exit with status 1. Only accept an ordinary
    # single-line diagnostic from the verifier.
    diagnostic = re.compile(rb"(?:line [1-9][0-9]*: [A-Za-z -]+|expected nonempty LF-terminated records)\n")
    counts = Counter()
    seen = set()
    for kind, raw in (*changed(corpus.splitlines()), *invalid()):
        if raw in seen:
            raise RuntimeError(f"duplicate case {raw[:100]!r}")
        seen.add(raw)
        try:
            records.verify_stream(io.BytesIO(raw))
        except ValueError as exc:
            if kind in ("cell", "swap") and "nonzero equation residual" not in str(exc):
                raise RuntimeError("equation challenge failed before the residual") from exc
        else:
            raise RuntimeError(f"Python accepted {raw[:100]!r}")
        proc = subprocess.run([exe, "-"], input=raw, capture_output=True)
        if proc.returncode != 1 or not diagnostic.fullmatch(proc.stderr) or proc.stdout:
            raise RuntimeError(f"unexpected native result {proc.returncode} "
                               f"on {raw[:100]!r}: {proc.stderr[:200]!r}")
        if kind in ("cell", "swap") and proc.stderr not in (
            b"line 1: nonzero explicit residual\n", b"line 1: invalid implicit row\n"
        ):
            raise RuntimeError(f"native verifier missed equation challenge: {proc.stderr!r}")
        counts[kind] += 1
    if counts["swap"] < 250 or counts["cell"] < 250:
        raise RuntimeError("insufficient equation challenges")
    print(f"both rejected {len(seen)}/{len(seen)} corruptions {dict(counts)}")


if __name__ == "__main__":
    main()
