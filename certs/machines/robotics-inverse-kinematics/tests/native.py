"""Cross-check regular records with the independent native rational verifier."""

import argparse
import ctypes as ct
import json
import subprocess
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def vector(row, n):
    if type(row) is not list or len(row) != n:
        raise ValueError("invalid vector size")
    return row


def matrix(data, rows, cols):
    return [item for row in vector(data, rows) for item in vector(row, cols)]


def cases(records):
    chains = set()
    for row in records:
        if row["kind"] != "regular":
            continue
        name, n = row["id"], row["n"]
        if type(n) is not int or n not in (2, 3, 6, 7):
            raise ValueError("unsupported chain")
        chains.add(n)
        if n == 7:
            tail = matrix(row["projector"], 7, 7) + vector(row["self_motion"], 7)
        elif n == 6:
            tail = matrix(row["target"], 3, 4)
        else:
            tail = vector(row["target"], 3)
        fields = (matrix(row["q"], n, 2) + matrix(row["pose"], 3, 4)
                  + matrix(row["J"], 6, n) + vector(row["wrench"], 6)
                  + vector(row["tau"], n) + [row["w2"]] + vector(row["rates"], n)
                  + vector(row["twist"], 6) + [row["power"]] + tail)
        if any(type(v) is not str or not v.isascii() or set(v) & {"\0", "\t", "\n", "\r"}
               for v in fields):
            raise ValueError("invalid native field")
        yield name, n, fields, 0

        # Vary one field at a time. Only wrench components outside ker(Jᵀ)
        # are observable through tau. Exercise one such component per chain.
        active = next(i for i, r in enumerate(row["J"]) if any(v != "0" for v in r))
        codes = ([3]*(2*n) + [4]*12 + [5]*(6*n) + [None]*6 + [6]*n + [7]
                 + [8]*(n + 7) + [9]*len(tail))
        codes[8*n + 12 + active] = 6
        for i, code in enumerate(codes):
            if code is not None:
                altered = fields.copy()
                altered[i] = str(Fraction(fields[i]) + 1)
                yield f"{name} field {i}", n, altered, code

    if chains != {2, 3, 6, 7}:
        raise ValueError("incomplete set of regular chains")
    yield "bad chain", 4, fields, 1
    yield "truncated fields", n, fields[:-1], 1
    for bad in ("", "00", "-0", "+1", " 1", "0/2", "1/0", "1/1", "1/02", "4/6",
                "1/", "1/-2", "1/2x", "3.14", str(2**127), str(-(2**127))):
        yield f"malformed rational {bad!r}", n, [bad, *fields[1:]], 2
    for bad in (str(2**126), f"1/{2**126}"):
        yield "square overflow", n, [bad, *fields[1:]], 3


def shared_results(samples):
    path = ROOT / "build" / "libverify.so"
    if not path.is_file():
        subprocess.run(["make", "-s", "build/libverify.so"], cwd=ROOT, check=True)
    verify = ct.CDLL(str(path)).verify_chain
    verify.argtypes = [ct.c_uint, ct.c_size_t, ct.POINTER(ct.c_char_p)]
    verify.restype = ct.c_int
    for _, n, fields, _ in samples:
        array = (ct.c_char_p * len(fields))(*(s.encode("ascii") for s in fields))
        yield verify(n, len(fields), array)


def standalone_results(samples, executable):
    lines = (str(n) + "\t" + "\t".join(fields) + "\n" for _, n, fields, _ in samples)
    result = subprocess.run([executable], input="".join(lines).encode("ascii"),
                            stdout=subprocess.PIPE, check=True)
    return map(int, result.stdout.splitlines())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, help="use the standalone sanitizer executable")
    args = parser.parse_args()
    with (ROOT / "data" / "certificates.jsonl").open(encoding="utf-8") as stream:
        samples = list(cases(map(json.loads, stream)))
    results = standalone_results(samples, args.exe) if args.exe else shared_results(samples)
    regular = 0
    for (label, _, _, expected), actual in zip(samples, results, strict=True):
        if actual != expected:
            raise ValueError(f"{label} expected status {expected}, got {actual}")
        regular += expected == 0
    print(f"native regular={regular} rejected={len(samples) - regular}")


if __name__ == "__main__":
    main()
