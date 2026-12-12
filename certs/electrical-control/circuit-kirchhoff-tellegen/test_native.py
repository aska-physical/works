"""Exercise the public C reader and oracle comparison, including failures."""

from pathlib import Path
import subprocess
import sys
import tempfile


def trials(program, file):
    def run(stream, error=None):
        file.write_bytes(stream.encode("ascii"))
        result = subprocess.run([program, file], capture_output=True, text=True, timeout=10)
        if error is None:
            if result.returncode != 0 or result.stderr or "differing_bits=0" not in result.stdout:
                raise RuntimeError(result.stderr or "native verification failed")
        elif (result.returncode != 1 or len(result.stderr.splitlines()) != 1
              or not result.stderr.startswith("native: " + error)):
            raise RuntimeError(f"expected {error!r}, got {result}")

    def pack(seq):
        return " ".join(map(str, seq))

    # One edge with a negative current and deliberately nonzero Lu - I.
    good = [1, 2, 1, 1, 0, 1, 1, -2, -2, 4, 3, -1, 1, -2, 2, 3, -6, 12, 13, -13]
    run(pack(good))
    # All 64 labelled edges contribute with the same sign. Exercise both
    # extreme residuals, a full vector and an extra scalar lane.
    a, b = 10**6, 10**12
    stream = [1, 2, 64, 9] + [0, 1] * 64
    for k in range(9):
        sign = (-1)**k
        flow = sign * 64 * a
        residual = sign * (b + 64 * 10000 * 2 * a)
        stream += [sign * a, -sign * a] + [sign * a] * 64 + [10000] * 128
        stream += [-sign * b, sign * b, flow, -flow] + [sign * 2 * a] * 64
        stream += [128 * a**2, 64 * 10000 * a**2, residual, -residual]
    run(pack(stream))

    malformed = [
        ("", "missing"), ("1x", "invalid integer delimiter"),
        ("+", "missing"), (str(2**63), "integer overflow"),
        (str(-2**63), "integer overflow"), (pack(good) + " 1", "trailing data"),
        ("1 2 1 1 1 1", "self-loop"),
    ]
    bounds = [(1, 128), (2, 32), (1, 64), (1, 1024), (0, 1), (0, 1),
              (-a, a), (-a, a), (-a, a), (1, 10000), (1, 10000), (-b, b), (-b, b)]
    for index, (lo, hi) in enumerate(bounds):
        for bad in (lo - 1, hi + 1):
            malformed.append((pack(good[:index] + [bad] + good[index+1:]), "integer out of range"))
    for end in range(1, len(good)):
        malformed.append((pack(good[:end]), "missing"))
    for index in range(len(bounds), len(good)):
        damaged = good.copy()
        damaged[index] ^= 1
        malformed.append((pack(damaged), "scalar batch=0"))
    for stream, reason in malformed:
        run(stream, reason)
    print(f"native reader+oracle mutations_rejected={len(malformed)} limits=PASS")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        trials(Path(sys.argv[1]).resolve(), Path(directory) / "cases.txt")
