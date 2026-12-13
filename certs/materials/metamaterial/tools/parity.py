"""Rebuild the stream in memory and compare full CLI outputs, including LF."""
from collections import Counter
from hashlib import sha256
from pathlib import Path
import subprocess
import sys


def run(*cmd):
    result = subprocess.run(cmd, capture_output=True, check=False)
    if result.returncode or result.stderr:
        raise RuntimeError((cmd, result.returncode, result.stderr))
    return result.stdout


def same(title, actual, expected):
    if actual != expected:
        raise ValueError(f"{title} output mismatch")


def main():
    path = Path("corpus/certificates.txt")
    data = path.read_bytes()
    expected = (sha256(data).hexdigest()+"\n").encode()
    py = sys.executable
    same("regeneration", run(py, "-I", "-B", "python/verify.py", "--generate"), data)
    records = data.decode().splitlines()[1:]
    counts = Counter(row.split()[0] for row in records)
    print(len(records), "records", *sorted(counts.items()))
    for flags in (("-I", "-B"), ("-I", "-O", "-B"), ("-I", "-B", "-W", "error"),
                  ("-I", "-O", "-B", "-W", "error")):
        same(" ".join(flags), run(py, *flags, "python/verify.py", path), expected)
    for program in ("build/verify", "build/verify-san"):
        same(program, run(program, path), expected)
    print("4 Python modes and 2 C builds", expected.decode().strip())

    grid = run(py, "-I", "-B", "-W", "error", "python/sweep.py")
    if grid.count(b"\n") != 16384:
        raise ValueError("sweep length")
    for program in ("build/sweep", "build/sweep-san"):
        same(program, run(program), grid)
    counts = Counter(row.split()[-1].decode() for row in grid.splitlines())
    print("sweep", sha256(grid).hexdigest(), sorted(counts.items()))


if __name__ == "__main__":
    main()
