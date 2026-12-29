"""Reject corrupt files at the native CLI, including complete lost rows."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

# A, B and S have all entries 1, so every input coordinate affects an output.
ROW = [1]*36 + [16]*4 + [-512] + [4]*16 + [-192]


def encode(values):
    return (" ".join(map(str, values)) + "\n").encode("ascii")


def faults():
    for index in range(len(ROW)):
        for delta in (-1, 1):
            row = ROW.copy()
            row[index] += delta
            yield encode(row)
    good = encode(ROW)
    yield b""
    yield good[:-1]
    yield good[2:]
    yield b"1 " + good
    yield good + good
    yield good.replace(b" ", b"\x00", 1)
    for first in (b"-", b"+1", b"1.0", b"9"*2048, b"9223372036854775808",
                  b"-9223372036854775809", b"-9223372036854775808", b"67108865"):
        yield first + good[1:]


def check_reader(binary):
    with TemporaryDirectory() as directory:
        path = Path(directory) / "vectors.txt"

        def run(data, n=1):
            path.write_bytes(data)
            p = subprocess.run([binary, path, str(n)], capture_output=True, timeout=10)
            if p.returncode == 0 and not p.stderr:
                return True
            if p.returncode == 1 and b"native verification failed:" in p.stderr:
                return False
            raise RuntimeError(f"unexpected process result {p.returncode} {p.stderr!r}")

        if not run(encode(ROW)) or run(encode(ROW), 2):
            raise RuntimeError("unexpected result for valid or shortened file")
        for i, bad in enumerate(faults(), 1):
            if run(bad):
                raise RuntimeError(f"accepted corrupt file {i}")
        print(f"{binary} rejected {i + 1} corrupt files")


if __name__ == "__main__":
    check_reader(sys.argv[1])
