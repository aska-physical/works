"""Test both readers against damaged files in an isolated temporary directory."""

import hashlib
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify


def jsonl_tests(work):
    shutil.copytree(ROOT / "data", work / "data")
    path = work / "data" / "dispersion.jsonl"
    manifest = work / "SHA256SUMS"
    old = (ROOT / manifest.name).read_bytes()
    original = path.read_bytes()
    first, rest = original.split(b"\n", 1)

    def digest(buf):
        return hashlib.sha256(buf).hexdigest().encode("ascii")

    def expect_failure(error):
        try:
            list(verify.corpus(work))
        except ValueError as exc:
            if error in str(exc):
                return
            raise
        raise ValueError(f"missed corpus corruption ({error})")

    manifest.write_bytes(old[:-1])
    expect_failure("checksums")
    manifest.write_bytes(old)
    path.write_bytes(rest)
    expect_failure("checksums")
    # Recompute checksums to reach validation beneath the integrity check.
    changes = [
        (rest, "incomplete"),
        (first + b"\n" + original, "duplicate record"),
        (original[:-1], "noncanonical JSON"),
        (b" " + original, "noncanonical JSON"),
        (b'{"a":"1",' + original[1:], "noncanonical JSON"),
        (original.replace(b'"vp":"5/3"', b'"vp":"6/3"', 1), "unreduced rational"),
        (original.replace(b'"vp":"5/3"', b'"vp":"2"', 1), "phase or dispersion derivative"),
    ]
    for blob, reason in changes:
        path.write_bytes(blob)
        manifest.write_bytes(old.replace(digest(original), digest(blob)))
        expect_failure(reason)
    return len(changes) + 2


def replay_tests(work):
    path = work / "input.txt"
    good = (ROOT / ".build/replay.txt").read_bytes().splitlines()[0]
    fields = good.split()
    cases = [
        good + b" 1", good + b"junk", good + b"\x00", b"0" * 512, b" ",
        b" ".join(fields[:-1]), b"9" * 25 + good, good.replace(b" ", b"+", 1),
    ]
    for i, value in enumerate(fields):
        bad = fields.copy()
        bad[i] = str(int(value) + 1).encode("ascii")
        cases.append(b" ".join(bad))
    for case in cases:
        path.write_bytes(good + b"\n" + case + b"\n")
        for name in ("waveguide", "sanitized"):
            result = subprocess.run([ROOT / ".build" / name, "--replay", path], capture_output=True)
            if result.returncode != 1 or result.stderr != b"invalid replay row 2\n":
                raise ValueError(f"unexpected {name} result for {case!r}: {result.stderr!r}")
    return len(cases)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp:
        files = jsonl_tests(Path(tmp))
        replay = replay_tests(Path(tmp))
        print(f"rejected corpus_corruptions={files} replay_corruptions_per_build={replay}")
