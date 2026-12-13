"""Black-box parser and data corruption tests, independent of the file manifest."""

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


ROOT = Path(__file__).resolve().parent


def main(binary):
    source = (ROOT / "data/native.jsonl").read_bytes()
    head, tail = source.split(b"\n", 1)
    row = json.loads(head)
    # First record is n=2. Offsets are zero based.
    fields = (2, 6, 10, 14, 18, 22, 26, 28)  # P H K R A Q x z
    limits = (512, 512, 512, 512, 8, 512, 1 << 40, 1 << 40)
    count = 0
    with TemporaryDirectory() as folder:
        path = Path(folder) / "fault.jsonl"

        def rejected(data, diagnostic=b"invalid or missing"):
            nonlocal count
            path.write_bytes(data)
            result = subprocess.run([binary, path], capture_output=True, timeout=15)
            if result.returncode != 1 or diagnostic not in result.stderr:
                raise RuntimeError(f"unexpected fault result {count}: {result.stderr!r}")
            count += 1

        def patch(index, value):
            changed = row.copy()
            changed[index] = value
            return json.dumps(changed, separators=(",", ":")).encode() + b"\n" + tail

        for i, value in [(0, 4), (1, 0), (1, -1), (1, 513), (1, True),
                         (1, 10**80), (30, 2**56 + 1)]:
            rejected(patch(i, value))
        for i, limit in zip(fields, limits):
            rejected(patch(i, limit + 1))
            rejected(patch(i, -limit - 1))
        for replacement in (b"-0", b"+2", b"02", b"2.0", b" 2", b"", b"\x00"):
            rejected(b"[2," + replacement + source[4:])
        rejected(source[:-1])
        rejected(source + b"\n", b"trailing data")
        # These changes are within the grammar. Require the numerical
        # comparison to reject them, independently of the parser.
        for i in (1, *fields, *range(30, len(row))):
            rejected(patch(i, row[i] + 1), b"differing_bits=")
    print(f"native input PASS mutations={count}")


if __name__ == "__main__":
    if len(sys.argv) == 2:
        main(Path(sys.argv[1]).resolve())
    elif len(sys.argv) == 1:
        # Standalone verification also works on a clean source tree.
        with TemporaryDirectory() as scratch:
            exe = Path(scratch) / "verify"
            subprocess.run(["cc", "-std=c11", "-Wall", "-Wextra", "-Werror",
                            "-Wpedantic", "-O2", "native/kernels.c", "native/verify.c",
                            "-o", exe], cwd=ROOT, check=True)
            subprocess.run([exe, ROOT / "data/native.jsonl"], check=True)
            main(exe)
    else:
        raise SystemExit("usage: verify_native.py [executable]")
