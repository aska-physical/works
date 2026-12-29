"""Exercise every input limit independently of the batch generator."""

import json
from pathlib import Path
import runpy
import struct
import subprocess
import tempfile


BASE = [12, 3, 7, 4, 8, 5, 18, 90, 30, 150, 45, 400, 1700]
CAPS = [50, 10, 10, 80, 30, 10, 30, 200, 200, 200, 200, 1000, 3000]
FIELDS = "p a g alpha u s k h t w d l tm".split()
ONE = struct.Struct("<8sI14I")


def rejected_inputs():
    yield None
    yield []
    yield {}
    yield dict(zip(FIELDS[:-1], BASE))
    yield dict(zip(FIELDS, BASE), extra=7)
    for i, field in enumerate(FIELDS):
        for bad in (0, -1, CAPS[i]+1, True, None, str(BASE[i]), 1.0):
            row = dict(zip(FIELDS, BASE))
            row[field] = bad
            yield row
    yield dict(zip(FIELDS, BASE), tm=300)
    yield dict(zip(FIELDS, BASE), k=10)


def pack(row=BASE, mask=40):
    return ONE.pack(b"LPBFv001", 1, *row, mask)


def rejected_tables():
    valid = pack()
    for field, cap in enumerate(CAPS):
        for value in (0, cap+1, 0xffffffff):
            row = BASE.copy()
            row[field] = value
            yield pack(row)
    yield pack(BASE[:-1]+[300])
    yield pack(BASE[:6]+[10]+BASE[7:])
    for mask in (0, 9, 15, 16, 31, 32, 48, 63, 65, 0xffffffff):
        yield pack(mask=mask)
    for size in (0, 1, 7, 8, 11, 12, 20, len(valid)-1):
        yield valid[:size]
    yield valid + b"\x00"
    yield b"lpbf" + valid[4:]
    for count in (0, 2, 1048577, 0xffffffff):
        yield valid[:8] + struct.pack("<I", count) + valid[12:]


def run(program, path, data, expected, diagnostic):
    path.write_bytes(data)
    result = subprocess.run([program, path], capture_output=True, timeout=10)
    if result.returncode != expected or diagnostic not in result.stdout + result.stderr:
        raise RuntimeError((program, result.returncode, result.stdout, result.stderr))
    if b"Sanitizer" in result.stderr or b"runtime error" in result.stderr:
        raise RuntimeError(result.stderr)


def main():
    oracle = runpy.run_path("oracle.py")
    # Check the control and distinguish rejection from any unrelated failure.
    if oracle["analyse"](dict(zip(FIELDS, BASE)))["mask"] != 40:
        raise ValueError("invalid control mask")
    inputs = list(rejected_inputs())
    for row in inputs:
        try:
            oracle["analyse"](row)
        except ValueError as exc:
            if str(exc).startswith("invalid "):
                continue
            raise
        raise RuntimeError("accepted invalid grid " + repr(row))
    print(f"Rejected {len(inputs)}/{len(inputs)} invalid oracle inputs")

    invalid = list(rejected_tables())
    with tempfile.TemporaryDirectory(dir="build") as scratch:
        path = Path(scratch) / "test.bin"
        for program in ("build/verify", "build/sanitised"):
            run(program, path, pack(), 0, b"0 differing bits")
            for blob in invalid:
                run(program, path, blob, 2, b"invalid table")
            for bit in (16, 32):
                run(program, path, pack(mask=40 ^ bit), 1, b"1 differing bits")
            run(program, path, pack(mask=33), 1, b"mismatch")
            print(f"{program} rejected {len(invalid)}/{len(invalid)} malformed tables"
                  " and 3/3 false masks")

    # Independently replay the five single-precision instructions with
    # exactly representable input integers and a store at every operation.
    trace = json.loads(Path("certificates/binary32.json").read_bytes())["trace"]

    def check_word(i, value):
        word = struct.pack(">f", value)
        if word.hex() != trace[i]["bits"]:
            raise ValueError("binary32 bit pattern")
        return struct.unpack(">f", word)[0]

    x, y = check_word(0, 140/198), check_word(1, 99/140)
    check_word(4, check_word(2, x*x) + check_word(3, y*y))


if __name__ == "__main__":
    main()
