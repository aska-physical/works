"""Exercise bad tables and rebuild each altered native kernel in isolation."""

import struct
import subprocess
import sys
import tempfile
from pathlib import Path

BUILD = Path("../build")
TABLE = BUILD / "table.bin"
FIELDS = ("R h0 hn h1 m k L b w Y V v0_num vn_num v1_num vd "
          "p s c F f Z z U u").split()
CAPS = (4096, 400, 400, 400, 32, 32, 128, 128, 8, 32, 64,
        1000000, 1000000, 1000000, 1000000, 64, 64, 1024, 80000, 128,
        65536, 65536, 65536, 65536)
N = len(FIELDS)
HEADER = struct.Struct("<4sII")
ROW = struct.Struct(f"<{N + 1}I")


def expect(runner, table, status, message, *args):
    result = subprocess.run([runner, table, *args], capture_output=True, text=True)
    err = result.stderr
    if (result.returncode != status or message not in err
            or "Sanitizer" in err or "runtime error:" in err):
        raise RuntimeError(
            f"{runner} expected {status} {message!r}, got {result.returncode}\n"
            f"{result.stdout}{err}"
        )


def first_row():
    with TABLE.open("rb") as stream:
        magic, n, cols = HEADER.unpack(stream.read(HEADER.size))
        if magic != b"ROLL" or not n or cols != N:
            raise ValueError("unexpected batch format")
        row = []
        for column in range(N + 1):
            stream.seek(HEADER.size + 4 * column * n)
            row.append(struct.unpack("<I", stream.read(4))[0])
    return row


def invalid_tables(row):
    header = HEADER.pack(b"ROLL", 1, N)
    data = ROW.pack(*row)
    yield b""
    yield header[:11]
    yield HEADER.pack(b"ROLL", 0, N)
    yield HEADER.pack(b"ROLL", (1 << 20) + 1, N)
    yield HEADER.pack(b"ROLL", 1, N + 1) + data
    yield HEADER.pack(b"ROll", 1, N) + data
    yield header + data[:-1]
    yield header + data + b"\0"

    def changed(**values):
        # Small products leave room to exercise each overflow guard separately.
        fields = dict.fromkeys(FIELDS, 1)
        fields.update(R=100, h0=100, hn=75, h1=50, L=10, b=3)
        fields.update(values)
        return header + ROW.pack(*(fields[key] for key in FIELDS), 0)

    for field, cap in zip(FIELDS, CAPS, strict=True):
        if field not in ("m", "Z", "U"):
            yield changed(**{field: 0})
        yield changed(**{field: cap + 1})
    yield changed(h0=75)
    yield changed(hn=50)
    yield changed(R=25)
    yield changed(b=10)
    yield changed(V=64, vd=1000000)
    yield changed(R=4096, m=32)
    yield changed(R=4096, k=32, h0=400)
    yield changed(f=128, w=8, Y=32, L=128, k=32)
    yield changed(Z=65536, c=1024)
    yield changed(z=65536, F=80000)
    yield changed(R=200, z=65536)
    yield changed(z=65536, L=128)
    yield changed(k=32, U=65536, f=128, w=8, Y=32)
    yield changed(m=32, F=80000, u=65536)
    yield changed(m=32, p=64, s=64, u=65536)
    yield changed(m=32, k=32, p=62, s=64, U=65536, u=4096, L=128, b=127)


def fixtures(runner, work):
    path = work / "case.bin"
    row = first_row()
    header = HEADER.pack(b"ROLL", 1, N)
    path.write_bytes(header + ROW.pack(*row))
    expect(runner, path, 0, "")
    expect(runner, path, 2, "invalid", "--unknown")
    malformed = list(invalid_tables(row))
    for case in malformed:
        path.write_bytes(case)
        expect(runner, path, 2, "invalid")
    row[-1] ^= 1
    path.write_bytes(header + ROW.pack(*row))
    expect(runner, path, 1, "mismatch")
    print(f"{len(malformed)} invalid tables, bad option and wrong mask rejected")


SCALAR = (
    ("pull >= resist", "pull > resist"),
    ("pull < resist && traction >= slope", "pull < resist && traction > slope"),
    ("h*v0 == n*vn", "n*v0 == n*vn"),
    ("2*drag*left", "2*drag*b"),
    ("gap+m*l", "gap+m*b"),
    ("gap*c <= r*y*m", "gap*c < r*y*m"),
    ("drag*left*(n+t)", "drag*left*(h+t)"),
    ("v1*t == roll*n", "v1*h == roll*n"),
    ("vn == roll", "vn == v1"),
    ("Z*c*w*d*f", "Z*c*w*a*f"),
    ("2*ks*U + u*drag*b", "2*ks*U + u*drag*left"),
    ("i < count", "i + 1 < count"),
)
PACKED = (
    ("GE(pull,resist)", "GT(pull,resist)"),
    ("_CMP_GE_OQ", "_CMP_GT_OQ"),
    ("TIMES(h,v0)", "TIMES(n,v0)"),
    ("twice(TIMES(drag,left))", "twice(TIMES(drag,b))"),
    ("TIMES(m,l)", "TIMES(m,b)"),
    ("GE(critical,gauge)", "GT(critical,gauge)"),
    ("TIMES(TIMES(drag,left),H1)", "TIMES(TIMES(drag,left),H0)"),
    ("EQ(q1,q)", "EQ(q1,qn)"),
    ("EQ(vn,roll)", "EQ(vn,v1)"),
    ("TIMES(area,d)", "TIMES(area,a)"),
    ("TIMES(torque,b)", "TIMES(torque,left)"),
    ("scalar(tail, out + i, count - i)", "scalar(tail, out + i, count - i - 1)"),
)


def kill(mode, work, unit, old, new):
    source = "packed" if unit in ("avx2", "avx512") else unit
    text = Path(source + ".c").read_text(encoding="utf-8")
    if text.count(old) != 1 or old == new:
        raise ValueError(f"mutation needs exactly one site in {source}.c: {old!r}")
    (work / "changed.c").write_text(text.replace(old, new), encoding="utf-8")
    subprocess.run(["make", "-s", "--no-print-directory", "mutant",
                    f"MODE={mode}", f"WORK={work}", f"UNIT={unit}"], check=True)
    name = {"scalar": "scalar", "avx2": "AVX2", "avx512": "AVX-512F"}[unit]
    expect(work / "runner", TABLE, 1, name + " mismatch")


def main(mode):
    if mode not in ("opt", "san"):
        raise ValueError("expected opt or san")
    with tempfile.TemporaryDirectory(dir=BUILD) as directory:
        work = Path(directory)
        fixtures(BUILD / mode / "runner", work)
        for unit, changes in (("scalar", SCALAR), ("avx2", PACKED), ("avx512", PACKED)):
            for old, new in changes:
                kill(mode, work, unit, old, new)
            print(f"{mode} {unit} mutations killed {len(changes)}/{len(changes)}")


if __name__ == "__main__":
    main(sys.argv[1])
