"""Negative file tests and separately compiled native mutants in both builds."""

import os
from pathlib import Path
import shlex
import struct
import subprocess
from tempfile import TemporaryDirectory


BOUNDS = ((1, 64), (1, 16), (1, 16), (1, 63), (1, 16), (1, 255), (1, 512),
          (-15, 16), (1550000000, 1650000000), (-550000000, -530000000),
          (1050000000, 1100000000))
OUTPUTS = 17
SCALAR = (
    ("2 * r + t", "2 * r - t"),
    ("8 * d", "7 * d"),
    ("(d - p) * t", "(d + p) * t"),
    ("= -p * t", "= p * t"),
    ("32 - reduction", "31 - reduction"),
    ("< 32 * t", "<= 32 * t"),
    ("residual * (v + u)", "residual * (v - u)"),
    ("if (b > 0)", "if (b < 0)"),
    ("512 - 16 * b", "512 + 16 * b"),
    ("den > num", "den >= num"),
    ("x + y > limit", "x + y >= limit"),
    ("rounded > (float)limit", "rounded >= (float)limit"),
)
VECTOR = (
    ("add_epi32(r, sum)", "sub_epi32(r, sum)"),
    ("slli_epi32(d, 3)", "slli_epi32(d, 2)"),
    ("sub_epi32(d, p)", "add_epi32(d, p)"),
    ("sub_epi32(zero, pt)", "add_epi32(zero, pt)"),
    ("slli_epi32(t, 5)", "slli_epi32(t, 4)"),
    ("add_epi32(v, u)", "sub_epi32(v, u)"),
    ("slli_epi32(n, 4)", "slli_epi32(n, 3)"),
    ("add_epi32(base, b16)", "sub_epi32(base, b16)"),
    ("mullo_epi32(major, den), num", "mullo_epi32(major, den), den"),
    ("_CMP_GT_OQ", "_CMP_GE_OQ"),
    ("if (i != count)", "if (count - i > 1)"),
)
UNITS = {"scalar": SCALAR, "avx2": VECTOR, "avx512": VECTOR}
LABEL = {"scalar": "scalar", "avx2": "AVX2", "avx512": "AVX-512F"}


def small_table():
    # Keep the complete set of residue classes and both rounding witnesses.
    data = Path("build/batch.bin").read_bytes()
    n = struct.unpack_from("<I", data, 8)[0]
    stride = 4*n
    return struct.pack("<8sI", b"BENDTAB1", 1057) + b"".join(
        data[k:k+4*1057] for k in range(12, len(data), stride))


def edited(blob, offset, value):
    return blob[:offset] + struct.pack("<i", value) + blob[offset+4:]


def invalid(blob):
    yield b""
    yield blob[:11]
    yield b"!" + blob[1:]
    yield edited(blob, 8, 0)
    yield edited(blob, 8, 1048577)
    yield edited(blob, 8, -1)
    yield blob[:-1]
    yield blob[:123]
    yield blob + b"\x00"
    for i, (lo, hi) in enumerate(BOUNDS):
        yield edited(blob, 12 + i*1057*4, lo-1)
        yield edited(blob, 12 + ((i+1)*1057 - 1)*4, hi+1)


def run(program, path, status, error=""):
    result = subprocess.run([program, path], capture_output=True, text=True, timeout=30)
    if (result.returncode != status or not result.stderr.startswith(error)
            or result.stderr.count("\n") != int(status != 0)):
        raise RuntimeError(f"{program}: expected {status} {error}, got "
                           f"{result.returncode} {result.stderr} {result.stdout}")
    if status == 0 and any(f"{name} rows=1057 " not in result.stdout
                           for name in LABEL.values()):
        raise RuntimeError("full verification requires both vector instruction sets")


def negative_tests(build, work, blob):
    program = build / "verify"
    path = work / "fixture.bin"
    count = 0
    for bad in invalid(blob):
        path.write_bytes(bad)
        run(program, path, 2, "invalid:")
        count += 1
    for i in range(OUTPUTS):
        damaged = bytearray(blob)
        damaged[12 + 4*((len(BOUNDS)+i+1)*1057-1)] ^= 1
        path.write_bytes(damaged)
        run(program, path, 1, f"mismatch: scalar column={i} row=1056 ")
    print(f"{build.name} rejected {count}/{count} invalid tables and "
          f"{OUTPUTS}/{OUTPUTS} corrupted output columns", flush=True)


def compiled_mutants(build, work, path):
    compiler = shlex.split(os.environ["CC"])
    strict = shlex.split(os.environ["STRICT"])
    flags = shlex.split(os.environ[build.name.upper()])
    count = 0
    for unit, mutations in UNITS.items():
        source = Path(f"native/{unit}.c").read_text(encoding="utf-8")
        isa = shlex.split(os.environ[unit.upper()]) if unit != "scalar" else []
        others = [build / f"{name}.o" for name in ("driver", *UNITS) if name != unit]
        for old, new in mutations:
            if source.count(old) != 1:
                raise RuntimeError(f"{unit}: ambiguous mutation {old}")
            src, obj, exe = work / "change.c", work / "change.o", work / "verify"
            src.write_text(source.replace(old, new), encoding="utf-8")
            subprocess.run([*compiler, *strict, *flags, *isa, "-Inative",
                            "-c", src, "-o", obj], check=True)
            subprocess.run([*compiler, *flags, *others, obj, "-o", exe], check=True)
            try:
                run(exe, path, 1, f"mismatch: {LABEL[unit]} ")
            except RuntimeError as error:
                raise RuntimeError(f"{unit}: {old} -> {new}") from error
            count += 1
    print(f"{build.name} compiled mutations {count}/{count} killed (100%)", flush=True)


def main():
    blob = small_table()
    with TemporaryDirectory(dir="build") as temp:
        work = Path(temp)
        path = work / "valid.bin"
        path.write_bytes(blob)
        for name in ("opt", "san"):
            build = Path("build") / name
            run(build / "verify", path, 0)
            negative_tests(build, work, blob)
            compiled_mutants(build, work, path)


if __name__ == "__main__":
    main()
