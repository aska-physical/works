"""Test malformed tables and compile one native source change at a time."""

from pathlib import Path
import shlex
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory

TABLE = Path("build/table.bin")
ROWS, INPUTS, OUTPUTS = 131071, 9, 21
WORD = struct.Struct("<I")

# Each mutation identifies the first output field it must corrupt.
SCALAR = (
    ("10049 * d > 16568", "10049 * d >= 16568", 16),
    ("10792 * d <= 17793", "10792 * d < 17793", 16),
    ("next * next <= x", "next * next < x", 8),
    ("+ friction + shear", "+ friction - shear", 7),
    ("free_exit + b * f", "free_exit + b * d", 11),
    ("flow - pulled", "pulled - flow", 12),
    ("indirect + 4 * c * l", "indirect + 2 * c * l", 14),
    ("<= 4 * friction", "< 4 * friction", 16),
    ("(768 - b) * (mid - f)", "(768 + b) * (mid - f)", 18),
    ("base < rise ?", "base <= rise ?", 19),
    ("i < n; ++i", "i + 1 < n; ++i", None),
)
VECTOR = (
    ("broken = lt(", "broken = le(", 16),
    ("safe = le(", "safe = lt(", 16),
    ("le(mul(trial, trial)", "lt(mul(trial, trial)", 8),
    ("stress = add(", "stress = sub(", 7),
    ("relief = mul(b, f)", "relief = mul(b, d)", 10),
    ("sub(flow, pulled)", "sub(pulled, flow)", 12),
    ("gradient = mul(splat(4)", "gradient = mul(splat(2)", 14),
    ("le(mul(margin, margin)", "lt(mul(margin, margin)", 16),
    ("sub(mid, f)", "sub(d, mid)", 17),
    ("pick(lt(x, rise)", "pick(le(x, rise)", 19),
    ("if (n != i)", "if (i && n != i)", 0),
)


def reject(program, table, code, prefix, detail=""):
    result = subprocess.run([program, table], capture_output=True, text=True, timeout=30)
    message = result.stderr
    if (result.returncode != code or result.stdout or message.count("\n") != 1
            or not message.startswith(prefix) or detail not in message):
        raise RuntimeError(f"expected {code} {prefix}{detail}, got {result}")


def fixtures(check, path):
    original = TABLE.read_bytes()
    if len(original) != WORD.size * ROWS * (INPUTS + OUTPUTS):
        raise ValueError("unexpected clean batch size")
    for malformed in (b"", original[:-1], original + b"\0"):
        path.write_bytes(malformed)
        reject(check, path, 2, "invalid batch size")
    path.write_bytes(original)

    # Exercise both unsigned extremes, exact cut-offs and the diameter ordering.
    d = WORD.unpack_from(original)[0]
    f = WORD.unpack_from(original, ROWS * WORD.size)[0]
    bad = ((0, f, 32768), (0, d, d + 1), (0, 513), (0, 65), (0, 193),
           (256,), (0, 1025), (129,), (32768,))
    cases = [(j, 0, value) for j, values in enumerate(bad) for value in values]
    cases.extend((j, j + 1, 0xffffffff) for j in range(INPUTS))
    cases.append((2, ROWS - 1, 0))

    with path.open("r+b", buffering=0) as stream:
        def change(column, row, value, *expected):
            offset = (column * ROWS + row) * WORD.size
            stream.seek(offset)
            stream.write(WORD.pack(value))
            reject(check, path, *expected)
            stream.seek(offset)
            stream.write(original[offset:offset + WORD.size])

        for column, row, value in cases:
            change(column, row, value, 2, f"invalid input row={row}\n")
        for j in range(OUTPUTS):
            column = INPUTS + j
            offset = ((column + 1) * ROWS - 1) * WORD.size
            word = WORD.unpack_from(original, offset)[0]
            change(column, ROWS - 1, word ^ (1 << j), 1,
                   f"mismatch scalar n=1 field={j} row=0 ")
    return 3 + len(cases) + OUTPUTS


def mutations(build, tmp, compiler, engines):
    count = 0
    for unit, engine, flags in engines:
        source = Path("native", "scalar.c" if unit == "scalar" else "vector.c")
        text = source.read_text(encoding="utf-8")
        objects = [build / "main.o"] + [build / (name + ".o") for name, _, _ in engines
                                        if name != unit]
        edits = SCALAR if unit == "scalar" else VECTOR
        for old, new, field in edits:
            if old == new or text.count(old) != 1:
                raise ValueError(f"ambiguous mutation in {source} at {old!r}")
            program = tmp / f"{unit}-{count}"
            changed = tmp / source.name
            changed.write_text(text.replace(old, new), encoding="utf-8")
            subprocess.run([*compiler, *shlex.split(flags), "-Inative", changed,
                            *objects, "-o", program], check=True, timeout=60)
            if field is None:
                # A missing scalar store leaves the last validity word poisoned.
                reject(program, TABLE, 1, f"mismatch scalar validity row={ROWS - 1}\n")
            else:
                # Suppressing the short fallback must fail on a singleton.
                size = "1 " if field == 0 else ""
                reject(program, TABLE, 1, f"mismatch {engine} n={size}", f" field={field} ")
            count += 1
    return count


def main():
    directory, cc, common, scalar, avx2, avx512 = sys.argv[1:]
    build = Path(directory)
    engines = (("scalar", "scalar", scalar), ("avx2", "AVX2", avx2),
               ("avx512", "AVX-512F", avx512))
    baseline = subprocess.run([build / "check", TABLE], check=True, capture_output=True,
                              text=True, timeout=30)
    if baseline.stderr or "0 differing bits" not in baseline.stdout:
        raise RuntimeError(f"unclean baseline {baseline}")
    with TemporaryDirectory(dir=build) as work:
        tmp = Path(work)
        rejected = fixtures(build / "check", tmp / "bad.bin")
        killed = mutations(build, tmp, shlex.split(cc) + shlex.split(common), engines)
    total = len(SCALAR) + 2 * len(VECTOR)
    print(f"{build.name} rejected {rejected}/{rejected} invalid tables, "
          f"killed {killed}/{total} native mutations")


if __name__ == "__main__":
    main()
