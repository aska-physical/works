"""Reject bad records and require a named disagreement from each compiled edit."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory


# Each tuple changes exactly one expression in just one implementation.
SCALAR = (
    ("numerator", "power(s->col[A2]", "power(s->col[A1]"),
    ("denominator", "power(s->col[A1]", "power(s->col[A2]"),
    ("crossover", "6 * s->col[SURFACE_K]", "5 * s->col[SURFACE_K]"),
    ("mass", "s->col[DENSITY]", "s->col[GREEN_DENSITY]"),
    ("balance", "2 * s->col[GAMMA]", "1 * s->col[GAMMA]"),
    ("pair", "a * power(a, 4)", "power(a, 4)"),
)
SIMD = (
    ("numerator", "power(load(&s->col[A2]", "power(load(&s->col[A1]"),
    ("denominator", "power(load(&s->col[A1]", "power(load(&s->col[A2]"),
    ("crossover", "broadcast(6), surface", "broadcast(5), surface"),
    ("mass", "s->col[DENSITY]", "s->col[GREEN_DENSITY]"),
    ("balance", "broadcast(2), capillary", "broadcast(1), capillary"),
    ("pair", "greater(d, broadcast(4))", "greater(d, broadcast(5))"),
)
ENGINES = (
    ("scalar", "scalar.c", "-fno-tree-vectorize", SCALAR),
    ("AVX2", "simd.c", "-mavx2", SIMD),
    ("AVX-512F", "simd.c", "-mavx512f", SIMD),
)


def input_checks(executable, data, path):
    line = data.read_bytes().split(b"\n", 1)[0]
    fields = line.split(b" ")
    cases = [
        (line + b" 0\n", 1), (line + b"\x00\n", 1), (line, 1),
        (b"2147483648 " + line + b"\n", 1), (b"0" * 500 + line + b"\n", 1),
        (b"- " + line + b"\n", 1), (b"1 2\n", 1),
        ((line + b"\n") * 65537, 65537),
    ]
    for index, value in (
        (0, b"0"), (0, fields[1]), (1, b"216"), (2, b"5"), (3, b"10001"),
        (5, fields[6]), (7, b"1001"), (9, b"129"), (11, b"-1"),
        (12, b"129"), (13, b"1001"), (14, b"60001"),
        (15, b"4"), (15, b"8"), (15, fields[16]), (16, b"1"),
        (17, b"8193"), (18, b"8193"), (19, fields[20]), (20, b"13"),
        (21, b"2147483648"), (22, b"0"), (23, b"2"), (24, b"-2"),
        (25, b"9999999999999"), (26, b"-2"),
    ):
        edited = fields.copy()
        edited[index] = value
        cases.append((b" ".join(edited) + b"\n", 1))
    for payload, row in cases:
        path.write_bytes(payload)
        result = run([executable, "verify", path], capture_output=True, text=True)
        if result.returncode != 1 or result.stderr != f"invalid schedule on row {row}\n":
            raise RuntimeError(f"unexpected parser result for {payload[:100]!r}: {result.stderr}")

    # Exclude only the ties for the most widely separated exponents.
    rows = data.read_bytes().splitlines(keepends=True)
    path.write_bytes(b"".join(row for row in rows if
                              row.split()[15:17] != [b"7", b"2"] or not row.endswith(b" 0\n")))
    result = run([executable, "verify", path], capture_output=True, text=True)
    if result.returncode != 1 or result.stderr != "insufficient schedule coverage\n":
        raise RuntimeError("missing pair ties escaped the coverage check")
    print(f"native input guards: {len(cases) + 1} invalid files rejected")


def test_mutant(job):
    compiler, build, data, folder, engine, source, flag, mutation = job
    quantity, old, new = mutation
    text = Path(source).read_text(encoding="ascii")
    if text.count(old) != 1:
        raise RuntimeError(f"ambiguous edit for {engine} {quantity}")
    stem = engine.lower().replace("-", "")
    executable = folder / f"{stem}-{quantity}"
    edited = executable.with_suffix(".c")
    edited.write_text(text.replace(old, new), encoding="ascii")
    objects = [build / name for name in ("check.o", "scalar.o", "avx2.o", "avx512f.o")
               if name != f"{stem}.o"]
    run([*compiler, "-I.", flag, edited, *objects, "-o", executable], check=True)
    result = run([executable, "verify", data], capture_output=True, text=True)
    prefix = f"{engine}: wrong {quantity} on row "
    if result.returncode != 3 or not result.stderr.startswith(prefix):
        raise RuntimeError(f"{engine} {quantity} mutation escaped or failed unexpectedly: {result.stderr}")
    return 1


def main():
    build, data = map(Path, sys.argv[1:3])
    compiler = sys.argv[3:]
    with TemporaryDirectory(dir=build) as tmp:
        folder = Path(tmp)
        input_checks(build / "check", data, folder / "invalid.txt")
        jobs = [(compiler, build, data, folder, engine, source, flag, edit)
                for engine, source, flag, edits in ENGINES for edit in edits]
        with ThreadPoolExecutor(max_workers=3) as pool:
            killed = sum(pool.map(test_mutant, jobs))
    print(f"native mutations: {killed}/{len(jobs)} killed ({100 * killed // len(jobs)}%)")


if __name__ == "__main__":
    main()
