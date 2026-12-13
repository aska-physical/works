"""Recompile one defect at a time and require a numerical discrepancy."""

from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory


SCALAR = (
    ("vessel", "b * b - a * a", "a * a - b * b"),
    ("vessel", "pi * a * a - po * b * b", "pi * a * a + po * b * b"),
    ("vessel", "axial + outer", "axial + inner"),
    ("vessel", "(inner < 0 ? -inner : inner)", "inner"),
    ("vessel", "3 * inner * inner", "2 * inner * inner"),
    ("column", "98696 * m", "98697 * m"),
    ("column", "10 * input[C_YIELD", "9 * input[C_YIELD"),
    ("column", "hi <= limit", "lo <= limit"),
)
VECTOR = (
    ("vessel", "sub(b2, a2)", "sub(a2, b2)"),
    ("vessel", "sub(axial, inner)", "add(axial, inner)"),
    ("vessel", "absolute(inner)", "inner"),
    ("vessel", "sub(limit, tresca)", "sub(tresca, limit)"),
    ("vessel", "splat(3)", "splat(2)"),
    ("column", "splat(98697)", "splat(98696)"),
    ("column", "splat(10)", "splat(9)"),
    ("column", "ge(lo, limit)", "ge(hi, limit)"),
)
PATHS = (
    ("scalar", "scalar", [], SCALAR),
    ("avx2", "AVX2", ["-mavx2"], VECTOR),
    ("avx512f", "AVX-512F", ["-mavx512f"], VECTOR),
)


def check_domains(table):
    header, first, rest = table.split(b"\n", 2)
    # Zero-based input fields. Change just one while retaining a full table.
    invalid = (
        (0, 0), (0, 16), (1, 17), (2, 0), (2, 33), (3, -1), (3, 33),
        (4, 0), (4, 129), (14, 0), (14, 20001), (15, 0), (15, 161),
        (16, 8), (17, 0), (17, 21), (17, 1 << 64),
    )
    for field, value in invalid:
        cells = first.split()
        cells[field] = str(value).encode("ascii")
        data = b"\n".join((header, b" ".join(cells), rest))
        result = run(["build/engine", "check"], input=data, capture_output=True)
        if result.returncode != 1 or b"Bad design 0" not in result.stderr:
            raise SystemExit(f"invalid field {field} = {value} escaped validation")
    print(f"native input checks rejected all {len(invalid)} invalid designs")


def test_mutants(compiler, folder, table):
    changed = folder / "mutant.c"
    executable = folder / "mutant"
    killed = 0
    for stem, label, flags, mutations in PATHS:
        source = Path("native", "scalar.c" if stem == "scalar" else "vector.c")
        original = source.read_text(encoding="utf-8")
        others = [f"build/{key}.o" for key, *_ in PATHS if key != stem]
        for model, before, after in mutations:
            if original.count(before) != 1:
                raise SystemExit(f"expected one occurrence of {before!r} in {source}")
            changed.write_text(original.replace(before, after), encoding="utf-8")
            run([*compiler, *flags, "-Inative", changed, "build/check.o",
                 *others, "-o", executable], check=True)
            result = run([executable, "check"], input=table, capture_output=True)
            diagnostic = f"{label} {model} mismatch at design ".encode("ascii")
            if result.returncode != 2 or not result.stderr.startswith(diagnostic):
                raise SystemExit(f"{label} {before!r} -> {after!r} failed to produce "
                                 f"the expected mismatch (status {result.returncode}, "
                                 f"stderr {result.stderr!r})")
            killed += 1
    total = sum(len(mutations) for *_, mutations in PATHS)
    print(f"native mutations killed {killed}/{total} (100%)")


if __name__ == "__main__":
    cases = Path("build/cases.txt").read_bytes()
    check_domains(cases)
    with TemporaryDirectory(dir="build") as temporary:
        test_mutants(sys.argv[1:], Path(temporary), cases)
