"""Exercise the loader bounds, then compile one source mutation at a time."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

POINTS = Path("data/points.tsv")
BOUNDS = (
    (1, 1000), (1, 1000), (0, 2000), (1, 1000000), (1, 1000000),
    (0, 1000000), (0, 1000), (1, 2000), (0, 1000000), (0, 30000),
    (0, 30000), (0, 1000), (0, 500000), (1, 2000), (0, 2000000000),
)

SCALAR = (
    ("p * p - q * q", "q * q - p * p"),
    ("= p * q;", "= p + q;"),
    ("balance >= 0", "balance > 0"),
    ("- in->x[ETA][i]", "+ in->x[ETA][i]"),
    ("margin > 0", "margin >= 0"),
    ("2 * in->x[RATE][i]", "in->x[RATE][i]"),
    ("amps * amps *", "amps *"),
    ("thermal >= 0", "thermal > 0"),
)
PACKED = (
    ("sub(mul(p, p), mul(q, q))", "sub(mul(q, q), mul(p, p))"),
    ("gt(margin, 0)", "gt(margin, -1)"),
    ("eq(growth, 0)", "gt(growth, -1)"),
    ("gt(thermal, -1)", "gt(thermal, 0)"),
)
ENGINES = {
    "scalar": ("scalar", "scalar.c", [], SCALAR),
    "avx2": ("AVX2", "packed.c", ["-mavx2"], PACKED),
    "avx512": ("AVX-512F", "packed.c", ["-mavx512f"], PACKED),
}


def test_bounds():
    with POINTS.open(encoding="ascii") as stream:
        first = next(stream).split()
        rest = "".join(next(stream) for _ in range(31))
    count = 0
    with TemporaryDirectory(dir="build") as folder:
        path = Path(folder) / "outside.tsv"
        for col, (low, high) in enumerate(BOUNDS):
            for value in (low - 1, high + 1):
                row = first.copy()
                row[col] = str(value)
                path.write_text("\t".join(row) + "\n" + rest, encoding="ascii")
                for program in ("build/check", "build/check-san"):
                    run = subprocess.run([program, path], text=True, capture_output=True,
                                         check=False)
                    if run.returncode != 1 or run.stderr != "Invalid or out-of-range row 1\n":
                        raise RuntimeError(f"{program} failed bound test on input {col + 1}"
                                           f" = {value}\n{run.stdout}{run.stderr}")
                count += 1
    print(f"Out-of-range inputs rejected {count}/{2 * len(BOUNDS)} in both builds")


def test_mutations(compiler):
    count = 0
    for engine, (label, source, options, edits) in ENGINES.items():
        original = (Path("native") / source).read_text(encoding="ascii")
        other = [f"build/{name}.o" for name in ENGINES if name != engine]
        for before, after in edits:
            if original.count(before) != 1:
                raise ValueError(f"expected one occurrence of {before!r}")
            mutant = original.replace(before, after)
            subprocess.run([*compiler, *options, "-Inative", "-x", "c", "-", "-x", "none",
                            "build/check.o", *other, "-o", "build/mutant"],
                           input=mutant, text=True, check=True)
            run = subprocess.run(["./build/mutant", POINTS],
                                 text=True, capture_output=True, check=False)
            if run.returncode != 2 or not run.stderr.startswith(f"Mismatch {label} row "):
                raise RuntimeError(f"undetected {label} edit {before!r} to {after!r}\n"
                                   f"{run.stdout}{run.stderr}")
            count += 1
    total = sum(len(engine[-1]) for engine in ENGINES.values())
    print(f"Native mutations killed {count}/{total} (100%)")


if __name__ == "__main__":
    test_bounds()
    test_mutations(sys.argv[1:])
