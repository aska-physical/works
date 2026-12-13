"""Mutation tests bypass the manifest and exercise the mathematical checker."""

from fractions import Fraction as Q
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
CHECK = runpy.run_path(str(ROOT / "verify.py"))
DATA = CHECK["DATA"]

# Each generator must run successfully. Only a semantic rejection counts.
EDITS = (
    ("polarisation", "j0 * (u - 1 / u)", "j0 * (u + 1 / u)"),
    ("polarisation", "lower = 4 * s", "lower = 2 * s"),
    ("polarisation", "min(u, 1 / u)**2", "min(u, 1 / u)"),
    ("rectification", "1 / z**a - z**(b - a)", "1 / z**(b - a) - z**a"),
    ("rectification", "rectified=forward + reverse", "rectified=forward - reverse"),
    ("plating", "ceil(1000 * wall) - 1", "int(1000 * wall)"),
    ("plating", "(u - bias) / (ra + rct)", "(u - bias) / ra"),
    ("coupled", "loss = 2 * vt", "loss = vt"),
    ("growth", "2 * k - m**2", "2 * k + m**2"),
    ("growth", "1 - (length - initial)", "1 + (length - initial)"),
    ("balance", "ratio=Q(n, p)", "ratio=Q(p, n)"),
    ("balance", "transfer - n", "n - transfer"),
    ("ohmic", "coulombic * out / incoming", "coulombic * out / v"),
    ("ohmic", "peak = v / (2 * r)", "peak = v / r"),
    ("ohmic", "delta - i**2 * r", "delta - i * r"),
)
DRIFT_EDITS = (
    ("charge += increment", "charge += increment - 1"),
    ("_round_sum(previous + delta)", "_round_sum(previous + delta + (1 << 19))"),
    ("_word(state)", "_word(state) + 1"),
)


def rejected(label, check, *args):
    try:
        check(*args)
    except ValueError:
        return
    raise RuntimeError(f"surviving mutation: {label}")


def source_tests(folder):
    def modified(filename, edit):
        before, after = edit
        source = (ROOT / filename).read_text(encoding="utf-8")
        if source.count(before) != 1:
            raise RuntimeError(f"ambiguous edit: {before}")
        path = folder / filename
        path.write_text(source.replace(before, after), encoding="utf-8")
        return runpy.run_path(str(path))

    (folder / "domain.py").write_bytes((ROOT / "domain.py").read_bytes())
    count = 0
    for name, before, after in EDITS:
        variant = modified("generate.py", (before, after))
        rows = [CHECK["decode"](variant["encode"](variant[name](*case)))
                for case in CHECK["TABLES"][name]()]
        rejected(before, CHECK["verify_table"], name, rows)
        count += 1
    for edit in DRIFT_EDITS:
        witness = modified("drift.py", edit)["generate"]()
        rejected(edit[0], CHECK["verify_drift"], witness)
        count += 1
    return count


def corrupt(row):
    for key, value in row.items():
        replacement = value + 1 if type(value) is int else str(Q(value) + 1)
        yield key, {**row, key: replacement}


def field_tests():
    count = 0
    for name, grid in CHECK["TABLES"].items():
        with (DATA / (name + ".jsonl")).open(encoding="ascii") as stream:
            row = CHECK["decode"](next(stream))
        case = next(iter(grid()))
        CHECK[name](case, row)
        for key, bad in corrupt(row):
            rejected((name, key), CHECK[name], case, bad)
            count += 1
    examples = CHECK["decode"]((DATA / "counterexamples.json").read_text(encoding="ascii"))
    CHECK["counterexamples"](examples)
    for name, row in examples.items():
        for key, bad in corrupt(row):
            rejected((name, key), CHECK["counterexamples"], {**examples, name: bad})
            count += 1
    with (DATA / "points.tsv").open(encoding="ascii") as stream:
        point = list(map(int, next(stream).split()))
    CHECK["check_point"](point)
    for col in range(15, 22):
        changed = point.copy()
        changed[col] ^= 1
        rejected(col, CHECK["check_point"], changed)
        count += 1
    return count


if __name__ == "__main__":
    with TemporaryDirectory() as temp:
        killed = source_tests(Path(temp))
    total = len(EDITS) + len(DRIFT_EDITS)
    if killed != total or total == 0:
        raise RuntimeError("incomplete mutation campaign")
    print(f"Python source mutations killed {killed}/{total} (100%)")
    fields = field_tests()
    if fields != 117:
        raise RuntimeError("incomplete field coverage")
    print(f"Certificate field corruptions rejected {fields}/117 (100%)")
