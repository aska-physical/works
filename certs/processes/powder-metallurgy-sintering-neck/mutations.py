"""Exercise independent verification against altered formulae and published fields."""

from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
import runpy
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import generate
import verify


# Each executable edit must still produce well-formed output. A broken import,
# syntax error or failed calculation aborts the suite without scoring a kill.
MODEL_EDITS = [
    ("growth", "a**p * y**n / k", "a**n * y**p / k"),
    ("growth", "time_ratio=(a2/a1)**p", "time_ratio=(a2/a1)**n"),
    ("growth", "acceleration=t1/t2", "acceleration=t2/t1"),
    ("growth", '"surface": (7, 4)', '"surface": (8, 4)'),
    ("growth", '"lattice": (5, 3)', '"lattice": (5, 4)'),
    ("dominance", "Q(y) / (n * t)", "Q(y) / t"),
    ("dominance", "kh * nl * a**pl", "kh * nh * a**pl"),
    ("dominance", "nh - nl, kh", "nh + nl, kh"),
    ("transport", "pitch = 2*a", "pitch = 2*a - x"),
    ("transport", "outside = solid - deposited", "outside = solid"),
    ("transport", "x**4 / (2*a)", "x**4 / a"),
    ("transport", "area=x**2", "area=x"),
    ("transport", "1/b - 1/x", "1/b + 1/x"),
    ("dimensions", "green * scale", "green / scale"),
    ("dimensions", "shrinkage=1-scale", "shrinkage=1-scale**3"),
    ("dimensions", "target+tol", "target-tol"),
    ("dimensions", "abs(length-target) <= tol", "abs(length-target) < tol"),
    ("warp", "midspan_sag=-bottom[2]", "midspan_sag=-bottom[1]"),
    ("warp", "s**3 for s", "volume for s"),
    ("pores", "p0 * r0**3 / (2*gamma)", "p0 * r0**3 / (8*gamma)"),
    ("pores", "2*gamma/r - p0", "2*gamma/r + p0"),
    ("pores", "p0*(r0/r)**3", "p0*(r0/r)**2"),
    ("pores", "(1-rho0)*(eq/r0)**3", "(1-rho0)*(eq/r0)**2"),
    ("pores", "ceiling=max(rho0, density)", "ceiling=density"),
]
ROUNDING_EDITS = [
    ("binary32", "units = round(", "units = int("),
    ("binary32", "cube * fourth", "cube * cube"),
    ("binary32", 'step("p0_lower", LOWER)', 'step("p0_lower", P0)'),
]


def killed(check, record, name):
    try:
        check(record)
    except ValueError:
        return 1
    raise RuntimeError(f"surviving mutation in {name}")


def source_tests():
    total = 0
    with TemporaryDirectory() as folder:
        for module, edits in (("model", MODEL_EDITS), ("binary32", ROUNDING_EDITS)):
            source = Path(getattr(generate, module).__file__).read_text(encoding="utf-8")
            path = Path(folder) / "variant.py"
            for table, old, new in edits:
                if source.count(old) != 1:
                    raise RuntimeError(f"ambiguous edit {old}")
                path.write_text(source.replace(old, new), encoding="utf-8")
                variant = SimpleNamespace(**runpy.run_path(str(path)))
                with patch.object(generate, module, variant):
                    data = generate.render(generate.examples())[f"certificates/{table}.json"]
                total += killed(verify.CHECKS[table], verify.parse(data), old)
    return total


def changes(value, path=()):
    if type(value) is dict:
        for key, item in value.items():
            yield from changes(item, path + (key,))
    elif type(value) is list:
        for index, item in enumerate(value):
            yield from changes(item, path + (index,))
    elif type(value) is bool:
        yield path, not value
    elif type(value) is int:
        yield path, value + 1
    elif value.startswith("0x"):
        yield path, f"0x{int(value, 16) ^ 1:08x}"
    elif value in verify.EXPONENTS:
        yield path, "surface" if value != "surface" else "boundary"
    elif len(value) == 64 and "/" not in value:
        yield path, f"{int(value, 16) ^ 1:064x}"
    else:
        v = Q(value)
        yield path, str(v + Q(1, v.denominator))


def field_tests():
    total = 0
    payload, _ = verify.schedules.corpus()
    checks = dict(verify.CHECKS, schedules=lambda row: verify.check_corpus(payload, row))
    for table, check in checks.items():
        data = verify.parse((ROOT / "certificates" / f"{table}.json").read_bytes())
        check(data)
        for path, value in changes(data):
            record = deepcopy(data)
            parent = record
            for key in path[:-1]:
                parent = parent[key]
            parent[path[-1]] = value
            total += killed(check, record, (table, path))
    return total


if __name__ == "__main__":
    fields = field_tests()
    sources = source_tests()
    n = sources + fields
    print(f"Python mutations: {n}/{n} killed (100%), {sources} formulae and {fields} fields")
