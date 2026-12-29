"""Test the mathematical checks without consulting hashes or regenerating a baseline."""

from copy import deepcopy
from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import examples
import verify


# Change a single expression, keeping the result executable and the data readable.
EDITS = (
    ("evans", "a * x, c / y", "a / x, c / y"),
    ("evans", "a * x, c / y", "a * x, c * y"),
    ("evans", "Q(10)**int(exponent)", "Q(10)**(-int(exponent))"),
    ("evans", "1602176634", "1602176633"),
    ("evans", "amps * molar / (n * FARADAY)", "amps * molar * n / FARADAY"),
    ("galvanic", "loss / (rho * surface)", "loss * surface / rho"),
    ("galvanic", "amps = flux * cathode", "amps = flux * anode"),
    ("galvanic", "amps / anode", "amps / cathode"),
    ("passivation", "e >= pit", "e > pit"),
    ("passivation", "if e > pp", "if e >= pp"),
    ("passivation", "e >= trans", "e > trans"),
    ("protection", "effective * u", "effective / u"),
    ("protection", "amps * time / usable", "amps * time / effective"),
    ("protection", "kg * usable / amps", "kg * usable * amps"),
    ("protection", "if e < threshold", "if e <= threshold"),
    ("stern", "current * (1/a + 1/c)", "current * (1/a - 1/c)"),
    ("stern", "a*c / (a + c)", "2*a*c / (a + c)"),
    ("stern", "resistance = b / current", "resistance = b * current"),
    ("stern", "str(2*b)", "str(b)"),
    ("stern", "str(b / high)", "str(b / low)"),
    ("binary32", "slope = I_CORR * (A + C)", "slope = I_CORR * (A - C)"),
    ("binary32", "forward - backward", "forward + backward"),
    ("binary32", "2 * remainder > scaled.denominator", "remainder > scaled.denominator"),
    ("binary32", "if current else INF", "if current else 0"),
)


def source_mutant(folder, index, name, before, after):
    module = name if name in ("stern", "binary32") else "corrosion"
    original = (ROOT / (module + ".py")).read_text(encoding="utf-8")
    if original.count(before) != 1:
        raise RuntimeError(f"expected one occurrence of {before!r}")
    path = folder / f"variant_{index}.py"
    path.write_text(original.replace(before, after), encoding="utf-8")
    spec = spec_from_file_location(path.stem, path)
    variant = module_from_spec(spec)
    spec.loader.exec_module(variant)
    if module == "corrosion":
        with patch.object(examples, "law", variant):
            return getattr(examples, name)()
    return variant.generate()


def leaves(node, prefix=()):
    if isinstance(node, (list, dict)):
        for key in node if isinstance(node, dict) else range(len(node)):
            yield from leaves(node[key], prefix + (key,))
    else:
        yield prefix


def change(value):
    if type(value) is int:
        return value + 1
    if value.startswith("0x"):
        return f"0x{int(value, 16) ^ 1:08x}"
    try:
        return str(Q(value) + 1)
    except ValueError:
        return value + "!"


def reject(name, original, mutant, description):
    if original == mutant:
        raise RuntimeError(f"mutation did not change evidence in {name} at {description}")
    try:
        verify.validate(name, mutant)
    except ValueError:
        return
    raise RuntimeError(f"surviving mutation in {name} at {description}")


def main():
    records = verify.read_all()
    with TemporaryDirectory() as work:
        for index, (name, before, after) in enumerate(EDITS):
            mutant = source_mutant(Path(work), index, name, before, after)
            reject(name, records[name], mutant, before)
    count = 0
    for name, original in records.items():
        for path in leaves(original):
            mutant = deepcopy(original)
            node = mutant
            for key in path[:-1]:
                node = node[key]
            node[path[-1]] = change(node[path[-1]])
            reject(name, original, mutant, path)
            count += 1
    total = len(EDITS) + count
    print(f"Python mutations killed {total}/{total} (100%) "
          f"including {len(EDITS)} source edits and {count} field changes")


if __name__ == "__main__":
    main()
