"""Exercise the semantic checks without consulting the file digests."""

from fractions import Fraction as Q
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

import binary32
import cycles
import generate
import maps
import proofs
import verify


def rejected(function, *args, error=ValueError):
    try:
        function(*args)
    except error:
        return
    raise RuntimeError(f"surviving mutation or invalid input in {function.__name__}")


def domain_tests():
    for i in range(5):
        for value in ((0, 1) if i < 2 else (0, 2)):
            args = [2, 4, 1, 1, 1]
            args[i] = value
            rejected(cycles.brayton, *args)
    for i in range(4):
        args = [Q(1, 1000), 12000, 1, 1000]
        args[i] = 0
        rejected(cycles.rankine, *args)
    rejected(cycles.rankine, 1, 100, 2, 200)
    for value in (True, "2", None, (2,)):
        rejected(cycles.brayton, value, 4, error=TypeError)

    with TemporaryDirectory() as directory, patch.object(verify, "ROOT", Path(directory)):
        data = Path(directory) / "data"
        data.mkdir()
        for text in ('{"a":{"t":1,"t":2}}', '1.25', 'Infinity', '-Infinity', 'NaN'):
            (data / "certificates.json").write_text(text, encoding="ascii")
            rejected(verify.read_report)


def leaves(node):
    for key, value in node.items() if isinstance(node, dict) else enumerate(node):
        if isinstance(value, (dict, list)):
            yield from leaves(value)
        else:
            yield node, key, value


def field_tests():
    report = verify.read_report()
    verify.check_report(report)
    count = 0
    for parent, key, original in leaves(report):
        if original is None:
            change = "0"
        elif type(original) is int:
            change = original + 1
        elif original.startswith("0x"):
            change = f"0x{int(original, 16) ^ 1:08x}"
        else:
            try:
                change = str(Q(original) + 1)
            except ValueError:
                change = original + "?"
        parent[key] = change
        rejected(verify.check_report, report)
        parent[key] = original
        count += 1
    verify.check_report(report)
    return count


def trace_tests():
    example = binary32.witness()
    binary32.verify_witness(example)
    count = 0
    for row in example["trace"].values():
        original = row["bits"]
        for bit in range(32):
            row["bits"] = f"0x{int(original, 16) ^ (1 << bit):08x}"
            rejected(binary32.verify_witness, example)
            count += 1
        row["bits"] = original
    # Preserve word/value agreement but choose the odd mantissa at a tie.
    example["trace"]["drop"].update(bits="0x3f156ff9", after="9793529/16777216")
    rejected(binary32.verify_witness, example)
    return count


# Each replacement must compile. A crash or a missing source site never
# counts as detection. Arithmetic faults must reach a semantic checker.
CYCLE_MUTATIONS = (
    ("(t - 1) / c", "(t - 1) * c"),
    ("d * h *", "h *"),
    ("1 - 1 / t", "1 - 1 / h"),
    ("turbine - compressor", "compressor - turbine"),
    ("1 + compressor", "t"),
    ("h - turbine", "h / t"),
    ("h - t2", "h - t"),
    ("e * (t4 - t2)", "e * (t2 - t4)"),
    ("heat - recovered", "heat + recovered"),
    ("ceiling = c * d * h", "ceiling = h"),
    ("return root if root * root == value else None", "return root"),
    ("bwr=compressor / turbine", "bwr=turbine / compressor"),
    ("carnot=1 - 1 / h", "carnot=1 - 1 / t"),
    ("net / heat if", "net / h if"),
    ("net / fired if", "net / h if"),
    ("heat > 0 and net > 0", "heat > 0 and net >= 0"),
    ("volume * pressure / pump", "volume * pressure * pump"),
    ("rankine_bwr=demand / work", "rankine_bwr=work / demand"),
)

MAP_MUTATIONS = (
    ("a * b * y", "a * s * y"),
    ("x * s * s", "x * s"),
    ("turbine - compressor", "compressor - turbine"),
    ("unit = a * compressor", "unit = s * compressor"),
    ("a * (y - s)", "s * (y - s)"),
    ("heat - turbine", "heat + turbine"),
    ("(work > 0)", "(work >= 0)"),
    ("(gap < 0)", "(gap <= 0)"),
)

PROOF_MUTATIONS = (
    ("t*h - A*C*u", "t*h - A*u"),
    ("(t - r)*(t - r)", "(t - r)*(t + r)"),
    ("R = E*Q - gap", "R = E*Q + gap"),
    ("volume*high - volume*low", "volume*high + volume*low"),
)


def mutant(module, old, new):
    source = Path(module.__file__).read_text(encoding="utf-8")
    if source.count(old) != 1:
        raise RuntimeError(f"ambiguous mutation site {old}")
    with TemporaryDirectory() as directory:
        path = Path(directory) / "mutant.py"
        path.write_text(source.replace(old, new), encoding="utf-8")
        spec = spec_from_file_location("mutant", path)
        changed = module_from_spec(spec)
        spec.loader.exec_module(changed)
        return changed


def source_tests():
    verify.check_report(generate.certificates())
    for site in CYCLE_MUTATIONS:
        changed = mutant(cycles, *site)
        with patch.multiple(generate, brayton=changed.brayton, rankine=changed.rankine):
            report = generate.certificates()
        rejected(verify.check_report, report)

    # Mixed efficiencies, exact stall, exact thermal crossover, reverse flow.
    points = [(120, 324, 56, 60), (256, 400, 56, 56), (256, 256, 64, 64),
              (128, 256, 64, 64), (192, 256, 64, 64)]
    for point in points:
        verify.check_point(point, maps.scaled(*point))
    for site in MAP_MUTATIONS:
        changed = mutant(maps, *site)
        outputs = [changed.scaled(*point) for point in points]
        for point, words in zip(points, outputs):
            try:
                verify.check_point(point, words)
            except ValueError:
                break
        else:
            raise RuntimeError(f"surviving map mutation {site}")

    for site in PROOF_MUTATIONS:
        rejected(mutant(proofs, *site).prove)
    return len(CYCLE_MUTATIONS) + len(MAP_MUTATIONS) + len(PROOF_MUTATIONS)


if __name__ == "__main__":
    domain_tests()
    fields, bits, sources = field_tests(), trace_tests(), source_tests()
    print(f"Python mutations killed {sources}/{sources} (100%), certificate fields "
          f"{fields}/{fields}, binary32 bit flips {bits}/{bits}, odd tie rejected")
