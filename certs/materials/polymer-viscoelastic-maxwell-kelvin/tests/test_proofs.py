"""Reject bad inputs, single-field changes and independently generated faulty tables."""

from fractions import Fraction as Q
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import laws
import verify


def must_reject(error, label, function, *args):
    try:
        function(*args)
    except error:
        return
    raise RuntimeError(f"unexpected acceptance of {label}")


def domain_tests():
    # This non-integral JSON number is used solely to test the input boundary.
    inexact = json.loads("0.5")
    cases = (
        (TypeError, laws.maxwell, True, 1, 1),
        (TypeError, laws.maxwell, 1, "1", 0),
        (TypeError, laws.maxwell, 1, 1, inexact),
        (TypeError, laws.work_over_pi, inexact, 1),
        (ValueError, laws.maxwell, 0, 1, 1),
        (ValueError, laws.maxwell, 1, 0, 1),
        (ValueError, laws.maxwell, 1, 1, -1),
        (ValueError, laws.kelvin_voigt, 1, -1, 1),
        (ValueError, laws.zener, 0, 1, 1, 0),
        (ValueError, laws.tangent_peak, 1, 1, 1),  # non-square denominator
        (ValueError, laws.tangent_peak, 2, 7, 1),  # non-square numerator
        (ValueError, laws.prony, 0, [(-1, 1)], 1),
        (ValueError, laws.prony, 0, [(True, 1)], 1),
        (ValueError, laws.prony, 0, [(1, -1)], 1),
        (ValueError, laws.compliance, 0, 0),
        (ValueError, laws.work_over_pi, 1, -1),
        (ValueError, verify.number, True),
        (ValueError, verify.number, "2/4"),
        (ValueError, verify.number, "1.0"),
    )
    for error, function, *args in cases:
        must_reject(error, f"{function.__name__}{args}", function, *args)

    # Exercise the real file reader, including duplicate keys in a nested object.
    invalid = ('{"row":{"g":"1","g":"1"}}', '1', '1.25', 'NaN', 'Infinity', '-Infinity')
    with TemporaryDirectory() as tmp, patch.object(verify, "ROOT", Path(tmp)):
        folder = Path(tmp) / "certificates"
        folder.mkdir()
        for text in invalid:
            (folder / "test.json").write_text(text, encoding="utf-8")
            must_reject(ValueError, text, verify.read_tables)
    return len(cases) + len(invalid)


def leaves(node, path=()):
    for key, value in node.items() if isinstance(node, dict) else enumerate(node):
        if isinstance(value, (list, dict)):
            yield from leaves(value, (*path, key))
        else:
            yield node, key, (*path, key)


def field_tests(tables):
    count = 0
    for parent, key, path in leaves(tables):
        original = parent[key]
        parent[key] = str(Q(original) + 1)
        try:
            must_reject(ValueError, path, verify.verify, tables)
        finally:
            parent[key] = original
        count += 1
    verify.verify(tables)
    return count


# Each change must produce a complete, readable set of certificates.
MUTATIONS = (
    ("laws.py", "d = 1 + x**2", "d = 2 + x**2"),
    ("laws.py", "g * x**2 / d", "g * x / d"),
    ("laws.py", "g * x / d", "g * x**2 / d"),
    ("laws.py", "_rational(eta, positive=True) *", "_rational(eta, positive=True) +"),
    ("laws.py", "+ storage, loss", "+ 2 * storage, loss"),
    ("laws.py", "r / _rational(tau", "r * _rational(tau"),
    ("laws.py", "2 * g0 * r", "2 * g0"),
    ("laws.py", "storage += weight * s", "storage += s"),
    ("laws.py", "loss += weight * l", "loss += abs(weight) * l"),
    ("laws.py", "storage**2 + loss**2", "storage**2 + 2 * loss**2"),
    ("laws.py", "_rational(amplitude)**2", "_rational(amplitude)"),
    ("generate.py", "bound + b, eta", "bound + 2*b, eta"),
    ("generate.py", "tangent=str(l / s)))", "tangent=str(l / (s + 1))))"),
    ("generate.py", "product=str(s * u)", "product=str(s * v)"),
    ("binary32.py", "exponent - 23", "exponent - 24"),
    ("binary32.py", "loss = rnd(loss + viscous)", "loss = loss + viscous"),
    ("binary32.py", "rnd(storage * storage)", "rnd(storage * loss)"),
    ("binary32.py", "rnd(jpp * loss)", "rnd(jpp * storage)"),
)


def source_tests(tables):
    files = ("laws.py", "generate.py", "specimens.py", "binary32.py")
    sources = {name: (ROOT / name).read_text(encoding="utf-8") for name in files}
    for name, before, after in MUTATIONS:
        if sources[name].count(before) != 1:
            raise RuntimeError(f"expected one mutation site for {name} {before!r}")
        with TemporaryDirectory() as tmp:
            for filename, text in sources.items():
                if filename == name:
                    text = text.replace(before, after)
                (Path(tmp) / filename).write_text(text, encoding="utf-8")
            subprocess.run(
                [sys.executable, "-I", "-B", "-W", "error", "generate.py", "--write"],
                cwd=tmp, check=True, stdout=subprocess.DEVNULL,
            )
            with patch.object(verify, "ROOT", Path(tmp)):
                changed = verify.read_tables()
        if changed.keys() != tables.keys() or changed == tables:
            raise RuntimeError(f"incomplete or unchanged output from {name} {before!r}")
        must_reject(ValueError, f"{name} {before!r} -> {after!r}", verify.verify, changed)
    return len(MUTATIONS)


if __name__ == "__main__":
    originals = verify.read_tables()
    verify.verify(originals)
    invalid = domain_tests()
    fields = field_tests(originals)
    sources = source_tests(originals)
    print(f"Rejected {invalid} invalid inputs. Python mutations killed "
          f"{fields}/{fields} certificate fields and {sources}/{sources} source changes (100%)")
