"""Run focused, one-edit source mutants against the unmodified unit tests."""

from collections import Counter
from pathlib import Path
import sys
from types import ModuleType
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
import test_fixed
import test_heat

# Each tuple names a unique source expression and its alternative implementations.
# No generated data, expected values or tests are changed.
RATIONAL = {
    "admissibility": [
        ("rx >= 0 and ry >= 0", "rx > 0 and ry >= 0", "rx >= 0 and ry > 0",
         "rx >= 0", "ry >= 0", "rx + ry >= 0"),
        ("2 * (rx + ry) <= 1", "2 * (rx + ry) < 1", "rx + ry <= 1",
         "2 * max(rx, ry) <= 1", "2 * rx <= 1", "2 * ry <= 1"),
        ("height > 1 or ry == 0", "height >= 1 or ry == 0", "ry == 0"),
        ('height == 1 and boundary == "neumann"', 'boundary == "neumann"', "height == 1"),
        ('rx > 0, "implicit', 'rx >= 0, "implicit', 'rx < 1, "implicit'),
    ],
    "stencil": [
        ("center = 1 - 2 * (rx + ry)", "center = 1 - rx - ry", "center = 1 - 2 * rx",
         "center = 1 - 2 * ry", "center = 1 + 2 * (rx + ry)", "center = 1 - 4 * rx"),
        ('wrap = boundary == "periodic"', 'wrap = boundary == "neumann"',
         "wrap = True", "wrap = False"),
        ("i + width - 1 if wrap else i", "i if wrap else i", "i + width - 1",
         "i + 1 if width > 1 else i"),
        ("i - width + 1 if wrap else i", "i", "i - width + 1", "i - 1 if width > 1 else i"),
        ("len(u) - width + x if wrap else i", "i", "len(u) - width + x", "len(u) - 1"),
        ("else (x if wrap else i)", "else i", "else x", "else 0"),
        ("u[left] + u[right]", "2 * u[left]", "2 * u[right]", "u[left] - u[right]",
         "value + u[right]"),
        ("u[above] + u[below]", "2 * u[above]", "2 * u[below]", "u[above] - u[below]",
         "u[above] + value"),
        ("rx * (u[left]", "ry * (u[left]", "2 * rx * (u[left]"),
        ("ry * (u[above]", "rx * (u[above]", "2 * ry * (u[above]"),
    ],
    "implicit": [
        ("off = (-t,)", "off = (t,)", "off = (-t / 2,)", "off = (0,)"),
        ("1 + t * ((i > 0) + (i + 1 < n))", "1 + 2 * t", "1 + t",
         "1 + t * (i > 0)", "1 + t * (i + 1 < n)"),
        ("a[i - 1] / pivots[i - 1]", "c[i - 1] / pivots[i - 1]",
         "a[i - 1] / b[i - 1]", "-a[i - 1] / pivots[i - 1]"),
        ("pivots[i] -= multiplier * c[i - 1]", "pivots[i] += multiplier * c[i - 1]",
         "pivots[i] -= multiplier * a[i - 1]", "pivots[i] -= 0"),
        ("x[i] -= multiplier * x[i - 1]", "x[i] += multiplier * x[i - 1]",
         "x[i] -= multiplier * f[i - 1]", "x[i] -= 0"),
        ("x[-1] /= pivots[-1]", "x[-1] /= b[-1]", "x[-1] *= pivots[-1]"),
        ("x[i] - c[i] * x[i + 1]", "x[i] + c[i] * x[i + 1]", "x[i] - a[i] * x[i + 1]",
         "x[i] - c[i] * x[i]"),
        ('rx if method == "be" else rx / 2', "rx", "rx / 2", "rx / 4"),
        ("(1 - 2 * t) * a", "(1 - t) * a", "(1 + 2 * t) * a", "a"),
        ("t * (b + c)", "t * (b - c)", "t * (2 * b)", "t * (2 * c)"),
    ],
    "energy": [
        ("v * v for v", "v for v", "abs(v) for v", "v ** 3 for v"),
        ("flux = weight * delta", "flux = delta", "flux = -weight * delta"),
        ("action[i] += flux", "action[i] -= flux", "action[i] += 0"),
        ("action[j] -= flux", "action[j] += flux", "action[j] -= 0"),
        ("form += delta * flux", "form += flux * flux", "form -= delta * flux"),
        ("scale = 2 if method", "scale = 1 if method", "scale = 4 if method"),
        ("loss = form / 2", "loss = form", "loss = 2 * form"),
        ("loss = 2 * form + energy(delta)", "loss = 2 * form", "loss = 2 * form - energy(delta)"),
        ("loss = 2 * form - energy(delta)", "loss = 2 * form", "loss = 2 * form + energy(delta)"),
    ],
    "modes": [
        ("z = 4 * r * s", "z = 2 * r * s", "z = 4 * r", "z = 4 * r * s**2"),
        ("return 1 - z", "return 1 + z", "return 1 - z / 2"),
        ("return 1 / (1 + z)", "return 1 / (1 + 2 * z)", "return 1 - z"),
        ("(2 - z) / (2 + z)", "(1 - z) / (1 + z)", "(2 + z) / (2 + z)",
         "(2 - z) / (1 + z)", "abs(2 - z) / (2 + z)"),
    ],
}

INTEGER = {
    "transfers": [
        ("i, i - x", "i, 0", "i, i"),
        ("yield i, x", "yield i, 0", "yield i, i"),
        ("u[j] - u[i]", "u[i] - u[j]", "v[j] - v[i]", "u[j] + u[i]"),
        ("abs(delta) >> shift", "abs(delta) >> 2", "abs(delta) >> 3",
         "abs(delta >> shift)", "(abs(delta) + 1) >> shift"),
        ("magnitude if delta >= 0 else -magnitude", "magnitude", "-magnitude"),
        ("v[i] += transfer", "v[i] -= transfer", "v[i] += 0"),
        ("v[j] -= transfer", "v[j] += transfer", "v[j] -= 0"),
    ],
}


class Outcome(unittest.TestResult):
    """Do not count crashes, missing dependencies or syntax errors as kills."""

    def addError(self, test, err):
        if err[0] not in (ValueError, ArithmeticError):
            raise err[1]
        super().addError(test, err)

    def addSubTest(self, test, subtest, err):
        if err is not None and err[0] not in (ValueError, ArithmeticError, AssertionError):
            raise err[1]
        super().addSubTest(test, subtest, err)


def passes(test_module, name, module):
    suite = unittest.TestSuite()
    classes = ([test_fixed.FixedPoint] if name == "fixed" else
               [test_heat.ExplicitTests, test_heat.ImplicitTests, test_heat.ModalTests,
                test_heat.ObstructionTests, test_heat.InputTests])
    for cls in classes:
        for method in unittest.defaultTestLoader.getTestCaseNames(cls):
            if method != "test_mass_drift":
                suite.addTest(cls(method))
    with patch.object(test_module, name, module):
        result = Outcome()
        result.failfast = True
        suite.run(result)
    return result.wasSuccessful()


def main():
    counts = Counter()
    for name, specs, tests in (("heat", RATIONAL, test_heat), ("fixed", INTEGER, test_fixed)):
        path = ROOT / "src" / (name + ".py")
        source = path.read_text(encoding="utf-8")
        if not passes(tests, name, getattr(tests, name)):
            raise RuntimeError("unmodified baseline failed")
        seen = set()
        for group, edits in specs.items():
            for old, *alternatives in edits:
                if source.count(old) != 1:
                    raise RuntimeError(f"mutation site must be unique: {old!r}")
                for new in alternatives:
                    code = source.replace(old, new)
                    if code in seen or code == source:
                        raise RuntimeError(f"duplicate mutant {new!r}")
                    seen.add(code)
                    mutant = ModuleType(name)
                    exec(compile(code, path.name, "exec"), vars(mutant))
                    if passes(tests, name, mutant):
                        raise RuntimeError(f"survived: {old!r} -> {new!r}")
                    counts[group] += 1
    n = sum(counts.values())
    if n < 100:
        raise RuntimeError("insufficient source mutations")
    print(f"killed {n}/{n} source mutants {dict(counts)}")


if __name__ == "__main__":
    main()
