"""Numerical mutations, malformed evidence and exact-domain boundary tests."""

import ast
from fractions import Fraction as Q
from pathlib import Path
from shutil import copyfile
from subprocess import check_output
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from columns import envelope, secant_capacity
from verify import parse, verify
from vessels import stress


# Each variant must produce a complete, changed JSON document. A generator
# crash, unchanged output or malformed JSON fails the test immediately.
FAULTS = {
    "vessels.py": (
        ("b**2 - a**2", "b**2 + a**2"),
        ("- p_o*b**2", "+ p_o*b**2"),
        ("(p_i - p_o)", "(p_i + p_o)"),
        ("(d*r**2)", "(d*a**2)"),
        ("mean - offset", "mean + offset"),
        ("mean + offset", "mean - offset"),
        ("max(self) - min(self)", "self.hoop - self.radial"),
        ("(h - z)**2, 2", "(h - z)**2, 3"),
        ("y - self.tresca", "self.tresca - y"),
        ("y*y - self.mises_squared", "y - self.mises_squared"),
        ("p_i*a/(b-a)", "p_i*b/(b-a)"),
        ("bore.hoop-thin", "p_i*a/(a+b)"),
    ),
    "columns.py": (
        ("Q(7, 10)", "Q(3, 4)"),
        ("Q(98697, 10000)", "Q(98698, 10000)"),
        ("(k * length_ratio)**2", "k * length_ratio**2"),
        ("p * modulus / strength", "p * strength / modulus"),
        ('"Euler" if hi <= strength', '"yield" if hi <= strength'),
        ("min(lo, strength)", "max(lo, strength)"),
        ("ENDS[0][1])**2", "ENDS[0][1])**1"),
        ("length_ratio**2 * stress / (4 * modulus)", "length_ratio**2 * stress / (5 * modulus)"),
        ("1 + 2 * factor", "1 + factor"),
        ("capacity/min", "capacity/max"),
    ),
    "cancellation.py": (
        ("and quotient % 2", "and quotient % 2 == 0"),
        ("bit_length() - 24", "bit_length() - 23"),
        ("exponent + 127", "exponent + 126"),
        ('record("naive", bb - aa)', 'record("naive", b*b - a*a)'),
        ('record("factored", difference * total)', 'record("factored", difference * (2*a))'),
    ),
}


def run_generator(root):
    raw = check_output([sys.executable, "-I", "-B", "-W", "error", root/"generate.py"])
    return parse(raw)


def mutations(root, baseline):
    for name in ("generate.py", *FAULTS):
        copyfile(HERE/name, root/name)
    if run_generator(root) != baseline:
        raise ValueError("test copy failed to reproduce the baseline")
    killed = 0
    for name, variants in FAULTS.items():
        source = (HERE/name).read_text(encoding="utf-8")
        for old, new in variants:
            if source.count(old) != 1:
                raise ValueError(f"need exactly one site for {old!r}")
            (root/name).write_text(source.replace(old, new), encoding="utf-8")
            candidate = run_generator(root)
            if candidate == baseline:
                raise ValueError(f"unchanged result for {old!r}")
            try:
                verify(candidate)
            except ValueError:
                killed += 1
            else:
                raise ValueError(f"surviving mutation in {name}: {old!r} to {new!r}")
        copyfile(HERE/name, root/name)
    total = sum(map(len, FAULTS.values()))
    print(f"Python mutations killed {killed}/{total} (100%)")


def corrupt_leaves(tree, data):
    """Change each scalar in turn, retaining its type and all other fields."""
    count = 0
    for key, value in (tree.items() if isinstance(tree, dict) else enumerate(tree)):
        if isinstance(value, (list, dict)):
            count += corrupt_leaves(value, data)
            continue
        if type(value) is int:
            tree[key] = value + 1
        else:
            try:
                tree[key] = str(Q(value) + 1)
            except ValueError:
                tree[key] = value + "!"
        try:
            verify(data)
        except ValueError:
            count += 1
        else:
            raise ValueError(f"accepted a corrupted {key} field with value {tree[key]}")
        tree[key] = value
    return count


def boundaries():
    for limit, mode in ((98696, "yield"), (98697, "Euler"), (Q(197393, 2), "unresolved")):
        if envelope(10000, limit, 1, 1).governs != mode:
            raise ValueError("strict endpoint misclassified")
    # Both stocky and slender pin-ended members, with a decreasing
    # first-yield load as eccentricity increases.
    for x in (40, 200):
        x = Q(x)
        limit = envelope(200000, 250, x, 1).capacity[0]
        small = secant_capacity(200000, 250, x, Q(1, 10))
        large = secant_capacity(200000, 250, x, 1)
        if not 0 < large[0] < large[1] < small[0] < small[1] < limit:
            raise ValueError("eccentricity ordering")
    for token in ('{"a":1,"a":2}', '1.0', '1e2', 'NaN', '-Infinity'):
        try:
            parse(token)
        except ValueError:
            continue
        raise ValueError("ambiguous JSON accepted")
    for operation, args in (
        (stress, (0, 2, 3, 0, 1)), (stress, (2, 2, 3, 0, 2)),
        (stress, (1, 2, 3, 0, 3)), (stress, (1, 2, 3, 0, 0)),
        (stress, (1, 2, 0, 0, 1)), (stress, (1, 2, 3, -1, 1)),
        (stress, (True, 2, 3, 0, 1)), (stress(1, 2, 3, 0, 1).margins, (0,)),
        (secant_capacity, (1, 1, 1, 0)), (secant_capacity, (1, 1, 1, True)),
        (envelope, (0, 1, 1, 1)), (envelope, (1, -1, 1, 1)),
        (envelope, (1, 1, 0, 1)), (envelope, (1, 1, 1, 0)),
        (envelope, (1, "1", 1, 1)),
    ):
        try:
            operation(*args)
        except (TypeError, ValueError):
            continue
        raise ValueError(f"invalid inputs accepted {args}")


def main():
    for path in HERE.glob("*.py"):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            if isinstance(node, ast.Assert) or (isinstance(node, ast.Constant)
                                                and type(node.value) in (float, complex)):
                raise ValueError(f"inexact constant or removable check in {path.name}")
    boundaries()
    baseline = run_generator(HERE)
    verify(baseline)
    with TemporaryDirectory() as folder:
        mutations(Path(folder), baseline)
    print(f"Rejected all {corrupt_leaves(baseline, baseline)} single-field corruptions")
    verify(baseline)


if __name__ == "__main__":
    main()
