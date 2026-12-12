"""Boundary tests and executable generator mutations, independent of hashes."""

import ast
from fractions import Fraction as Q
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cases as c
import generate
import verify


# Each altered generator must run normally and emit valid JSON. Only a
# rejection by the relevant mathematical verifier counts as a kill.
DEFECTS = (
    ("invariants", "freedom=2 - len(d.phases) + 1", "freedom=2 - len(d.phases) + 2"),
    ("partitions", "(b - x) / (b - a)", "(x - a) / (b - a)"),
    ("partitions", "reacted * left", "reacted * right"),
    ("outside", "low=u, high=v, bulk=x", "low=max(0, u), high=v, bulk=x"),
    ("solidification", "cs = k * cl", "cs = k * x"),
    ("solidification", "excess=liquid - equilibrium", "excess=equilibrium - liquid"),
    ("strength", "c.SLOPE / t", "c.SLOPE / t**2"),
    ("strength", "c.SLOPE * t /", "c.SLOPE * t**2 /"),
    ("strength", "6 * classical", "5 * classical"),
    ("holds", "time >= c.FINISH", "time > c.FINISH"),
    ("binary32", "round(x *", "int(x *"),
    ("binary32", 'store("width", right - left)', 'store("width", b - a)'),
)


def test_mutants():
    killed = 0
    with TemporaryDirectory() as directory:
        work = Path(directory)
        shutil.copyfile(c.ROOT / "cases.py", work / "cases.py")
        for module in ("generate.py", "binary32.py"):
            shutil.copyfile(c.ROOT / module, work / module)
        for table, old, new in DEFECTS:
            module = "binary32.py" if table == "binary32" else "generate.py"
            original = (c.ROOT / module).read_text(encoding="utf-8")
            verify.require(original.count(old) == 1, f"ambiguous mutation site {old}")
            (work / module).write_text(original.replace(old, new), encoding="utf-8")
            subprocess.run([sys.executable, "-I", "-B", "-W", "error", "generate.py", "--write"],
                           check=True, timeout=10, cwd=work, stdout=subprocess.DEVNULL)
            shutil.copyfile(c.ROOT / module, work / module)
            rows = verify.parse((work / "data" / f"{table}.jsonl").read_bytes())
            killed += verify.require_rejection(verify.CHECKS[table], rows, old)
    print(f"Generator source mutations killed {killed}/{len(DEFECTS)} (100%)")


def reject(fn, *args):
    try:
        fn(*args)
    except (TypeError, ValueError):
        return
    raise RuntimeError(f"invalid input accepted by {fn.__name__}")


def boundaries():
    verify.require(generate.lever(1, 2, 4) == (Q(2, 3), Q(1, 3)), "integer endpoints")
    verify.require(type(generate.strength(3)["strength"]) is Q, "integer grain root")
    reject(generate.lever, 0, 0, 0)
    reject(generate.lever, 2, 1, 0)
    reject(generate.strength, 0)
    reject(generate.strength, -1)
    reject(generate.hold, -1)
    reject(generate.freeze, c.STEEL, Q("0.4"), Q(1, 4))
    reject(generate.freeze, c.CASTING, 7, 0)
    reject(generate.freeze, c.CASTING, 7, 1)
    reject(generate.freeze, c.CASTING, c.CASTING.e, Q(1, 4))
    for raw in (b'[0.1]\n', b'[NaN]\n', b'{"x":1,"x":2}\n'):
        reject(verify.parse, raw)
    for raw in ("2/4", "1/0", "1.0", "01", True, 1):
        reject(verify.rational, raw)


def source_types():
    for path in (*c.ROOT.glob("*.py"), *c.ROOT.glob("native/*.py")):
        for node in ast.walk(ast.parse(path.read_bytes())):
            if isinstance(node, ast.Constant) and type(node.value) in (float, complex):
                raise ValueError(f"inexact literal in {path.name}")
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                verify.require(node.func.id not in ("float", "complex"), "inexact conversion")


if __name__ == "__main__":
    boundaries()
    source_types()
    test_mutants()
