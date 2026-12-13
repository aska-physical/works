"""Differential mutation tests on individual arithmetic sites in the source.

Compile a single mutated function in memory. Keep all other functions and
every probe fixed. A crash outside the explicit arithmetic checks fails the
suite. A surviving mutation fails the suite even if the budget was met.
"""

import ast
import inspect
import sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from types import FunctionType

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src import certificates as c, drift, exact, kinematics as k


def probes():
    a, b = c.A, c.B
    u, v = (2, -7, 5), (-3, 4, 6)
    yield exact.dot, [(u, v)]
    yield exact.cross, [(u, v)]
    yield exact.add, [(u, v)]
    yield exact.scale, [(7, u)]
    yield exact.reduce_rows, [(((0, 2), (3, 5)), 2)]
    yield k.cayley, [(Q(2, 7),)]
    yield k.turn, [(a, b)]
    yield k.neg, [(a,)]
    yield k.rz, [(b,)]
    yield k.ry, [(a,)]
    yield k.dh_link, [(a, 3, 2, b)]
    q = (a, b, a, b, a, b, a)
    yield k.poe, [(q,)]
    yield k.derivatives, [(q,)]
    yield k.euler_map, [(a, b)]
    r = exact.mm(exact.mm(k.rz(a), k.ry(b)), k.rz(a))
    yield k.zyz, [(r, 1), (r, -1)]
    yield k.planar, [(Q(19, 5), Q(12, 5)), (4, 3), (1, 0)]
    tip = exact.add((Q(69, 25), Q(92, 25), Q(11, 5)), exact.scale(k.TOOL, exact.mv(r, k.Z)))
    yield k.analytical, [(branch, r, k.forward(branch)[1]) for branch in k.solve(6, tip, r)]
    yield drift._witness, [(32, 24, ">f"), (64, 53, ">d")]


def mutants(fn):
    tree = ast.parse(inspect.getsource(fn))
    replacements = {ast.Add: ast.Sub, ast.Sub: ast.Add, ast.Mult: ast.Sub,
                    ast.Div: ast.Mult, ast.USub: ast.UAdd}
    for node in ast.walk(tree):
        if not isinstance(node, (ast.BinOp, ast.UnaryOp)) or type(node.op) not in replacements:
            continue
        # dp + ... concatenates coordinate tuples, outside the arithmetic fault model.
        if isinstance(node, ast.BinOp) and isinstance(node.left, ast.Name) and node.left.id == "dp":
            continue
        original = node.op
        label = f"{fn.__name__}+{node.lineno}:{node.col_offset} {ast.unparse(node)}"
        node.op = replacements[type(original)]()
        module = compile(tree, "<mutant>", "exec")
        code = next(part for part in module.co_consts if inspect.iscode(part))
        node.op = original
        yield label, FunctionType(code, fn.__globals__)


def call(fn, args):
    out = fn(*args)
    return tuple(out) if inspect.isgenerator(out) else out


def main():
    killed, survivors = Counter(), []
    for fn, inputs in probes():
        if not inputs:
            raise RuntimeError(f"no probes for {fn.__name__}")
        baseline = [call(fn, args) for args in inputs]
        for label, mutant in mutants(fn):
            try:
                if all(call(mutant, args) == ref for args, ref in zip(inputs, baseline, strict=True)):
                    survivors.append(label)
                    continue
            except (ValueError, ZeroDivisionError):
                # A valid probe must remain in the domain and pass all exact identities.
                pass
            killed[fn.__module__] += 1
    total = sum(killed.values())
    if survivors or total < 100:
        raise RuntimeError(f"{total} killed, survivors {survivors}")
    print(f"arithmetic mutants={total} killed={total} survived=0", dict(sorted(killed.items())))


if __name__ == "__main__":
    main()
