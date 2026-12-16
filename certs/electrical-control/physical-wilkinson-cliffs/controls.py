"""Hostile and boundary cases, including deliberately wrong solver responses."""
from collections import Counter
from fractions import Fraction as F
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from unittest.mock import patch
import os
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent


def module(name, source=None):
    path = HERE/(name+".py")
    spec = spec_from_file_location(name, path)
    loaded = module_from_spec(spec)
    if source is None:
        spec.loader.exec_module(loaded)
    else:
        exec(compile(source, name, "exec"), vars(loaded))
    return loaded


def cases(mutations=None):
    changes = {} if mutations is None else mutations
    sim, ref, audit = (module(k, changes.get(k)) for k in ("panel", "reference", "verify"))
    if "operators" in changes:
        sim.op = module("operators", changes["operators"])
    op = sim.op
    test = TestCase()
    eq, reject = test.assertEqual, test.assertRaises
    eye = [[1, 0], [0, 1]]
    eq(sim.good(eye, 11), True)
    eq(sim.good([[0]], 24), False)
    eq(sim.half_chol(np.array([[0]], dtype=np.float16)), False)
    for p in (11, 24, 53):
        u = F(1, 2**p)
        tiny = ref.value(1, p)
        eq(op.adjacent(0, -1, p), -tiny)
        eq(op.rn(tiny/2, p), 0)
        eq(op.rn(-3*tiny/2, p), -2*tiny)
        eq(op.adjacent(1, -1, p), 1-u)
        eq(op.adjacent(1, 1, p), 1+2*u)
        eq(op.adjacent(-1, 1, p), u-1)
        eq(op.rn(1-u/2, p), 1)
        eq(op.rn(1+u, p), 1)
        eq(op.root((1+u)**2, p), 1)
        eq(op.root((1+3*u)**2, p), 1+4*u)
        eq(op.root((1+7*u/4)**2, p), 1+2*u)
        eq(op.root((1+9*u/4)**2, p), 1+2*u)
        with reject(OverflowError):
            op.rn(F(2)**(2-ref.FLOOR[p]), p)
        for a in ([[0]], [[-1]], [[1, 1], [1, 1]], [[-1, 0], [0, -1]], [[0, 1], [1, 0]]):
            eq(op.pd(a), False)
            eq(ref.positive(a), False)
        eq(op.pd([[1, 1], [1, 1+u]]), True)
        # The 45 degree variance block hits its lower-binade midpoint exactly.
        for d, ok in ((u/2, False), (3*u/4, True)):
            eq(op.pd(op.storage([[1+d, 1-d], [1-d, 1+d]], p)), ok)
        for i, (t, m_ok) in enumerate(((F(5, 7), True), (F(11, 7), False)), 1):
            m = [[5, -i, -i], [-i, 2*i+1, -1], [-i, -1, i+1]]
            a, b, c = op.kron(m)
            eq(ref.network(m), (a, b*b, c, t))
            f, s = op.cuts(a, b, c, p)[1:]
            eq((f, s), (ref.threshold(t, p),
                         c+ref.threshold(op.rn(b, p)**2/op.rn(a, p), p)))
            for delta in (-u/32, u/32):
                m[-1][-1] = t+delta
                eq(op.pd(op.storage(m, p)), m_ok)
                eq(op.pd(op.storage([[a, -b], [-b, t+delta-c]], p)), not m_ok)
        # Last representable damping values which merge to d=2.
        eq([op.rn(d, p) == 2 for d in [2-2*u, 2-u, 2+2*u, 2+4*u]],
           [False, True, True, False])
        eq(op.jordan_test([[1, 1], [0, 1]]), False)
        eq(op.jordan_test([[-1, 1], [0, -1]]), False)
        eq(op.jordan_test([[0, 1], [-1, 0]]), False)
        eq(op.jordan_test([[-1, 0], [0, 0]]), False)
        eq(ref.rank_of(1+u, p), ref.rank_of(1, p))
        eq(op.jordan_test([[0, 4], [F(1, 4)-u, 0]]), True)
        eq(op.jordan_test([[0, 4], [F(1, 4), 0]]), False)
        for h in map(F, [1, 2, 3]):
            for d in (2-u, F(2), 2+u):
                z = [[0, h], [-h, -h*d]]
                plus = lambda c: [[eye[i][j]+c*z[i][j] for j in range(2)] for i in range(2)]
                eq(op.step(h, d, F(1), "euler"), plus(1))
                mid = op.step(h, d, F(1), "midpoint")
                eq(op.mul(plus(F(-1, 2)), mid), plus(F(1, 2)))
                poly = eye
                for j in (4, 3, 2, 1):
                    poly = [[a+b/j for a, b in zip(row, product)]
                            for row, product in zip(eye, op.mul(z, poly))]
                eq(op.step(h, d, F(1), "rk4"), poly)
    eq([sim.damping_events(p) for p in (11, 24, 53)],
       [[], [["3/53687090", 0, 0]], [["1/28823037615171174", 1, 0]]])
    q, lam = sim.transform(91002, 3)
    eq(op.mul(q, op.transpose(q)), [[int(i == j) for j in range(3)] for i in range(3)])
    eq(op.covariance(q, lam), ref.orbital(91002, 3)[0])
    first = op.onset(q, lam, 11)
    eq(first, (F(7734910856183808, 518101150795), 0, 1, 0))
    eq(ref.verify_onset(11, 91002, 3), (str(first[0]), first[1]))
    eq(op.onset([[int(i == j) for j in range(3)] for i in range(3)], lam, 11)[0], 2**25)
    eq(sim.solver_cut([[1, 1], [1, 1]], F(0), F(1), 24), 1+F(1, 2**24))
    tally = Counter()
    sim.observe(tally, np.eye(2, dtype=np.float16), True, True)
    sim.observe(tally, np.zeros((2, 2), dtype=np.float16), False, False)
    eq(sum(tally.values()), 2)
    pure, joint, delta, _ = sim.repair([[1, 1], [1, 1]], 11)
    eq((pure, joint), (("1/2048", 0), ("1/2048", 0)))
    eq(delta, F(1025, 2097152))
    with patch.object(sim, "good", side_effect=[False, False, True]):
        eq(sim.repair(eye, 11)[0], ("0", 1))
    with reject(ArithmeticError):
        sim.bias(eye, eye, eye, [F(1), F(0)], F(2))
    with patch.object(sim, "graph", return_value=[[1, 0, 0], [0, 1, -1], [0, -1, 1]]):
        with reject(ArithmeticError):
            sim.grids(11)
    with patch.object(sim, "range", lambda *args: [7001] if len(args) == 2 else range(*args), create=True):
        eq(sim.grids(24)["counts"]["full"]["trials"], 15)
    for answer, reason in (((F(1), F(-100), F(1)), "full cut"),
                           ((F(1), F(1), F(-100)), "reduced cut")):
        with patch.object(op, "cuts", return_value=answer):
            with reject(ArithmeticError) as caught:
                sim.grids(11)
            eq(str(caught.exception), reason)
    with patch.object(sim.la, "get_lapack_funcs", return_value=lambda a, b: (0, 0, None, 1)):
        with reject(ArithmeticError):
            sim.grid_solve(eye, 24)
    wrong = [[int(i == j) for j in range(3)] for i in range(3)]
    with patch.object(sim, "repair", return_value=(0, 0, F(0), wrong)), patch.object(
            sim, "good", return_value=True):
        with test.assertRaisesRegex(ArithmeticError, "shift replay"):
            sim.orbit(11, 3)
    with patch.object(op, "root", return_value=F(0)):
        with test.assertRaisesRegex(ArithmeticError, "singular retained factor"):
            sim.orbit(11, 3)
    for status, quantity in ((1, 0), (0, np.nan)):
        with patch.object(sim, "potrf", return_value=True), patch.object(
                sim.la, "get_lapack_funcs",
                return_value=lambda a, b: (0, 0, np.full(3, quantity, dtype=np.float32), status)):
            with test.assertRaisesRegex(ArithmeticError, "frame solve" if status else "factor range"):
                sim.orbit(11, 3)
    valid = audit.receipt()
    audit.validate(valid)
    for bad in ([], {}, dict(valid, version=True), dict(valid, version=2), dict(valid, fake=0)):
        with reject(ValueError):
            audit.validate(bad)
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"input"
        os.mkfifo(path)
        with reject(ValueError):
            audit.read(path)
        path.unlink()
        path.write_bytes(bytes(audit.CAP+1))
        with reject(ValueError):
            audit.read(path)
        path.unlink()
        path.symlink_to(HERE/"certificate.json")
        with reject(OSError):
            audit.read(path)
    with patch.object(sys, "argv", ["verify.py", "--check", ""]), reject(SystemExit):
        runpy.run_path(str(HERE/"verify.py"), run_name="__main__")


if __name__ == "__main__":
    cases()
    print("adversarial controls passed")
