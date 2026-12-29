"""Reject altered certificates and compile independent mutations of the generator."""

import ast
import runpy
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
v = SimpleNamespace(**runpy.run_path(str(ROOT / "verify.py")))
o = SimpleNamespace(**runpy.run_path(str(ROOT / "oracle.py")))
words = runpy.run_path(str(ROOT / "binary32.py"))
CERTIFICATE = (ROOT / "certs" / "fracture.json").read_bytes()


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def rejects(fn, *args):
    try:
        fn(*args)
    except (ValueError, TypeError):
        return
    raise ValueError(f"{fn.__name__} accepted a bad case")


def guard_arithmetic():
    for source in ROOT.glob("*.py"):
        for node in ast.walk(ast.parse(source.read_bytes())):
            if isinstance(node, ast.Constant) and type(node.value) in (float, complex):
                raise ValueError(f"inexact literal in {source.name}")
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                check(node.func.id not in ("float", "complex"), "inexact conversion")
    for raw in ('{"x":1,"x":2}', '1.0', '1e3', 'Infinity', 'NaN'):
        rejects(v.read, raw)
    for bad in ("1/0", "1/01", "2/4", "+1", "1e100000000", True, 1):
        rejects(v.rational, bad)
    for bad in (True, "1", None, -1, 0):
        rejects(o.flaw, 1, 100, bad, 900, 450)
    rejects(o.elastic, 10, Q(1, 2), 1, 1, 1)
    rejects(o.elastic, 10, -1, 1, 1, 1)
    rejects(o.elastic, 10, 0, 1, 1, 1, 1)
    rejects(o.paris, 5, 1, 1, 1, 1, 2)
    rejects(o.paris, 4, 1, 1, 1, 2, 1)
    rejects(o.fatigue, 1, 100, 80, 1, 1)
    rejects(o.fatigue, 1, -100, 0, 1, 1)
    rejects(o.wall, 1, 1, 0, 1)
    check(o.compare_k2(1, (o.PI_LO + o.PI_HI)/2) == "unresolved", "pi uncertainty")
    check(o.compare_k2(1, o.PI_LO) == "critical or above", "lower pi edge")
    check(o.compare_k2(1, o.PI_HI) == "subcritical", "upper pi edge")
    check(o.zones(1, 1, 1, 2, Q(1, 8))["stress_within_limit"], "zone equality")
    for m in (2, 3, 4):
        same = o.paris(m, 1, 1, 1, 1, 1)
        check(same["cycles_lower"] == same["cycles_upper"] == 0, "zero interval")
        for a0, ac in ((10**42, 10**43), (Q(1, 10**42), Q(1, 10**41)), (10**30, 10**30+1)):
            life = o.paris(m, 1, 1, 1, a0, ac)
            check(0 <= life["cycles_lower"] < life["cycles_upper"], "outward rounding")
    for bits in (0x3F7FFFFF, 0x3F800000, 0x3F800001):
        midpoint = (words["_value"](bits) + words["_value"](bits+1)) / 2
        winner = bits + bits % 2
        check(words["_round_bits"](midpoint) == winner, "ties to even")
        words["_check_cell"](winner, midpoint)
        rejects(words["_check_cell"], 2*bits + 1 - winner, midpoint)


def inspection():
    values = dict(m=4, C=Q(1, 10**11), Y=Q(6, 5), minimum=20, maximum=100,
                  a0=Q(1, 10000), toughness2_over_pi=144, threshold2_over_pi=Q(1, 2))
    result = o.inspection(**values)
    check(result["state"] == "propagating" and result["ac"] == Q(1, 100), "critical length")
    check(result["life"]["scaled_life"]["coefficient"] == Q(13427734375, 1152),
          "life to critical length")
    check(result["life"]["cycles_lower"] // 1 == result["life"]["cycles_upper"] // 1
          == 1181001, "completed cycles")
    # At equality this threshold arrests a subcritical crack. A critical
    # peak, including exact equality, takes precedence over the same rule.
    values["threshold2_over_pi"] = Q(576, 625)
    check(o.inspection(**values) == dict(state="arrested", ac=Q(1, 100)), "arrest")
    values["a0"] = Q(1, 100)
    values["minimum"] = 99
    check(o.inspection(**values) == dict(state="critical or above", ac=Q(1, 100)),
          "static fracture takes precedence")
    values.update(a0=Q(1, 10000), minimum=-50)
    reverse = o.inspection(**values)
    values.update(minimum=0)
    check(reverse == o.inspection(**values) and reverse["state"] == "propagating",
          "compressive half-cycle")


def tamper():
    doc = v.read(CERTIFICATE)
    v.verify(doc)

    def visit(container):
        count = 0
        keys = container if type(container) is dict else range(len(container))
        for key in keys:
            value = container[key]
            if type(value) in (dict, list):
                count += visit(value)
                continue
            if type(value) is str:
                container[key] = str(Q(value)+1) if value[0] in "-0123456789" else value + "?"
            elif type(value) is bool:
                container[key] = not value
            else:
                container[key] = value + 1
            rejects(v.verify, doc)
            container[key] = value
            count += 1
        return count

    count = visit(doc)
    v.verify(doc)
    rejects(v.verify, dict(doc, extra=0))
    rejects(v.verify, {"theorems": doc["theorems"]})
    doc["theorems"]["leak_before_break_screen"]["boundary"][1]["subcritical"] = 0
    rejects(v.verify, doc)
    print(f"Rejected all {count} single-field alterations")


# A mutant must emit a well-formed, changed certificate. Failure to run,
# parse or find the unique mutation site is a test error, never a kill.
MUTANTS = (
    ("oracle.py", "16*u - 4*z", "15*u - 4*z"),
    ("oracle.py", "1 - nu**2", "1 + nu**2"),
    ("oracle.py", "2 * modulus * gamma", "modulus * gamma"),
    ("oracle.py", "sigma**2 * a / modulus", "sigma * a / modulus"),
    ("oracle.py", "(Y * sigma)**2 * a", "Y * sigma**2 * a"),
    ("oracle.py", "toughness2 / k", "k / toughness2"),
    ("oracle.py", "toughness2 / (Y * strength)**2", "toughness2 / strength**2"),
    ("oracle.py", "length / 6", "length / 2"),
    ("oracle.py", "stress <= a * limit", "stress <= limit"),
    ("oracle.py", "log_argument=ac / a0", "log_argument=a0 / ac"),
    ("oracle.py", "coefficient=2 * scale", "coefficient=scale"),
    ("oracle.py", "value = scale * _remaining", "value = scale**2 * _remaining"),
    ("oracle.py", "(ac - a0) / (a0 * ac)", "(ac + a0) / (a0 * ac)"),
    ("oracle.py", "dk <= threshold", "dk < threshold"),
    ("oracle.py", "max(minimum, Q(0))", "minimum"),
    ("oracle.py", "subcritical=k < capacity", "subcritical=k <= capacity"),
    ("oracle.py", "(Y * sigma)**2 * t,", "(Y * sigma) * t,"),
    ("generate.py", "power = 2 - m", "power = 1 - m"),
    ("binary32.py", "exact = (ac - a0) / (a0 * ac)", "exact = (ac - a0) / (ac * ac)"),
    ("binary32.py", "_value(first) - _value(last)", "_value(first) + _value(last)"),
    ("binary32.py", "product = _round_bits(a0 * ac)", "product = _round_bits(a0 * a0)"),
)


def mutations():
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        for name in ("generate.py", "oracle.py", "binary32.py"):
            shutil.copyfile(ROOT / name, directory / name)

        def generate():
            args = [sys.executable, "-I", "-B", "-W", "error", directory / "generate.py"]
            return subprocess.check_output(args, timeout=15)

        check(generate() == CERTIFICATE, "baseline mismatch")
        for name, before, after in MUTANTS:
            path = directory / name
            original = path.read_text(encoding="utf-8")
            check(original.count(before) == 1, f"ambiguous mutation site {before}")
            path.write_text(original.replace(before, after), encoding="utf-8")
            raw = generate()
            path.write_text(original, encoding="utf-8")
            check(raw != CERTIFICATE, f"silent mutation {before}")
            parsed = v.read(raw)
            try:
                v.verify(parsed)
            except ValueError:
                continue
            raise ValueError(f"surviving mutation {before}")
    print(f"Python mutations killed: {len(MUTANTS)}/{len(MUTANTS)} (100%)")


if __name__ == "__main__":
    guard_arithmetic()
    inspection()
    tamper()
    mutations()
