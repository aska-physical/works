"""Inject one fault at a time. The kill test bypasses hashes and regeneration."""

from fractions import Fraction
from pathlib import Path
import sys
from types import ModuleType
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parent))

import check_laminate
import drift
import failure
import laminate
from clt import require
from evidence import ROOT
from verify import DRIFT, FAILURE, LAMINATE, read, verify


def numeric_fields(tree):
    for key in tree if isinstance(tree, dict) else range(len(tree)):
        value = tree[key]
        if isinstance(value, (dict, list)):
            yield from numeric_fields(value)
        else:
            require(type(value) in (int, Fraction), "non-numeric leaf")
            yield tree, key


def checkers(records):
    failure_records = {k: records[k] for k in FAILURE}
    checks = {k: lambda: failure.verify(failure_records) for k in FAILURE}
    checks[DRIFT] = lambda: drift.verify(records[DRIFT])
    checks["unstable_orthotropy"] = lambda: check_laminate.check_unstable(records["unstable_orthotropy"])
    checks["stacking_order"] = lambda: check_laminate.check_order(records["stacking_order"])
    checks["laminate_stability"] = lambda: check_laminate.verify({k: records[k] for k in LAMINATE})
    for name, plies in laminate.schedules().items():
        checks[name] = lambda n=name, p=plies: check_laminate.check_schedule(
            n, p, records[n], records["laminate_stability"][n])
    return checks


def kill_fields(records):
    checks = checkers(records)
    killed = 0
    for name, data in records.items():
        checks[name]()  # positive control
        for tree, key in numeric_fields(data):
            saved = tree[key]
            try:
                tree[key] += 1
                checks[name]()
            except ValueError:
                killed += 1
            else:
                raise ValueError(f"surviving mutation in {name} at {key}")
            finally:
                tree[key] = saved
    return killed


# Source mutations run in temporary module namespaces. The unmodified
# verifier receives the new evidence, bypassing all text comparisons.
MUTATIONS = (
    ("clt", "2*u*v / d", "-2*u*v / d"),
    ("clt", "F(angle, 90)", "F(-angle, 90)"),
    ("clt", "self.nu12 * b", "-self.nu12 * b"),
    ("clt", "[-2*r, 2*r, p-q]", "[-r, r, p-q]"),
    ("clt", "(hi**2-lo**2)/2", "(hi**2-lo**2)/3"),
    ("clt", "(hi**3-lo**3)/3", "(hi**3-lo**3)/2"),
    ("clt", "dt * beta", "-dt * beta"),
    ("clt", "e - dt*a", "e + dt*a"),
    ("clt", "+ z*exact(state", "- z*exact(state"),
    ("failure", "1/xt - 1/xc", "1/xt + 1/xc"),
    ("failure", "2*f12*x*y", "f12*x*y"),
    ("failure", "u*x + v > 0", "u*x + v < 0"),
    ("failure", "lo + 1, _GRID", "lo + 2, _GRID"),
    ("drift", "max(-126, e) - 23", "max(-126, e) - 22"),
)


def load_module(name, old=None, new=None):
    path = ROOT / (name + ".py")
    source = path.read_text(encoding="utf-8")
    if old is not None:
        if source.count(old) != 1:
            raise RuntimeError(f"stale mutation site {old}")
        source = source.replace(old, new)
    module = ModuleType(name)
    sys.modules[name] = module
    exec(compile(source, str(path), "exec"), vars(module))
    return module


def trial(name, old=None, new=None):
    with patch.dict(sys.modules):
        subject = load_module(name, old, new)
        if name == "clt":
            subject = load_module("laminate")
            check_laminate.verify(subject.certificates())
        elif name == "failure":
            failure.verify(subject.certificates())
        elif name == "drift":
            drift.verify(subject.witness())
        else:
            raise RuntimeError("unknown subject")


def main():
    records = read()
    verify(records)
    fields = kill_fields(records)
    verify(records)
    for name in ("clt", "failure", "drift"):
        trial(name)
    killed = 0
    for name, old, new in MUTATIONS:
        try:
            trial(name, old, new)
        except ValueError:
            killed += 1
        else:
            raise ValueError(f"surviving source mutation {old}")
    total = fields + len(MUTATIONS)
    print(f"Python mutations killed {fields+killed}/{total} (100%), "
          f"{fields} numeric fields and {killed} source edits")


if __name__ == "__main__":
    main()
