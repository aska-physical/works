"""Inject one change at a time. A syntax error or an unexpected crash fails the suite."""

import hashlib
import json
from pathlib import Path
import runpy
import struct


PRODUCER = (
    ("2*x + 1", "2*x + 2"),
    ("- k)*thickness, allowance", "+ k)*thickness, allowance"),
    ("angle*arc_radius", "angle*radius"),
    ("outer=(1 - k)", "outer=(1 + k)"),
    ("inner=-k", "inner=k"),
    ("1 / (2*reduction) - 1", "1 / (2*reduction) + 1"),
    ("reduction / (1 - reduction)", "reduction / (1 + reduction)"),
    ("x < minimum", "x <= minimum"),
    ("radius*yield_ratio/thickness", "radius*yield_ratio*thickness"),
    ("4*s**3", "4*s**2"),
    ("- 3*s", "- 2*s"),
    ("else Q(0)", "else Q(1)"),
    ("elastic=s >=", "elastic=s >"),
    ("angle*retained", "angle+retained"),
    ("radius/retained", "radius*retained"),
    ("angle/retained", "angle*retained"),
    ("hill = n / (1 + b)", "hill = n / (1 - b/2)"),
    ("2 - b + 2*b*b", "2 + b + 2*b*b"),
    ("hill if b <= 0", "hill if b >= 0"),
    ("b*(swift - hill)", "b*(hill - swift)"),
    ("total > z[0]", "total >= z[0]"),
    ("h**28", "h**27"),
)
CHECKER = (
    ("3*(1-2*z)", "3*(1+2*z)"),
    ("== 3*z,", "== -3*z,"),
    ("4*(r + t)*shift", "4*r*shift"),
    ("(1 + inner)*arc", "(1 - inner)*arc"),
    ("limit*(2*minimum + 1)", "limit*(2*minimum - 1)"),
    ("is (x < minimum)", "is (x <= minimum)"),
    ("max(0, 1 - 2*s)", "max(0, 1 - s)"),
    ("load*r == a*rf", "load*rf == a*r"),
    ("hill + b*hill", "hill - b*hill"),
    ("gap < 0 < minor_gap", "minor_gap < 0 < gap"),
    ("exponent - 150", "exponent - 149"),
    ("is (rounded > 0)", "is (rounded >= 0)"),
)
BATCH = (
    ("angle*arc", "(angle+1)*arc"),
    ("scale(inner, h)", "scale(-inner, h)"),
    ("1 - 3*s", "1 - 2*s"),
    ("< minimum", "<= minimum"),
    ("m > limit", "m >= limit"),
    ("x + minor > hardening", "x + minor >= hardening"),
    ("rounded > round_word", "rounded >= round_word"),
    ("and units % 2", "and not units % 2"),
)


def encode(value):
    return (json.dumps(value, indent=2, sort_keys=True) + "\n").encode()


def reject(check, data, name):
    try:
        check(data)
    except ValueError:
        return
    raise RuntimeError(f"survived: {name}")


def mutants(filename, edits):
    text = Path(filename).read_text(encoding="utf-8")
    for old, new in edits:
        if text.count(old) != 1:
            raise RuntimeError(f"ambiguous or missing mutation: {old}")
        ns = {"__name__": "mutant"}
        exec(compile(text.replace(old, new), filename, "exec"), ns)
        yield ns, old


def leaf_edits(value):
    if type(value) in (dict, list):
        for key in (value if type(value) is dict else range(len(value))):
            for replacement in leaf_edits(value[key]):
                changed = value.copy()
                changed[key] = replacement
                yield changed
    elif type(value) is bool:
        yield not value
    elif type(value) is int:
        yield value + 1
    elif value is None:
        yield "1"
    else:
        yield "0" if value != "0" else "1"


def invalid_fixtures(doc, data):
    yield data[:-2]
    yield data + b"\n"
    yield b'{"limits": [],' + data[1:]
    yield encode({**doc, "extra": 1})
    yield encode({**doc, "bends": doc["bends"][:-1]})
    yield encode({**doc, "limits": doc["limits"][::-1]})
    yield encode({**doc, "springback": []})
    for key, value in (("k", "1/0"), ("angle", "2/16"), ("radius", True),
                       ("outer", 0.5), ("thickness", "0"), ("inner", None)):
        bends = doc["bends"].copy()
        bends[0] = {**bends[0], key: value}
        yield encode({**doc, "bends": bends})


def check_table(data):
    payload = Path("build/batch.bin").read_bytes()
    meta = dict(bytes=len(payload), rows=struct.unpack_from("<I", payload, 8)[0],
                sha256=hashlib.sha256(payload).hexdigest())
    if encode(meta) != data:
        raise ValueError("table receipt")


def main():
    verify = runpy.run_path("oracle.py")["verify"]
    data = Path("certificates/bending.json").read_bytes()
    verify(data)
    doc = json.loads(data)
    for ns, old in mutants("generate.py", PRODUCER):
        reject(verify, encode(ns["document"]()), old)
    for ns, old in mutants("oracle.py", CHECKER):
        reject(ns["verify"], data, old)
    # Compare against an identically sized prefix of the full published table.
    payload = Path("build/batch.bin").read_bytes()
    rows = struct.unpack_from("<I", payload, 8)[0]
    prefix = struct.pack("<8sI", b"BENDTAB1", 64) + b"".join(
        payload[pos:pos+256] for pos in range(12, len(payload), 4*rows))
    baseline = runpy.run_path("batch.py")["table"]
    baseline.__globals__["COUNT"] = 64
    if baseline() != prefix:
        raise RuntimeError("short batch control failed")
    for ns, old in mutants("batch.py", BATCH):
        ns["COUNT"] = 64
        if ns["table"]() == prefix:
            raise RuntimeError(f"survived: {old}")
    # Test a weakening of the checker against a negative control as well.
    alternate = data.replace(b'"angle": "1/8"', b'"angle": "2/16"', 1)
    reject(verify, alternate, "unreduced angle")
    for ns, old in mutants("oracle.py", [("str(q) == value", "True")]):
        ns["verify"](data)
        ns["verify"](alternate)
    total = len(PRODUCER) + len(CHECKER) + len(BATCH) + 1
    receipt = Path("certificates/batch.json").read_bytes()
    check_table(receipt)
    count = 0
    for check, value in ((verify, doc), (check_table, json.loads(receipt))):
        for altered in leaf_edits(value):
            reject(check, encode(altered), count)
            count += 1
    invalid = list(invalid_fixtures(doc, data))
    for i, blob in enumerate(invalid):
        reject(verify, blob, i)
    print(f"Python source {total}/{total}, certificate {count}/{count} killed (100%), "
          f"invalid {len(invalid)}/{len(invalid)} rejected")


if __name__ == "__main__":
    main()
