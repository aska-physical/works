"""Negative fixtures and independent, one-at-a-time changes to the reference."""

from contextlib import chdir
from fractions import Fraction as Q
import json
from pathlib import Path
import runpy
import struct
from tempfile import TemporaryDirectory


def invalid(ref):
    valid = ref["TIE"]
    yield "verdict", (valid[:-1],)
    yield "verdict", (valid + (1,),)
    for i, cap in enumerate(ref["LIMITS"]):
        for value in (0, -1, cap + 1, True, Q(1)):
            yield "verdict", (valid[:i] + (value,) + valid[i + 1:],)
    for value in (0, -1, True, 1.0, "1"):
        yield "modulus", (value, 1)
        yield "modulus", (1, value)
        yield "freeze", (1, 1, value)
        yield "freeze", (1, 1, 1, value)
        yield "box", (1, value, 1)
        yield "binary32", (value,)
        yield "cylinder", (1, 1, value, 1)
        yield "optimum", (1, value)
    for value in (0, -1, True, Q(101, 100)):
        yield "feeding", (240, 240, 132, 110, value, Q(1, 20))
        yield "feeding", (240, 240, 132, 110, Q(1, 5), value)
    for value in (Q(1, 21), Q(1, 20)):
        yield "caine_limit", (value,)
        yield "feeding", (1, 1, value, 1, 1, 1)
    for args in ((0, 1, 1, 1), (1, 1, 2, 1), (1, 1, 1, 3), (1, 1, 1, -1)):
        yield "cylinder", args
    for value in (Q(1, 2**127), 2**128 - 1, 2**128):
        yield "binary32", (value,)
    yield "path", ([],)
    yield "path", ([(1, 2)],)
    yield "path", ([(1, 2), (1, 0)],)


def boundaries(ref):
    count = 0
    for name, args in invalid(ref):
        try:
            ref[name](*args)
        except ValueError as error:
            if type(error) is not ValueError:
                raise
            count += 1
        else:
            raise RuntimeError(f"{name} accepted {args}")
    print(f"Rejected {count}/{count} invalid reference inputs")
    half_ulp = Q(1, 2**24)
    for arg, expected in ((1, 0), (3, 4), (5, 4), (7, 8)):
        if ref["binary32"](1 + arg * half_ulp) != 1 + expected * half_ulp:
            raise RuntimeError("ties to even")
    if ref["caine_limit"](4, 1, 1, 1) != Q(4, 3):
        raise RuntimeError("exact integer inputs")


SOURCE = (
    ("Q(volume, area)", "Q(area, volume)"),
    ("** exponent", "** (exponent + 1)"),
    ("thickness * (length + width)", "thickness * length"),
    ("36 * 4", "36 * 8"),
    ("KAPPA = Q(6, 5)", "KAPPA = Q(5, 4)"),
    ("Q(a, y - b)", "Q(a, y + b)"),
    ("beta * (vc + vr)", "beta * vc"),
    ("accepted=all(tests)", "accepted=any(tests)"),
    ("side * d * h", "side * d * h * 2"),
    ("Q(ends, 2 * side)", "Q(ends, side)"),
    ("(8 * u + 1)", "(8 * u + 2)"),
    ("(4 * v0 + v)", "(4 * v0 + v0)"),
    ("moduli[i] >= moduli", "moduli[i] > moduli"),
    ("(3, 4), (120, 100)", "(6, 5), (120, 100)"),
    ("power - 23", "power - 22"),
    ("word == 0x3f9c0088", "word == 0x3f9c0089"),
    ("passes=x >= limit", "passes=x > limit"),
    ("        x >= KAPPA,", "        x > KAPPA,"),
    ("x >= caine_limit(y)", "x > caine_limit(y)"),
    ("* vr >= Q(beta", "* vr > Q(beta"),
    ("first < mc,", "first <= mc,"),
    ("mc < neck,", "mc <= neck,"),
    ("neck < mr,", "neck <= mr,"),
    ("aspect == best,", "aspect >= best,"),
    ("aspect > best,", "aspect >= best,"),
    ("constant) >= target", "constant) > target"),
    ("m**3 < Q(volume", "m**3 <= Q(volume"),
    ("m >= Q(9, 10)", "m > Q(9, 10)"),
)


def sources(ref, report, folder):
    source = Path("oracle.py").read_text()
    path = folder / "changed.py"
    prefix = list(ref["fixtures"]())
    with Path("build/batch.bin").open("rb") as stream:
        stream.seek(12 + len(ref["LIMITS"]) * report["rows"] * 4)
        labels = struct.unpack(f"<{len(prefix)}I", stream.read(len(prefix) * 4))

    def probe(module):
        module["check"](module["records"](report))
        for row, label in zip(prefix, labels):
            module["require"](module["verdict"](row) == label, "wrong mask")

    probe(ref)
    for before, after in SOURCE:
        if source.count(before) != 1:
            raise RuntimeError(f"ambiguous replacement {before!r}")
        path.write_text(source.replace(before, after))
        mutant = runpy.run_path(str(path))
        try:
            probe(mutant)
        except mutant["Failure"]:
            continue
        raise RuntimeError(f"surviving reference mutation {before!r}")
    print(f"Killed {len(SOURCE)}/{len(SOURCE)} reference source mutations")


CHANGES = (
    ("batch", ("masks",), 937),
    ("batch", ("sha256",), "0" * 64),
    ("shape", ("plate_modulus",), "1/2"),
    ("shape", ("times", 1, "cube"), "21/5"),
    ("feeding", ("cases", "feed_deficit", "accepted"), True),
    ("feeding", ("cases", "boundary", "time_ratio"), "6/5"),
    ("cylinder", ("cases", 1, "optimum"), "1"),
    ("cylinder", ("cases", 0, "samples", 2, "extra_fraction"), "0"),
    ("direction", ("early_neck", "failed_edges"), []),
    ("direction", ("plateau", "times", 2), "2"),
    ("rounding", ("gap",), "0"),
    ("rounding", ("binary32", "common_word"), "0x3f9c0089"),
)


def certificates(ref, report, folder):
    pristine = ref["records"](report)
    manifest = Path("SHA256SUMS")
    with chdir(folder):
        Path("certificates").mkdir()
        for name, data in pristine.items():
            Path(name).write_bytes(data)
        ref["check"](pristine)

        def rejected(name):
            try:
                ref["check"](pristine)
            except ref["Failure"] as error:
                if str(error) != "content differs in " + name:
                    raise
                return
            raise RuntimeError("accepted altered " + name)

        for cert, keys, new in CHANGES:
            name = f"certificates/{cert}.json"
            obj = json.loads(pristine[name])
            target = obj
            for key in keys[:-1]:
                target = target[key]
            target[keys[-1]] = new
            changed = ref["encode"](obj)
            Path(name).write_bytes(changed)
            # Even a consistent replacement digest must fail semantic replay.
            current = {n: Path(n).read_bytes() for n in pristine if n.endswith(".json")}
            manifest.write_bytes(ref["manifest"](current))
            rejected(name)
            Path(name).write_bytes(pristine[name])
        manifest.write_bytes(pristine[str(manifest)][::-1])
        rejected(str(manifest))
    print(f"Killed {len(CHANGES)}/{len(CHANGES)} rehashed certificate changes "
          "and 1/1 manifest change")


if __name__ == "__main__":
    reference = runpy.run_path("oracle.py")
    summary = json.loads(Path("certificates/batch.json").read_bytes())
    boundaries(reference)
    with TemporaryDirectory(dir="build") as tmp:
        sources(reference, summary, Path(tmp))
        certificates(reference, summary, Path(tmp))
