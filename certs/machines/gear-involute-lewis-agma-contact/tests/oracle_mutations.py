"""Reject each changed leaf and exercise real changes to the arithmetic."""

from fractions import Fraction
from importlib.util import module_from_spec, spec_from_file_location
import json
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import batch
import geometry
import loads
import verify


EDITS = {
    "geometry": (
        ("r*cosine for r in pitch", "r*cosine**2 for r in pitch"),
        ("sum(base)/c, pitch", "sum(base)*c, pitch"),
        ("b/sum(base) for b in base", "b/centre for b in base"),
        ("a + b - span", "a + b + span"),
        ("p*module*cosine for p in pi", "p*module for p in pi"),
        ("previous + 1", "previous"),
        ("1 - 12*sine**2/2", "1 - 12*sine/2"),
        ("16*al - 4*bh", "16*al + 4*bh"),
        ("path[0] > base_pitch[1]", "path[0] < base_pitch[1]"),
        ("w1*b1 + w2*b2", "w1*b1 - w2*b2"),
    ),
    "loads": (
        ("w / (b * m * y)", "w / (b * m * j)"),
        ("w * k / (b * m * j)", "w / (b * m * j)"),
        ("(u + 1) / u * 2", "(u - 1) / u * 2"),
        ("round(x * Q(2)**", "int(x * Q(2)**"),
        ("wc - Q(s, p)", "wc + Q(s, p)"),
        ("(s + r) % n == 0", "(s - r) % n == 0"),
        ("[s, r, -s - r]", "[s, r, -s + r]"),
        ("require(sum(powers) == 0", "require(sum(powers) >= 0"),
        ("Q(s * ws + r * wr,", "Q(s * ws - r * wr,"),
    ),
    "batch": (
        ("c == COSINE/expansion", "c == COSINE*expansion"),
        ("lo / pitch[1] >= 1", "lo / pitch[1] <= 1"),
        ("shift >= boundary", "shift > boundary"),
        ("4*h2 <= h_limit", "2*h2 <= h_limit"),
        ("exact < 1 < rounded", "rounded < 1 < exact"),
        ("F(sun+ring, count)", "F(sun-ring, count)"),
        ("ts*ws + tr*wr", "ts*ws - tr*wr"),
        ("d*d > 5*a*a", "d*d > 4*a*a"),
    ),
}


def leaf_edits(container, path=()):
    for key in range(len(container)) if isinstance(container, list) else container:
        value = container[key]
        place = path + (key,)
        if isinstance(value, (list, dict)):
            yield from leaf_edits(value, place)
        else:
            if type(value) is bool:
                replacement = not value
            elif type(value) is int:
                replacement = value + 1
            elif "words" in path or key == "sha256":
                replacement = f"{int(value, 16) ^ 1:0{len(value)}x}"
            else:
                replacement = str(Fraction(value) + 1)
            container[key] = replacement
            yield place
            container[key] = value


def rejected(name, payload, original):
    try:
        verify.check_document(name, payload, original)
    except ValueError:
        return True
    return False


def evidence():
    documents = {}
    leaves = 0
    invalid = 0
    for name in EDITS:
        raw = (ROOT / "certificates" / (name + ".json")).read_bytes()
        documents[name] = raw
        verify.check_document(name, raw, raw)
        obj = json.loads(raw)
        for place in leaf_edits(obj):
            if not rejected(name, verify.encode(obj), raw):
                raise RuntimeError(f"surviving evidence mutation {name} {place}")
            leaves += 1
        if verify.encode(obj) != raw:
            raise RuntimeError("mutation restoration failed")
        # An extra field, a duplicate key, a truncation and non-canonical whitespace.
        key = next(iter(obj))
        duplicate = ('{' + json.dumps(key) + ':null,').encode() + raw[1:]
        for bad in (verify.encode(dict(obj, extra=0)), duplicate, raw[:-3], raw + b" "):
            if not rejected(name, bad, raw):
                raise RuntimeError("accepted malformed document " + name)
            invalid += 1
    correct = verify.manifest(documents)
    verify.check_manifest((ROOT / "SHA256SUMS").read_bytes(), documents)
    for bad in (correct[1:], correct[::-1], correct + b"\n"):
        try:
            verify.check_manifest(bad, documents)
        except ValueError:
            invalid += 1
        else:
            raise RuntimeError("accepted malformed manifest")
    return leaves, invalid


def sample(module):
    # Compare the mutated definitions with the verified oracle on the same rows.
    module._check_chords()
    g = geometry.build()
    tables = module._clearances(g)
    safety = {f: module._safety(f, loads) for f in range(3187600, 3187701)}
    tips = {z: module._floor_tip(z) for z in range(8, 73)}
    pitch = Fraction(4825, 1664), Fraction(4826, 1664)
    rows = batch._rows()
    return [module._mask(next(rows), tables, safety, tips, pitch) for _ in range(256)]


def source_edits(directory):
    reference = sample(batch)
    killed = 0
    for name, edits in EDITS.items():
        original = (ROOT / (name + ".py")).read_text()
        for old, new in edits:
            if original.count(old) != 1 or old == new:
                raise ValueError("ambiguous mutation " + old)
            path = directory / f"case_{killed}.py"
            path.write_text(original.replace(old, new))
            spec = spec_from_file_location(path.stem, path)
            module = module_from_spec(spec)
            spec.loader.exec_module(module)
            try:
                if name == "batch":
                    changed = sample(module) != reference
                else:
                    data = module.build()
                    module.verify(data)
                    module.invalid_tests()
                    changed = False
            except ValueError:
                changed = True
            except RuntimeError as problem:
                if not str(problem).startswith("accepted "):
                    raise
                changed = True
            if not changed:
                raise RuntimeError(f"surviving source mutation in {name}, {old} -> {new}")
            killed += 1
    return killed


if __name__ == "__main__":
    leaves, invalid = evidence()
    with tempfile.TemporaryDirectory() as tmp:
        killed = source_edits(Path(tmp))
    print(f"Python mutations killed {killed}/{sum(map(len, EDITS.values()))} source, "
          f"{leaves}/{leaves} certificate leaves, {invalid} invalid files rejected")
