"""Closed inventory and byte format shared by generation and verification."""

from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import re

from clt import require

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "certificates"
MANIFEST = ROOT / "SHA256SUMS"
THEOREMS = (
    "ply_rotation_and_integration", "laminate_stability", "mirror_symmetry",
    "quasi_isotropic_membrane", "cross_ply_saddle", "tsai_wu_ellipsoid",
    "first_ply_failure",
)
COUNTEREXAMPLES = (
    "unstable_orthotropy", "stacking_order", "matched_expansion", "thermal_mismatch",
    "tsai_wu_singular", "tsai_wu_indefinite", "maximum_stress_box", "binary32_drift",
)
PATHS = {name: DATA / family / (name + ".json")
         for family, names in (("theorems", THEOREMS), ("counterexamples", COUNTEREXAMPLES))
         for name in names}


def convert(value, writing):
    if type(value) is dict:
        return {key: convert(v, writing) for key, v in value.items()}
    if type(value) is list:
        return [convert(v, writing) for v in value]
    if type(value) is int:
        return value
    if writing and type(value) is Fraction:
        return f"{value.numerator}/{value.denominator}"
    if not writing and type(value) is str:
        require(re.fullmatch(r"-?[0-9]+/[1-9][0-9]*", value), "invalid rational")
        return Fraction(value)
    raise ValueError("expected integer or rational leaf")


def encode(record):
    text = json.dumps(convert(record, True), sort_keys=True, indent=2, allow_nan=False)
    return (text + "\n").encode("ascii")


def reject(token):
    raise ValueError(f"non-integral JSON number {token}")


def decode(raw):
    obj = json.loads(raw.decode("ascii"), parse_float=reject, parse_constant=reject)
    record = convert(obj, False)
    # Also rejects duplicate keys, unreduced fractions and non-canonical whitespace.
    require(raw == encode(record), "non-canonical certificate")
    return record


def manifest(files):
    return "".join(f"{sha256(files[p]).hexdigest()}  {p.relative_to(ROOT).as_posix()}\n"
                   for p in sorted(files)).encode("ascii")


def check_paths(writing=False):
    for directory in {DATA} | {p.parent for p in PATHS.values()}:
        require(not directory.is_symlink() and
                (directory.is_dir() or (writing and not directory.exists())), "bad directory")
    for path in [MANIFEST, *PATHS.values()]:
        require(not path.is_symlink() and
                (path.is_file() or (writing and not path.exists())), "bad evidence path")


def stored():
    check_paths()
    expected = set(PATHS.values())
    entries = set(DATA.rglob("*"))
    require(entries == expected | {p.parent for p in expected}, "certificate inventory")
    files = {p: p.read_bytes() for p in expected}
    require(MANIFEST.read_bytes() == manifest(files),
            "SHA256SUMS mismatch")
    return files
