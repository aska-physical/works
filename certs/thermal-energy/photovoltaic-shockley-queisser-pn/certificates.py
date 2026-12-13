"""Regenerate the exact certificates, verify their mathematics and check every byte."""

import argparse
import ast
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import runpy

ROOT = Path(__file__).resolve().parent
DOMAINS = ("diode", "optics", "precision")


def checked_source(path):
    """Catch accidental inexact literals and checks lost in optimised mode."""
    tree = ast.parse(path.read_bytes(), filename=path.name)
    for node in ast.walk(tree):
        if (isinstance(node, ast.Assert)
                or isinstance(node, ast.Constant) and type(node.value) in (float, complex)
                or isinstance(node, ast.Name) and node.id in ("float", "complex")):
            raise ValueError(f"optional check or inexact arithmetic in {path.name}:{node.lineno}")
    return runpy.run_path(str(path))


def normalise(value):
    if type(value) is Fraction:
        return f"{value.numerator}/{value.denominator}"
    if type(value) in (int, str):
        return value
    if type(value) is list:
        return [normalise(v) for v in value]
    if type(value) is dict and all(type(k) is str for k in value):
        return {k: normalise(v) for k, v in value.items()}
    raise ValueError(f"unsupported certificate value of type {type(value).__name__}")


def serialise(value):
    text = json.dumps(normalise(value), indent=2, sort_keys=True, ensure_ascii=False)
    return (text + "\n").encode("utf-8")


def invalid_number(token):
    raise ValueError(f"inexact number {token}")


def parse(raw):
    value = json.loads(raw.decode("utf-8"), parse_float=invalid_number,
                       parse_constant=invalid_number)
    if serialise(value) != raw:
        raise ValueError("non-canonical document or duplicate key")
    return value


def check(write=False):
    files = {}
    plot = checked_source(ROOT / "plot.py")
    theorems, examples = [], []
    for name in DOMAINS:
        proof = checked_source(ROOT / (name + ".py"))
        path = ROOT / "certificates" / (name + ".json")
        claims = {"theorems": list(proof["THEOREMS"]),
                  "counterexamples": list(proof["COUNTEREXAMPLES"])}
        generated = serialise({**claims, "data": proof["generate"]()})
        raw = generated if write else path.read_bytes()
        document = parse(raw)
        data = document.pop("data")
        if document != claims:
            raise ValueError(f"incorrect claim list in {name}")
        proof["verify"](data)
        files[path] = generated
        if name == "diode":
            files[ROOT / "docs" / "power.svg"] = plot["render"](data)
        theorems.extend(claims["theorems"])
        examples.extend(claims["counterexamples"])

    names = theorems + examples
    if len(set(names)) != len(names) or not all(names):
        raise ValueError("empty or duplicate claim")
    manifest = "".join(f"{sha256(raw).hexdigest()}  {path.relative_to(ROOT).as_posix()}\n"
                       for path, raw in sorted(files.items()))
    directory = ROOT / "certificates"
    if write:
        directory.mkdir(exist_ok=True)
        for path, raw in files.items():
            path.write_bytes(raw)
        (ROOT / "SHA256SUMS").write_bytes(manifest.encode("ascii"))
    if set(directory.iterdir()) != {p for p in files if p.parent == directory}:
        raise ValueError("unexpected certificate file set")
    for path, raw in files.items():
        if path.read_bytes() != raw:
            raise ValueError(f"{path.name} differs from regeneration")
    if (ROOT / "SHA256SUMS").read_bytes() != manifest.encode("ascii"):
        raise ValueError("SHA256SUMS differs from regeneration")
    print(f"{len(theorems)} theorems, {len(examples)} counterexamples. "
          "Certificates and SHA256SUMS match byte for byte.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true",
                        help="replace the certificates and manifest after verification")
    check(parser.parse_args().write)
