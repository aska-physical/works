"""Generate and check the complete set of canonical certificate files."""

import argparse
import ast
import hashlib
import json
import runpy
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DOMAINS = ("optics", "patterns", "imaging")


def proof(path):
    # Isolated execution by explicit path. No search for modules in the
    # caller's working directory, even when the package is uninstalled.
    tree = ast.parse(path.read_bytes(), filename=path.name)
    for node in ast.walk(tree):
        if ((isinstance(node, ast.Constant) and type(node.value) in (float, complex))
                or (isinstance(node, ast.Name) and node.id in ("float", "complex"))
                or isinstance(node, ast.Assert)):
            raise ValueError(f"non-exact or optional proof step in {path.name}")
    return runpy.run_path(str(path))


def exact_tree(value):
    if type(value) is list:
        for element in value:
            exact_tree(element)
    elif type(value) is dict:
        for key, element in value.items():
            if type(key) is not str:
                raise ValueError("non-string key")
            exact_tree(element)
    elif type(value) not in (int, str):
        raise ValueError("expected an integer or string")


def reject_number(token):
    raise ValueError(f"non-integral JSON number {token}")


def encode(rows):
    exact_tree(rows)
    return (json.dumps(rows, sort_keys=True, ensure_ascii=False, indent=2) + "\n").encode()


def load(data):
    rows = json.loads(data, parse_float=reject_number, parse_constant=reject_number)
    if encode(rows) != data:
        raise ValueError("non-canonical encoding or duplicate field")
    return rows


def build(write=False):
    generated = {}
    claims = {}
    for domain in DOMAINS:
        module = proof(ROOT / "proofs" / f"{domain}.py")
        path = ROOT / "data" / f"{domain}.json"
        new = encode(module["generate"]())
        # The mathematics is checked on the stored certificates themselves.
        rows = load(new if write else path.read_bytes())
        module["verify"](rows)
        if encode(rows) != new:
            raise ValueError(f"regeneration mismatch for {path.name}")
        for row in rows:
            if (set(row) != {"name", "kind", "data"} or row["name"] in claims
                    or row["kind"] not in ("theorem", "counterexample")):
                raise ValueError("invalid or repeated claim")
            claims[row["name"]] = row["kind"]
        generated[path] = new

    manifest = "".join(f"{hashlib.sha256(content).hexdigest()}  {path.relative_to(ROOT)}\n"
                       for path, content in sorted(generated.items()))
    generated[ROOT / "SHA256SUMS"] = manifest.encode()
    directory = ROOT / "data"
    if write:
        directory.mkdir(exist_ok=True)
        for path, content in generated.items():
            path.write_bytes(content)
    if set(directory.iterdir()) != {p for p in generated if p.parent == directory}:
        raise ValueError("unexpected file or missing domain in data")
    for path, content in generated.items():
        if path.read_bytes() != content:
            raise ValueError(f"byte mismatch for {path.name}")
    counts = Counter(claims.values())
    print(f"{counts['theorem']} theorems, {counts['counterexample']} counterexamples, "
          f"{len(DOMAINS)} datasets and SHA256SUMS byte-exact")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="rewrite the verified data and manifest")
    build(parser.parse_args().write)
