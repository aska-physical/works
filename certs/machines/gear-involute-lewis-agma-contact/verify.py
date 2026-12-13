"""Build and check the three canonical documents, optionally exporting a table."""

from hashlib import sha256
import json
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import batch
import geometry
import loads


def encode(obj):
    return (json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n").encode("ascii")


def check_document(name, raw, expected):
    # Decode and check the actual evidence before comparing its serialisation.
    data = json.loads(raw)
    if name == "geometry":
        geometry.verify(data)
    elif name == "loads":
        loads.verify(data)
    elif name != "batch":
        raise ValueError("unknown certificate")
    if raw != expected:
        raise ValueError(f"{name} differs from canonical regeneration")


def check_manifest(raw, documents):
    if raw != manifest(documents):
        raise ValueError("SHA256SUMS differs from regeneration")


def manifest(documents):
    return "".join(f"{sha256(documents[name]).hexdigest()}  certificates/{name}.json\n"
                   for name in sorted(documents)).encode("ascii")


def main(args):
    if args not in ([], ["--write"]) and not (len(args) == 2 and args[0] == "--tables"):
        raise SystemExit("usage: verify.py [--write | --tables DIRECTORY]")
    g, l = geometry.build(), loads.build()
    geometry.verify(g)
    loads.verify(l)
    negatives = geometry.invalid_tests() + loads.invalid_tests()
    summary, table, edges = batch.build(g, loads)
    documents = {"geometry": encode(g), "loads": encode(l), "batch": encode(summary)}
    directory = ROOT / "certificates"
    if args == ["--write"]:
        directory.mkdir(exist_ok=True)
        for name, raw in documents.items():
            (directory / (name + ".json")).write_bytes(raw)
        (ROOT / "SHA256SUMS").write_bytes(manifest(documents))
    if {p.name for p in directory.iterdir()} != {k + ".json" for k in documents}:
        raise ValueError("certificate file set")
    for name, raw in documents.items():
        check_document(name, (directory / (name + ".json")).read_bytes(), raw)
    check_manifest((ROOT / "SHA256SUMS").read_bytes(), documents)
    if args and args[0] == "--tables":
        output = Path(args[1])
        output.mkdir(exist_ok=True)
        (output / "table.bin").write_bytes(table)
        (output / "edges.bin").write_bytes(edges)
    print(f"Exact regeneration matched {len(documents)} certificates and SHA256SUMS, "
          f"{negatives} invalid fixtures rejected, {sum(x['rows'] for x in summary.values())} batch rows")


if __name__ == "__main__":
    main(sys.argv[1:])
