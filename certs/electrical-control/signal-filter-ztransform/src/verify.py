"""Recompute a bounded catalog of exact certificates from its declared inputs."""

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if __package__:
    from . import obstructions, stability, structures
else:
    if __name__ == "__main__":
        sys.path.insert(0, str(ROOT / "src"))
    import obstructions
    import stability
    import structures

CATALOG = ROOT / "data" / "certificates.json"
MODULES = (stability, structures, obstructions)
KINDS = {
    "schur": stability, "tustin": stability, "noncausal": stability,
    "fir": structures, "parseval": structures, "alias": structures, "lattice": structures,
    "cycle": obstructions, "escape": obstructions,
}
MAX_BYTES = 1024 * 1024


def records():
    return [record for module in MODULES for record in module.records()]


def _object(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate key")
    return obj


def _reject_number(value):
    raise ValueError("floating-point and nonfinite numbers are forbidden")


def _integer(value):
    if value == "-0" or len(value) > 128:
        raise ValueError("noncanonical or oversized integer")
    return int(value)


def _depth(value, level=0):
    if level > 16:
        raise ValueError("excessive nesting")
    if type(value) is dict:
        value = value.values()
    elif type(value) is not list:
        return
    for item in value:
        _depth(item, level + 1)


def decode(raw):
    if len(raw) > MAX_BYTES:
        raise ValueError("oversized catalog")
    try:
        value = json.loads(raw.decode("ascii"), object_pairs_hook=_object,
                           parse_int=_integer, parse_float=_reject_number,
                           parse_constant=_reject_number)
        _depth(value)
        return value
    except RecursionError as exc:
        raise ValueError("excessive nesting") from exc


def verify_record(record):
    if type(record) is not dict or type(record.get("kind")) is not str:
        raise ValueError("missing kind")
    module = KINDS.get(record["kind"])
    if module is None:
        raise ValueError("unknown kind")
    if type(record.get("id")) is not str:
        raise ValueError("invalid id")
    module.verify(record)


def verify_catalog(raw):
    items = decode(raw)
    expected = records()
    if type(items) is not list or len(items) != len(expected):
        raise ValueError("wrong catalog size")
    for item, reference in zip(items, expected):
        verify_record(item)
        # Even a mathematically valid replacement must not silently change a case.
        if item != reference:
            raise ValueError("catalog mismatch at " + reference["id"])
    if len({r["id"] for r in items}) != len(items):
        raise ValueError("duplicate id")
    return items


def render(items):
    return (json.dumps(items, sort_keys=True, indent=2, allow_nan=False) + "\n").encode("ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", nargs="?", type=Path, default=CATALOG)
    parser.add_argument("--write", action="store_true", help="regenerate the catalog")
    args = parser.parse_args()
    try:
        if args.write:
            data = render(records())
            items = verify_catalog(data)
            args.file.write_bytes(data)
        else:
            with args.file.open("rb") as stream:
                items = verify_catalog(stream.read(MAX_BYTES + 1))
    except (ValueError, OSError) as exc:
        parser.error(str(exc))
    counts = Counter(r["kind"] for r in items)
    print("Verified", len(items), "records", " ".join(f"{k}={v}" for k, v in sorted(counts.items())))


if __name__ == "__main__":
    main()
