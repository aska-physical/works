"""Reject every single-leaf substitution and structural edits to the catalogue."""

import io
import json
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from elasticerts.native import Native
from elasticerts.records import CORPUS, encode, replay, verify


def substitutions(record, obj):
    """Change each scalar separately, retaining valid JSON and canonical layout."""
    keys = obj.keys() if isinstance(obj, dict) else range(len(obj))
    for k in keys:
        old = obj[k]
        if isinstance(old, (dict, list)):
            yield from substitutions(record, old)
            continue
        if type(old) is bool:
            obj[k] = not old
        elif type(old) is int:
            obj[k] = old ^ 1
        elif "/" in old:
            numerator, den = old.split("/")
            obj[k] = f"{int(numerator)+int(den)}/{den}"
        else:
            obj[k] = old + "?"
        yield encode(record)
        obj[k] = old


def alterations(rows):
    joined = b"".join(rows)
    yield "structure", joined[:-1]
    yield "structure", joined + b"\0"
    yield "structure", b"\xef\xbb\xbf" + joined
    yield "structure", joined.replace(b"\n", b"\r\n")
    yield "structure", b"{" + b"x" * 1000000
    for i, row in enumerate(rows):
        before, after = b"".join(rows[:i]), b"".join(rows[i+1:])
        obj = json.loads(row)
        kind = obj["kind"]
        for altered in substitutions(obj, obj):
            yield kind, before + altered + after
        yield "structure", before + after
        yield "structure", before + row + row + after
        yield "structure", before + b'{"proof":0,' + row[1:] + after
        yield "structure", before + row.replace(b'"proof":', b'"extra":null,"proof":') + after
        if i:
            yield "structure", b"".join(rows[:i-1]) + row + rows[i-1] + after


def main():
    rows = tuple(replay(Native()))
    with CORPUS.open("rb") as stream:
        verify(stream, rows)
    counts = Counter()
    seen = set()
    for kind, data in alterations(rows):
        key = sha256(data).digest()
        if key in seen:
            raise RuntimeError("duplicate corruption")
        seen.add(key)
        try:
            verify(io.BytesIO(data), rows)
        except ValueError:
            counts[kind] += 1
        else:
            raise SystemExit(f"accepted {kind} corruption {key.hex()}")
    if counts.total() < 500:
        raise SystemExit("too few corruptions")
    print(f"rejected {counts.total()}/{len(seen)} corruptions", dict(counts))


if __name__ == "__main__":
    main()
