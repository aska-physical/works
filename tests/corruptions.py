"""Adversarial checks on the canonical certificate stream and its framing."""

import sys
from collections import Counter
from fractions import Fraction
from io import BytesIO
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from src.certificates import DATA, line, records, verify


def changed(value):
    """One changed scalar at each possible depth, preserving container shapes."""
    if isinstance(value, (list, dict)):
        for key in range(len(value)) if isinstance(value, list) else value:
            for child in changed(value[key]):
                out = value.copy()
                out[key] = child
                yield out
    elif type(value) is int:
        yield value + 1
    else:
        try:
            yield str(Fraction(value) + 1)
        except ValueError:
            yield value + "!"


def candidates(rec):
    raw = line(rec)
    for other in changed(rec):
        yield "scalar", line(other)
    for key in rec:
        yield "missing", line({k: v for k, v in rec.items() if k != key})
    yield "extra", line(dict(rec, extra=0))
    yield "type", line(dict(rec, id=True))
    yield "duplicate_key", b'{"kind":null,' + raw[1:]
    yield "nonfinite", b'{"bad":NaN,' + raw[1:]
    yield "encoding", raw.replace(b'"id"', b'"\xff"', 1)
    yield "framing", raw[:-1]
    yield "framing", raw[:-2] + b"\n"
    yield "framing", raw.replace(b"\n", b"\r\n")
    if rec["kind"] == "regular":
        for invalid in ("0/0", "01", "1.0", "2/2", 1, None, []):
            yield "fraction", line(dict(rec, w2=invalid))


def reject(raw, expected, label):
    try:
        verify(BytesIO(raw), expected)
    except ValueError:
        return
    raise RuntimeError(f"accepted corruption {label}")


def main():
    rows = list(records())
    original = DATA.read_bytes()
    verify(BytesIO(original), rows)
    counts = Counter()
    for rec in rows:
        good = line(rec)
        verify(BytesIO(good), [rec])
        seen = {good}
        for label, raw in candidates(rec):
            if raw in seen:
                raise RuntimeError(f"repeated corruption {label} of {rec['id']}")
            seen.add(raw)
            reject(raw, [rec], label)
            counts[label] += 1

    first, last = line(rows[0]), line(rows[-1])
    for damaged in (b"", first + original, original[len(first):], original[:-len(last)],
                    original + b"\x00", original + last, original[::-1],
                    last + original[len(first):-len(last)] + first, b"0" * 65536 + original):
        reject(damaged, rows, "stream")
        counts["stream"] += 1

    total = sum(counts.values())
    if total < 500:
        raise RuntimeError("insufficient corruption coverage")
    print(f"corruptions={total} rejected={total} accepted=0", dict(sorted(counts.items())))


if __name__ == "__main__":
    main()
