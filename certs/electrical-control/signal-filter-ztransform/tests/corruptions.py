"""Adversarial edits to certificate inputs, claims, structure and wire format."""

from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from verify import CATALOG, MAX_BYTES, decode, render, verify_catalog, verify_record


def scalars(value, path=()):
    if isinstance(value, dict):
        for key, child in value.items():
            yield from scalars(child, path + (key,))
    elif isinstance(value, list):
        for i, child in enumerate(value):
            yield from scalars(child, path + (i,))
    elif path != ("id",):
        yield path, value


def damage(value):
    if type(value) is int:
        return value + 1
    try:
        rational = Q(value)
    except ValueError:
        return "stable" if value != "stable" else "unstable"
    return str(rational + Q(1, rational.denominator))


def corruptions(record):
    for key in record:
        yield "remove " + key, {k: v for k, v in record.items() if k != key}
    yield "extra field", {**record, "trusted": True}
    # Spread single-scalar edits across nested arrays, including late rows.
    leaves = list(scalars(record))
    count = min(32, len(leaves))
    for i in range(count):
        path, value = leaves[i * (len(leaves) - 1) // (count - 1)]
        result = deepcopy(record)
        node = result
        for key in path[:-1]:
            node = node[key]
        node[path[-1]] = damage(value)
        yield path, result


class Corruptions(unittest.TestCase):
    def test_records(self):
        records = decode(CATALOG.read_bytes())
        seen = set()
        attempts = 0
        for record in records:
            verify_record(record)
            for label, item in corruptions(record):
                attempts += 1
                with self.subTest(record=record["id"], change=label):
                    raw = render(item)
                    self.assertNotIn(raw, seen)
                    with self.assertRaises(ValueError):
                        verify_record(decode(raw))
                    seen.add(raw)
        self.assertGreaterEqual(attempts, 500)
        self.assertEqual(len(seen), attempts)
        print(f"Corrupt records rejected {len(seen)}/{attempts}")

    def test_malformed_input(self):
        bad = (b'{"a":0,"a":0}', b'[{"a":{"x":1,"x":2}}]', b"1.0", b"Infinity",
               b"-Infinity", b"NaN", b"2e3", b"", b"{", b"[] []", b"\xff",
               b"-0", b"9" * 129, b"[" * 2000 + b"]" * 2000, b" " * (MAX_BYTES + 1))
        for raw in bad:
            with self.assertRaises(ValueError):
                decode(raw)

    def test_manifest_order_and_coverage(self):
        raw = CATALOG.read_bytes()
        items = verify_catalog(raw)
        self.assertEqual(render(items), raw)
        shuffled = [items[1], items[0]] + items[2:]
        duplicate = [items[1]] + items[1:]
        renamed = [{**items[0], "id": "renamed"}] + items[1:]
        for data in (shuffled, duplicate, renamed, items[:-1], items + items[:1], {}, None):
            with self.assertRaises(ValueError):
                verify_catalog(render(data))


if __name__ == "__main__":
    unittest.main()
