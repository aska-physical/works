"""Single-site source mutations. Only checked-in code and rules are executed."""

import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from verify import CATALOG, KINDS, MODULES


class Mutations(unittest.TestCase):
    def test_arithmetic_mutations(self):
        catalog = json.loads(CATALOG.read_bytes())
        checked = rejected = changed = 0
        for module in MODULES:
            source = Path(module.__file__)
            rules = Path(__file__).with_name(module.__name__ + ".mut")
            original = source.read_text(encoding="utf-8")
            baseline = [r for r in catalog if KINDS[r["kind"]] is module]
            self.assertEqual(module.records(), baseline)
            seen = set()
            for line, rule in enumerate(rules.read_text(encoding="utf-8").splitlines(), 1):
                checked += 1
                with self.subTest(module=module.__name__, line=line, rule=rule):
                    old, new = rule.split(" => ")
                    self.assertEqual(original.count(old), 1)
                    variant = original.replace(old, new)
                    self.assertNotEqual(variant, original)
                    self.assertNotIn(variant, seen)
                    seen.add(variant)
                    namespace = {"__name__": module.__name__, "__file__": str(source)}
                    exec(compile(variant, str(source), "exec"), namespace)
                    try:
                        items = namespace["records"]()
                    except ValueError:
                        rejected += 1
                    else:
                        self.assertNotEqual(items, baseline, "surviving source mutation")
                        changed += 1
        self.assertGreaterEqual(checked, 100)
        self.assertEqual(checked, rejected + changed)
        print(f"Mutations killed {rejected + changed}/{checked} ({rejected} rejected, {changed} changed answers)")


if __name__ == "__main__":
    unittest.main()
