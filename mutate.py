"""Test mathematical rejection separately from byte and hash checks."""

from fractions import Fraction as F
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
import verify


# Each edit must produce complete, changed documents and reach a semantic check.
EDITS = {
    "laws.py": (
        ("pair(5, 16)", "pair(5, 14)"),
        ("F(355, 113)", "F(22, 7)"),
        ("F(self.power) * self.efficiency", "F(self.power) / self.efficiency"),
        ("return self.net / self.speed", "return self.net * self.speed"),
        ("2 * self.conductivity * positive(distance)", "self.conductivity * positive(distance)"),
        ("self.net / (2 * self.conductivity * self.delta", "self.net / (4 * self.conductivity * self.delta"),
        ("rational(critical) - self.preheat", "rational(critical) + self.preheat"),
        ("self.delta(critical)**2 / self.heat", "self.delta(critical) / self.heat"),
        ("self.crossing_times_pi(500) -", "self.crossing_times_pi(500) +"),
        ("**2 / positive(limit)", "**2 * positive(limit)"),
        ('return "above"', 'return "below"'),
        ("positive(thickness)**2 /", "positive(thickness) /"),
        ("self.delta(critical)**3", "self.delta(critical)**2"),
        ("self.speed * self.hatch * self.layer", "self.speed * self.hatch"),
        ("self.power**2 / self.speed", "self.power / self.speed"),
        ("self.energy < positive", "self.energy <= positive"),
        ("positive(width) < self.hatch", "positive(width) <= self.hatch"),
        ("positive(depth) < self.layer", "positive(depth) <= self.layer"),
        ("self.enthalpy_squared > positive", "self.enthalpy_squared >= positive"),
        ("2 * positive(phi)**2", "positive(phi)**2"),
        ("positive(projected_gradient) * self.speed", "positive(projected_gradient) / self.speed"),
    ),
    "generate.py": (
        ("xi = -r", "xi = r"),
        ("rate / weld.rate_over_pi(800)", "rate / weld.rate_over_pi(650)"),
        ("bounds[1] <= 8", "bounds[1] <= 4"),
    ),
    "rounding.py": (
        ("2 * remainder > step.denominator", "2 * remainder < step.denominator"),
        ('d * i["wall_m"]', 'd / i["wall_m"]'),
        ('i["speed_mm_per_s"] *', 'i["speed_mm_per_s"] /'),
    ),
}


def rejected(documents, label):
    try:
        verify.verify(documents)
    except ValueError:
        return
    raise RuntimeError(f"surviving mutation in {label}")


def source_mutants(baseline):
    killed = 0
    with TemporaryDirectory() as temp:
        work = Path(temp)
        for filename in EDITS:
            shutil.copyfile(ROOT / filename, work / filename)
        flags = ["-I", "-B", "-W", "error"]
        if sys.flags.optimize:
            flags.append("-O")
        for filename, changes in EDITS.items():
            path = work / filename
            original = path.read_text(encoding="utf-8")
            for old, new in changes:
                if original.count(old) != 1:
                    raise ValueError(f"ambiguous edit {old}")
                path.write_text(original.replace(old, new), encoding="utf-8")
                subprocess.run([sys.executable, *flags, "generate.py", "--write"],
                               cwd=work, check=True, stdout=subprocess.DEVNULL)
                changed = {name: json.loads((work / "certificates" / name).read_bytes())
                           for name in baseline}
                if changed == baseline:
                    raise ValueError(f"ineffective edit {old}")
                rejected(changed, old)
                killed += 1
            path.write_text(original, encoding="utf-8")
    return killed


def corrupt(x, binary):
    if binary:
        return f"{int(x, 16) ^ 1:08x}"
    if type(x) is bool:
        return not x
    if type(x) is int:
        return x + 1
    try:
        return str(F(x) + 1)
    except ValueError:
        return x + "!"


def field_mutants(documents, node, label):
    """Alter each leaf in turn, including every binary32 word's last bit."""
    killed = 0
    for key in list(node) if type(node) is dict else range(len(node)):
        value = node[key]
        if type(value) in (dict, list):
            killed += field_mutants(documents, value, key)
        else:
            node[key] = corrupt(value, label in ("words", "pi_words"))
            rejected(documents, key)
            node[key] = value
            killed += 1
    return killed


def main():
    documents = verify.load()
    verify.verify(documents)
    changed = source_mutants(documents)
    fields = field_mutants(documents, documents, "")
    verify.verify(documents)
    total = changed + fields
    print(f"Python mutations killed {total}/{total} (100%), {changed} source, {fields} fields")


if __name__ == "__main__":
    main()
