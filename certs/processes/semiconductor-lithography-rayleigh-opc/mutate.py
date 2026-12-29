"""Test the mathematical checkers without using byte comparisons or hashes."""

import runpy
import tempfile
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parent

# Each change must yield a complete set of claims. Only rejection by the
# original verifier at the intended mathematical check counts as detection.
FAULTS = {
    "optics": (
        ("[-2, 1]", "[-1, 1]", "resolution elimination"),
        ("k2 * wave / aperture**2", "k2 * wave / aperture", "Rayleigh equations"),
        ("[0, 1, 1, 0, 0, 0, 0]", "[0, 0, 1, 0, 0, 0, 0]", "pupil bound"),
        ("g > 2*b", "g >= 2*b", "strict support boundary"),
        ("g / (2*b)", "g / b", "pupil overlap"),
        ("required_sine=str(sine)", "required_sine=str(sine*n)", "Snell invariant"),
    ),
    "patterns": (
        ("2 * power[2]", "power[2]", "phase-mask spectrum or contrast mismatch"),
        ("< spacing * spacing", "<= spacing * spacing", "incorrect conflict graph"),
        ("x + width + thickness", "x + width + thickness + 1", "spacers miss target lines"),
        ("[x, y, 1, v]", "[x, y, 2, v]", "stitch changed the design"),
    ),
    "imaging": (
        ("+= u * v", "+= u + v", "incorrect bar convolution"),
        ("_bar(True)", "_bar(False)", "unexpected bar geometry"),
        ("_profile(5)", "_profile(3)", "line geometry or printed width mismatch"),
        ("and m % 2", "and not m % 2", "expected a one-cell displacement at each edge"),
    ),
}


def leaves(tree):
    if type(tree) is dict:
        items = tree.items()
    else:
        items = enumerate(tree)
    for key, value in items:
        if type(value) in (list, dict):
            yield from leaves(value)
        else:
            yield tree, key, value


def perturb(value):
    if type(value) is int:
        return value + 1
    if set(value) <= {"#", "."}:
        return ("#" if value[0] == "." else ".") + value[1:]
    try:
        return str(Fraction(value) + 1)
    except ValueError:
        return value + "!"


def reject(verify, rows, where, expected=None):
    try:
        verify(rows)
    except ValueError as error:
        if expected is not None and str(error) != expected:
            raise ValueError(f"wrong diagnosis for {where}") from error
        return
    raise ValueError(f"undetected mutation in {where}")


def test(domain, work):
    path = ROOT / "proofs" / f"{domain}.py"
    module = runpy.run_path(str(path))
    verify = module["verify"]
    rows = module["generate"]()
    verify(rows)
    count = 0
    for parent, key, old in leaves(rows):
        parent[key] = perturb(old)
        reject(verify, rows, f"{domain} field {key} originally {old!r}")
        parent[key] = old
        count += 1
    verify(rows)
    text = path.read_text(encoding="utf-8")
    for before, after, reason in FAULTS[domain]:
        if text.count(before) != 1:
            raise ValueError(f"ambiguous mutation site in {domain} for {before!r}")
        mutant = work / path.name
        mutant.write_text(text.replace(before, after), encoding="utf-8")
        altered = runpy.run_path(str(mutant))["generate"]()
        reject(verify, altered, f"{domain} formula {before!r}", reason)
    return count


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as directory:
        fields = sum(test(domain, Path(directory)) for domain in FAULTS)
    sources = sum(map(len, FAULTS.values()))
    print(f"Python mutations killed {fields}/{fields} values and {sources}/{sources} formulas")
