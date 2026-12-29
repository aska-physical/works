"""Test mathematical rejection independently of hashes or byte regeneration."""

from fractions import Fraction
from pathlib import Path
import runpy
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
archive = runpy.run_path(str(ROOT / "certificates.py"))

# Each substitution must produce a complete document which reaches the
# specified mathematical check in the unmodified verifier.
FAULTS = {
    "diode": (
        ("current * series", "current + series", "junction voltage"),
        ("2**k - 1", "2**k + 1", "illuminated current balance"),
        ("ff = peak[\"power\"] / box", "ff = peak[\"power\"] * box", "fill factor"),
        ("nominal, damaged = _peak(r), _peak(10 * r)",
         "nominal, damaged = _peak(r), _peak(9 * r)", "junction voltage"),
        ("4 * (r + shunt)", "4 * shunt", "power bound"),
    ),
    "optics": (
        ("if energy < gap:", "if energy <= gap:", "absorption edge"),
        ("heat += (energy - gap) * flux", "heat += energy * flux", "power split"),
        ("bottom <= energy < top", "bottom <= energy <= top", "filtered currents"),
        ("common = min(jt, jb)", "common = max(jt, jb)", "binding current limit"),
        ("gain=independent - series", "gain=series - independent", "independent extraction"),
        ("short_current + drop / volts_per_milliamp", "short_current", "bypass threshold"),
        ("diode_heat=drop * bypass", "diode_heat=drop * cell", "heat split"),
    ),
    "precision": (
        ("if 2 * r > scaled.denominator", "if 2 * r < scaled.denominator",
         "outside rounding interval"),
        ("decode(dark) * factor", "decode(dark) * (factor + 1)", "outside rounding interval"),
        ("decode(light) - decode(loss)", "decode(light) + decode(loss)",
         "outside rounding interval"),
        ("DARK * (2**k - 1)", "DARK * k", "integer current balance"),
    ),
}


def reject(verify, changed, label, diagnostic=None):
    try:
        verify(changed)
    except ValueError as error:
        if diagnostic is not None and str(error) != diagnostic:
            raise ValueError(f"{label} reached the wrong check") from error
    else:
        raise ValueError(f"mutation survived: {label}")


def formula_tests(path, directory, verify, original):
    text = path.read_text(encoding="utf-8")
    for before, after, diagnostic in FAULTS[path.stem]:
        if text.count(before) != 1:
            raise ValueError(f"expected one occurrence of {before!r}")
        edited = directory / path.name
        edited.write_text(text.replace(before, after), encoding="utf-8")
        generator = archive["checked_source"](edited)["generate"]
        altered = archive["normalise"](generator())
        if altered == original:
            raise ValueError(f"unexercised formula {before!r}")
        reject(verify, altered, before, diagnostic)


def perturb_fields(data, verify):
    """Change every measured or derived value separately, preserving its type."""
    count = 0
    for key in data if type(data) is dict else range(len(data)):
        old = data[key]
        if type(old) in (dict, list):
            count += perturb_fields(old, verify)
            continue
        if type(old) is int:
            data[key] += 1
        else:
            value = Fraction(old) + 1
            data[key] = f"{value.numerator}/{value.denominator}"
        verify(key, old)
        data[key] = old
        count += 1
    return count


def check_domain(name, directory):
    path = ROOT / f"{name}.py"
    module = archive["checked_source"](path)
    verify = module["verify"]
    raw = (ROOT / "certificates" / f"{name}.json").read_bytes()
    data = archive["parse"](raw)["data"]
    verify(data)
    formula_tests(path, directory, verify, data)
    labels = set()
    for label, changed in module["mutations"](data):
        if changed == data or label in labels:
            raise ValueError(f"invalid challenge: {label}")
        labels.add(label)
        reject(verify, changed, label)
    fields = perturb_fields(data, lambda key, old: reject(verify, data, f"{key}={old}"))
    verify(data)
    print(f"{name}: {len(FAULTS[name])} formula, {len(labels)} targeted, {fields} field tests")
    return len(FAULTS[name]) + len(labels) + fields


def main():
    if set(FAULTS) != set(archive["DOMAINS"]):
        raise ValueError("missing mutation suite")
    with TemporaryDirectory() as temp:
        total = sum(check_domain(name, Path(temp)) for name in FAULTS)
    print(f"Python mutations killed: {total}/{total} (100%)")


if __name__ == "__main__":
    main()
