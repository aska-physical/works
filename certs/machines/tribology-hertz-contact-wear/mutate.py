"""Exercise mathematical verifiers without the digest or regeneration checks."""

from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
from verify import CHECK, read


# Each mutant must produce a complete changed certificate. A crash, invalid
# syntax, missing target or equivalent substitution fails the test.
CHANGES = (
    ("contact", "mechanics", "1 - nu**2", "1 + nu**2"),
    ("contact", "mechanics", "-r2 <= r1", "-r2 == r1"),
    ("contact", "mechanics", "1 / r1 + 1 / r2", "1 / r1 - 1 / r2"),
    ("contact", "mechanics", "3 * f * r", "2 * f * r"),
    ("contact", "mechanics", "a3**2 / r**3", "a3**2 / r**2"),
    ("contact", "mechanics", "(3 * f / 2)**3", "f**3"),
    ("contact", "mechanics", "w = f / length", "w = f"),
    ("contact", "mechanics", "4 * w**2 / width", "3 * w**2 / width"),
    ("contact", "evidence", "(-2, a3)", "(-1, a3)"),
    ("service", "mechanics", "k * w * s / h", "k * w * s * h"),
    ("service", "mechanics", "k * (w / area)", "k * w"),
    ("service", "mechanics", "eta * n / p", "eta * n * p"),
    ("service", "mechanics", "h**2 < roughness", "h**2 <= roughness"),
    ("service", "mechanics", "h**2 < 9 * roughness", "h**2 <= 9 * roughness"),
    ("service", "mechanics", "regime, h > 0", "regime, h >= 0"),
    ("service", "mechanics", "(c / p)**3", "(c / p)**2"),
    ("service", "mechanics", "(c / p)**10", "(c / p)**9"),
    ("shear", "shear", "9 - 2*v", "9 + 2*v"),
    ("shear", "shear", "1 - t*x", "1 + t*x"),
    ("shear", "shear", "3*t/d**2", "3*t/d"),
    ("shear", "shear", "31002051", "31002049"),
    ("binary32", "binary32", "2 * remainder > divisor", "2 * remainder > 2 * divisor"),
    ("binary32", "binary32", '_store(steps, "curvature", first + second', '_store(steps, "curvature", first - second'),
)


def check_rejection(name, section, label):
    try:
        CHECK[name](section)
    except ValueError:
        return
    raise ValueError(f"survived in {name} at {label}")


def source_mutants(baseline):
    with TemporaryDirectory() as scratch:
        work = Path(scratch)
        for module in ("mechanics", "binary32", "shear", "evidence", "generate"):
            shutil.copyfile(ROOT / (module + ".py"), work / (module + ".py"))
        for name, module, old, new in CHANGES:
            path = work / (module + ".py")
            source = (ROOT / path.name).read_text(encoding="utf-8")
            if source.count(old) != 1:
                raise ValueError("source mutation no longer unique " + old)
            path.write_text(source.replace(old, new), encoding="utf-8")
            flags = ["-I", "-B", "-W", "error"]
            if sys.flags.optimize:
                flags.append("-O")
            subprocess.run([sys.executable, *flags, "generate.py", "--write"],
                           cwd=work, stdout=subprocess.DEVNULL, check=True)
            path.write_text(source, encoding="utf-8")
            changed = read(work / "certificates" / (name + ".json"))
            if changed == baseline[name]:
                raise ValueError("unchanged evidence for mutation " + old)
            check_rejection(name, changed, old)


def leaves(node, path=()):
    if isinstance(node, (dict, list)):
        for key in (node if isinstance(node, dict) else range(len(node))):
            yield from leaves(node[key], path + (key,))
    else:
        yield path


def perturb(value):
    if type(value) is bool:
        return not value
    if type(value) is int:
        return value + 1
    if value is None:
        return "1"
    try:
        return str(Q(value) + 1)
    except ValueError:
        return value + "!"


def main():
    baseline = {name: read(ROOT / "certificates" / (name + ".json")) for name in CHECK}
    count = 0
    for name, section in baseline.items():
        CHECK[name](section)
        for path in leaves(section):
            changed = deepcopy(section)
            node = changed
            for key in path[:-1]:
                node = node[key]
            node[path[-1]] = perturb(node[path[-1]])
            check_rejection(name, changed, path)
            count += 1
    source_mutants(baseline)
    killed = count + len(CHANGES)
    print(f"Python mutations killed: {killed}/{killed} (100%) "
          f"including {len(CHANGES)} source changes and {count} leaf changes")


if __name__ == "__main__":
    main()
