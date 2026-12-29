"""Source-level mutation tests. Each fault must reach its specified check."""

from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent

# Original expression, replacement, expected diagnostic.
FAULTS = {
    "dynamics.py": [
        ("-x / den", "x / den", "incorrect complex inverse"),
        ("-y / den", "y / den", "incorrect complex inverse"),
        ("x*x + y*y", "x*x + 2*y*y", "incorrect complex inverse"),
        ("2*z*(1+z) * depth_scale", "2*z*(1-z) * depth_scale", "floor scaling"),
        ("positive(cutting) * count(active)", "positive(cutting) * 1", "branch depth"),
        ("norm / (2*x)", "norm / x", "branch depth"),
        ("(y*y - x*x)/norm", "(x*x - y*y)/norm", "delay equation"),
        ("-2*x*y/norm", "2*x*y/norm", "delay equation"),
        ("count(index, 0) + Q(1, 2)", "count(index, 0) + Q(1, 3)",
         "speed does not enclose phase solution"),
        ("centre = q - 2*z*z", "centre = q + 2*z*z", "root signs"),
        ("first = max(0, b//1 + 1)", "first = max(0, b//1 + 2)", "fixed-speed decisions"),
        ("if first < c:", "if first <= c:", "cannot accept equality"),
    ],
    "rounding.py": [
        ("and whole % 2 == 1", "and whole % 2 == 0", "binary32 edge test failed"),
        ('q(t["x_squared"] + t["y_squared"])', 't["x_squared"] + t["y_squared"]',
         "output is not representable"),
        ('q(t["gain_depth"] * t["minus_real"])', 't["gain_depth"] * t["minus_real"]',
         "output is not representable"),
        ("4 if significand == 2**23 else 2", "2 if significand == 2**23 else 2",
         "invalid midpoint accepted"),
    ],
}


def run(work):
    return subprocess.run([sys.executable, "-I", "-B", "-W", "error", "test_law.py"],
                          cwd=work, text=True, capture_output=True, timeout=20)


def main(work):
    for path in ROOT.glob("*.py"):
        shutil.copyfile(path, work / path.name)
    run(work).check_returncode()
    killed = total = 0
    for filename, changes in FAULTS.items():
        path = work / filename
        source = path.read_text(encoding="utf-8")
        for original, replacement, diagnostic in changes:
            if source.count(original) != 1:
                raise ValueError(f"non-unique site {original}")
            path.write_text(source.replace(original, replacement), encoding="utf-8")
            result = run(work)
            total += 1
            if result.returncode == 1 and result.stderr.endswith(f"ValueError: {diagnostic}\n"):
                killed += 1
            else:
                print("Undetected or unexpected failure", original, result.stderr)
        path.write_text(source, encoding="utf-8")
    if killed != total or total != 16:
        raise ValueError(f"Python mutation coverage {killed}/{total}")
    print(f"Python mutations killed {killed}/{total} (100%)")


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        main(Path(directory))
