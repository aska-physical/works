"""Regenerate in isolation and test that wrong algorithms fail for the right reason."""

import hashlib
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
PYTHON = [sys.executable, "-I", "-B"]
if sys.flags.optimize:
    PYTHON.append("-O")
if "error" in sys.warnoptions:
    PYTHON.extend(("-W", "error"))

# Replace a single expression in the generator, never in the verifier.
MUTANTS = [
    ("kernel", "(-1)**j * comb", "1 * comb", "dark U"),
    ("kernel", "gcd(2*n, p)", "gcd(2*n, 1)", "dark factor"),
    ("kernel", "secondary=n - 2", "secondary=n - 1", "maxima"),
    ("kernel", "[n*n] + [0] * (n - 1)", "[n*n - 1, 1] + [0] * (n - 2)", "DFT bins"),
    ("optics", "floor(d * (1-s)", "ceil(d * (1-s)", "order scan"),
    ("optics", "1 - sine**2", "1 - sine", "dispersion"),
    ("optics", "m != 0 and phase.denominator", "phase.denominator", "missing order"),
    ("optics", "gap / (2*phase)", "gap / (3*phase)", "positive envelope"),
    ("optics", "lower=isqrt(floor(phase2))", "lower=ceil(phase2)", "envelope zeros"),
    ("optics", "power = abs(m) * n", "power = abs(m) * (n-1)", "resolving power"),
    ("optics", '2: "null"', '2: "inside"', "Rayleigh classification"),
    ("optics", "lam / abs(m)", "lam / (abs(m)+1)", "grating equation"),
    ("optics", "same=i*l1 == j*l2", "same=abs(i)*l1 == abs(j)*l2", "angle overlap"),
    ("optics", "littrow=t == -tilt", "littrow=t == tilt", "Littrow"),
    ("drift", "rounded(n * b)", "rounded(n * (m * PI + OFFSET))", "rounding cell"),
]


def replace_once(source, old, new):
    if source.count(old) != 1:
        raise RuntimeError(f"ambiguous mutation site {old!r}")
    return source.replace(old, new)


def expect_rejection(command, diagnostic):
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if result.returncode != 1 or diagnostic not in result.stderr.strip().split("\n")[-1]:
        raise RuntimeError(f"expected rejection for {diagnostic!r}\n{result.stderr}")


def regenerate(temp):
    data = temp / "data"
    for script in ("generate.py", "generate_drift.py"):
        subprocess.run([*PYTHON, ROOT / script, data], check=True)
    names = sorted(p.name for p in data.iterdir())
    if names != sorted(p.name for p in (ROOT / "data").iterdir()):
        raise RuntimeError("data file set changed")
    sums = []
    for name in names:
        payload = (data / name).read_bytes()
        if payload != (ROOT / "data" / name).read_bytes():
            raise RuntimeError(f"regeneration changed {name}")
        sums.append(f"{hashlib.sha256(payload).hexdigest()}  data/{name}\n")
    if "".join(sums).encode("ascii") != (ROOT / "SHA256SUMS").read_bytes():
        raise RuntimeError("manifest is stale or incomplete")
    print(f"reproduction PASS files={len(names)} SHA256SUMS=exact", flush=True)


def python_mutants(temp):
    for kind, old, new, diagnostic in MUTANTS:
        generator = "generate_drift.py" if kind == "drift" else "generate.py"
        source = (ROOT / generator).read_text(encoding="utf-8")
        changed = temp / generator
        changed.write_text(replace_once(source, old, new), encoding="utf-8")
        subprocess.run([*PYTHON, changed], check=True)
        verifier = temp / f"verify_{kind}.py"
        verifier.write_bytes((ROOT / verifier.name).read_bytes())
        expect_rejection([*PYTHON, verifier], diagnostic)
    print(f"generator mutants rejected={len(MUTANTS)}/{len(MUTANTS)}")


def native_mutants(temp, compiler):
    faults = [
        ("factor*q - scale*prev", "factor*q + scale*prev"),
        ("f->square[i] = q*q", "f->square[i] = q"),
        ("(ax > bound)", "(ax >= bound)"),
        ("m != 0 &&", "m == 0 &&"),
        ("m * g->n[i]", "m * (g->n[i]-1)"),
    ]
    native = ROOT / "native"
    source = (native / "engine.c").read_text(encoding="utf-8")
    engine = temp / "engine.c"
    binary = temp / "mutant"
    for old, new in faults:
        engine.write_text(replace_once(source, old, new), encoding="utf-8")
        subprocess.run([*compiler, "-I", native, engine, native / "verify.c", "-o", binary],
                       check=True)
        expect_rejection([binary], "differing bits")
    print(f"native source mutants rejected={len(faults)}/{len(faults)}")


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        if sys.argv[1:]:
            native_mutants(Path(directory), sys.argv[1:])
        else:
            regenerate(Path(directory))
            python_mutants(Path(directory))
