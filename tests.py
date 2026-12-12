"""Black-box tests. Each producer and verifier runs in its own interpreter."""

import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

PYTHON = [sys.executable, "-I", "-B"]
if sys.flags.optimize:
    PYTHON.append("-O")
if "error" in sys.warnoptions:
    PYTHON.extend(["-W", "error"])

EDITS = {
    "limits": (
        ("term = -term / j", "term = term / j"),
        ("F(df, d0) ** 2", "F(df, d0) ** 3"),
        ("hi += upper(F(9 * b, 8 * (2 * n + 1)))", "hi += 0"),
        ('"reduction": str(1 - retained)', '"reduction": str(retained)'),
        ("pair(1 - su, 1 - sl)", "pair(sl - 1, su - 1)"),
        ("and q % 2)", "and q % 2 == 0)"),
        ("ratio = nearest32(F(d0, df))", "ratio = nearest32(F(df, d0))"),
        ("area = nearest32(ratio ** 2)", "area = ratio ** 2"),
        ("factor = nearest32(1 / stress)", "factor = nearest32(stress)"),
    ),
    "mechanics": (
        ("friction = strain * mu / alpha", "friction = strain * mu * alpha"),
        ("redundant = k * alpha", "redundant = k / alpha"),
        ("friction_slope = -strain", "friction_slope = strain"),
        ("F(d0 - df, d0 + df)", "F(d0 - df, d0 + df + 1)"),
        ("+ back * attenuation", "+ back"),
        ("p0, p = 1 - free, 1 - loaded", "p0, p = 1 - free, 1 + loaded"),
        ("(1 - b) / (2 - b)", "(1 - b) / (2 + b)"),
        ("retained *= t**2", "retained *= t"),
        ("brake * speed_in", "brake * speed_out"),
        ("die + 4 * shear * x", "die + 2 * shear * x"),
        ("term *= x / i", "term *= x / (i + 1)"),
    ),
    "batch": (
        ("16568, 10049, 17793", "16569, 10049, 17793"),
        ("32493, 19708, 1225", "32492, 19708, 1225"),
        ("scaled <= 27660953 * f", "scaled <= 27660952 * f"),
    ),
}

# Dotted paths select one field per clean copy. Also test malformed encodings.
CHANGES = {
    "limits": (
        ("passes.0.strain.0", "0"), ("passes.1.retained_area", "2/3"),
        ("passes.2.limit.1", "1"), ("passes.3.verdict", "below"),
        ("passes.4.Df", True), ("passes.5.terms", 40),
        ("binary32.paths.0.factor", "0x3f800000"),
        ("binary32.midpoints.1", "27660954/16777216"),
        ("binary32.exact_factor_minus_one.1", "0"),
    ),
    "mechanics": (
        ("prescribed_strain.shallow.friction", "0"),
        ("prescribed_strain.steep.redundant", "1/8"),
        ("prescribed_strain.minimum.total", "1/2"),
        ("prescribed_strain.friction_slope", "1"),
        ("wire.optimum.1", "1/8"), ("wire.strain.0", "1/2"),
        ("back_pull.obstruction.required_stress", "1"),
        ("back_pull.profile.2.pressure", "-3/25"),
        ("back_pull.maximum_reduction", "1/2"),
        ("draft.passes.1.back", "0"), ("draft.work", "434"),
        ("draft.passes.0.lengths.0", "5/1"),
        ("extrusion.rows.1.direct", "3/2"),
        ("extrusion.rows.2.indirect", "2"),
        ("extrusion.rows.3.direct_exponential.0", "5/2"),
    ),
    "batch": (
        ("sha256", "0"*64), ("ratio_cuts.0.least_numerator", 32767),
        ("ratio_cuts.1.left", "1"), ("set_bits_by_index.3", 0),
    ),
}


def run(*args):
    return subprocess.run([*PYTHON, *args], capture_output=True, timeout=30)


def require(test, label):
    if not test:
        raise RuntimeError(label)


def reject(name, path, data):
    path.write_bytes(data)
    result = run("verify_" + name + ".py", path)
    require(result.returncode == 1 and not result.stdout and
            result.stderr.startswith(b"rejected "), result)


def mutations(tmp):
    script, fixture = tmp / "edited.py", tmp / "certificate.json"
    sources = certificates = malformed = 0
    for name, edits in EDITS.items():
        text = Path(name + ".py").read_text(encoding="utf-8")
        original = Path("certificates", name + ".json").read_bytes()
        for before, after in edits:
            require(text.count(before) == 1 and before != after, before)
            mutant = text.replace(before, after)
            compile(mutant, str(script), "exec")
            script.write_text(mutant, encoding="utf-8")
            result = run(script, *([tmp / "edited.bin"] if name == "batch" else []))
            if result.returncode == 0:
                require(not result.stderr and result.stdout != original, before)
                json.loads(result.stdout)
                reject(name, fixture, result.stdout)
            else:
                require(result.returncode == 1 and not result.stdout and
                        result.stderr.splitlines()[-1].startswith(b"ArithmeticError: "),
                        (before, result))
            sources += 1

        for address, value in CHANGES[name]:
            tree = json.loads(original)
            node = tree
            *parts, last = [int(k) if k.isdigit() else k for k in address.split(".")]
            for key in parts:
                node = node[key]
            node[last] = value
            data = (json.dumps(tree, indent=2, sort_keys=True) + "\n").encode()
            require(data != original, address)
            reject(name, fixture, data)
            certificates += 1
        for bad in (original[:-2], b'{"x":1,"x":2}', b'{"x":NaN}', b'[]', original + b"\n"):
            reject(name, fixture, bad)
            malformed += 1
    print(f"Killed {sources}/{sum(map(len, EDITS.values()))} source and "
          f"{certificates}/{sum(map(len, CHANGES.values()))} certificate mutations")
    return malformed


def examples():
    for entry, final, outcome in (("9", "7", "below"), ("10", "6", "breakage"),
                                  ("1" + "0"*80, "1", "breakage")):
        result = run("limits.py", "--pass", entry, final)
        require(result.returncode == 0 and not result.stderr and
                json.loads(result.stdout)["verdict"] == outcome, result)
    grouped = run("mechanics.py", "--draft", "1", "10", "10", "7")
    require(grouped.returncode == 0 and not grouped.stderr and
            json.loads(grouped.stdout)["work"] == "435", grouped)

    malformed = 0
    for file, option, invalid in (
            ("limits.py", "--pass", ("0 1", "1 0", "3 3", "3 4", "-3 2",
                                     "3.0 2", "3 2 1", "5", "3 1/2", "x 1")),
            ("mechanics.py", "--draft", ("0 0 10 8", "1 1 10 8", "-1 10 10 8",
                                        "0 1 10 0", "0 1 10 9 9", "0 1 9 10",
                                        "0 1 9 6", "0 1 10 6", "1 10 10 8 6",
                                        "1 10 10", "0 1 5 x"))):
        for args in invalid:
            result = run(file, option, *args.split())
            require(result.returncode == 2 and result.stderr and not result.stdout
                    and b"Traceback" not in result.stderr, result)
            malformed += 1
    return malformed


if __name__ == "__main__":
    with TemporaryDirectory(dir="build") as directory:
        count = examples() + mutations(Path(directory))
    print(f"Rejected {count}/{count} malformed certificates and invalid inputs")
