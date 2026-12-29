"""Rebuild selected single-fault variants in isolation. Require specific failures."""

from hashlib import sha256
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


PYTHON = [sys.executable, "-I", "-B", "-W", "error"]


def mutate(path, before, after):
    code = path.read_text(encoding="utf-8")
    if code.count(before) != 1:
        raise ValueError(f"ambiguous mutation site {before!r}")
    path.write_text(code.replace(before, after), encoding="utf-8")


def detected(command, diagnostic):
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if result.returncode != 1 or diagnostic not in result.stderr:
        raise RuntimeError(f"missing rejection {diagnostic!r}\n{result.stdout}{result.stderr}")


def producers(work):
    faults = [
        ("lattices", "abs(determinant(dual))", "abs(determinant(direct))"),
        ("shells", "r2[0] ** 3", "r2[1] ** 3"),
        ("structures", "2 * dot(a, b)", "dot(a, b)"),
        ("structures", "populations[1] - populations[3]", "populations[3] - populations[1]"),
        ("rotations", "real_polynomial(phi)}", "real_polynomial(phi)[::-1]}"),
        ("changes", '"index": abs(det)', '"index": det'),
        ("native", "dot(g, g), determinant(u)", "dot(hkl, hkl), determinant(u)"),
        ("leakage", "single(math.pi / 2)", "(math.pi / 2)"),
    ]
    verifier = work / "verify.py"
    shutil.copyfile("verify.py", verifier)
    data = work / "data"
    for family, before, after in faults:
        shutil.copytree("data", data, dirs_exist_ok=True)
        name = "leakage.py" if family == "leakage" else "generate.py"
        script = work / name
        shutil.copyfile(name, script)
        mutate(script, before, after)
        subprocess.run([*PYTHON, script, data], check=True)
        manifest = "".join(f"{sha256(p.read_bytes()).hexdigest()}  {p.name}\n"
                           for p in sorted(data.glob("*.jsonl")))
        (data / "SHA256SUMS").write_text(manifest, encoding="ascii")
        detected([*PYTHON, verifier], f"Rejected: {family}.jsonl row ")
    print(f"Python producer mutants killed {len(faults)}/{len(faults)}")


def kernels(work, compiler):
    run = subprocess.run(["build/verify"], capture_output=True, text=True, check=True)
    engines = run.stdout.splitlines()[0].split()[1:-1]
    faults = [
        ("scalar", 1, "engine.c", "int bcc = (s & 1) == 0", "int bcc = (s & 1) != 0"),
        ("scalar", 4, "engine.c", "norm += q * q", "norm += q * q + 1"),
        ("scalar", 7, "engine.c", "det == 1 || det == -1", "det == 1"),
    ]
    if "AVX2" in engines:
        faults.append(("AVX2", 2, "engine.c", "_mm256_xor_si256(h, k)", "_mm256_xor_si256(k, k)"))
    if "AVX-512F" in engines:
        faults.append(("AVX-512F", 3, "engine.c", "half = f & ~b", "half = f & b"))
    for isa, width in (("AVX2", 4), ("AVX-512F", 8)):
        if isa in engines:
            faults.extend([
                (isa, 4, "linear.h", "norm = SUB(h, h)",
                 f"norm = LANES == {width} ? h : SUB(h, h)"),
                (isa, 5, "linear.h", "det = ADD(ADD(x0, x1), x2)",
                 f"det = ADD(LANES == {width} ? SUB(x0, x1) : ADD(x0, x1), x2)"),
            ])
    exe, harness = work / "mutant", work / "harness.o"
    subprocess.run([*compiler, "-c", "native/verify.c", "-o", harness], check=True)
    for isa, column, filename, before, after in faults:
        for name in ("engine.c", "engine.h", "linear.h"):
            shutil.copyfile(Path("native") / name, work / name)
        mutate(work / filename, before, after)
        subprocess.run([*compiler, work / "engine.c", harness, "-o", exe], check=True)
        detected([exe], f"{isa} column {column} lane ")
    print(f"C kernel mutants killed {len(faults)}/{len(faults)}")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir="build") as temp:
        producers(Path(temp).resolve())
        kernels(Path(temp).resolve(), sys.argv[1:])
