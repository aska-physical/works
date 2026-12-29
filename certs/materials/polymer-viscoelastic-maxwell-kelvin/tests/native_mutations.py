"""Build each faulty kernel in isolation. Only a numerical mismatch counts."""

from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
OBJECTS = BUILD / "opt"
PATHS = (
    ("scalar", "scalar", "-fno-tree-vectorize", 0),
    ("avx2", "AVX2", "-mavx2", 2),
    ("avx512", "AVX-512F", "-mavx512f", 512),
)
ARITHMETIC = (
    ("mul(g, aa)", "mul(g, mul(b, b))"),
    ("mul(g, mul(a, b))", "mul(g, aa)"),
    ("add(aa, mul(b, b))", "add(aa, mul(a, b))"),
    ("mul(equilibrium, z.denominator)", "mul(equilibrium, z.loss)"),
    ("add(hl, hl)", "add(hl, g1)"),
    ("mul(y.loss, x.denominator)", "mul(y.loss, y.denominator)"),
    ("mul(y.storage, x.denominator)", "mul(y.storage, y.denominator)"),
    ("mul(x.denominator, y.denominator)", "mul(x.denominator, x.denominator)"),
    ("mul(strain, mul(strain, total.loss))", "mul(strain, total.loss)"),
)
TAIL = (("out + j * WIDTH, bytes", "out + j * WIDTH, bytes - sizeof(uint32_t)"),)


def run_tests(compiler):
    source = (ROOT / "native" / "dma.c").read_text(encoding="utf-8")
    killed = 0
    with TemporaryDirectory(dir=BUILD) as scratch:
        mutant = Path(scratch) / "mutant.c"
        binary = Path(scratch) / "runner"
        for key, name, flags, simd in PATHS:
            other = [OBJECTS / f"{k}.o" for k, *_ in PATHS if k != key]
            for before, after in ARITHMETIC + (TAIL if simd else ()):
                if source.count(before) != 1:
                    raise RuntimeError(f"ambiguous mutation site {before}")
                mutant.write_text(source.replace(before, after), encoding="utf-8")
                subprocess.run(
                    [*compiler, flags, f"-DSIMD={simd}", "-I", ROOT / "native",
                     mutant, OBJECTS / "check.o", OBJECTS / "bounds.o", *other,
                     "-o", binary], check=True,
                )
                result = subprocess.run([binary, "check", BUILD / "sweep.txt"],
                                        capture_output=True, text=True)
                if result.returncode != 1 or not result.stderr.startswith(
                        f"DMA mismatch in {name}, "):
                    raise RuntimeError(f"{name} mutation {before!r} was not detected "
                                       f"by comparison: {result.stdout} {result.stderr}")
                killed += 1
    print(f"Native source mutations killed {killed}/{killed} (100%)")


if __name__ == "__main__":
    run_tests(sys.argv[1:])
