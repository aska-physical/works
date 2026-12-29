"""Compile and run one changed kernel at a time against the original oracle."""

from pathlib import Path
import re
import subprocess
import sys


PROBES = (
    ("scalar", "missing transverse stiffness", "scale(Q22, ss)", "scale(0, ss)"),
    ("avx2", "wrong coupling sign", "sub(scale(u, c), scale(v, s))",
     "add(scale(u, c), scale(v, s))"),
    ("avx512f", "wrong shear transform", "2 * Q12 - 2 * Q66", "2 * Q12 + 2 * Q66"),
    ("avx2", "reversed B", "sub(mul(top, top), mul(z, z))", "sub(mul(z, z), mul(top, top))"),
    ("scalar", "missing cubic power", "mul(mul(top, top), top)", "mul(top, top)"),
    ("avx512f", "reversed curvature", "add(load(&in->strain", "sub(load(&in->strain"),
    ("scalar", "incorrect shear strain", "scale(2, p)", "scale(1, p)"),
    ("avx2", "ignored cooldown", "scale(50, load(&in->thermal", "scale(0, load(&in->thermal"),
    ("avx512f", "missing interaction", "scale(30, y)", "scale(0, y)"),
    ("scalar", "wrong longitudinal linear term", "fill(75000)", "fill(-75000)"),
    ("avx2", "repeated even shear", "widen(odd(t), odd(d))", "widen(t, d)"),
    ("avx512f", "rejected equality", "greater(fi, INDEX_LIMIT)", "greater(fi, INDEX_LIMIT - 1)"),
)
PATHS = {"scalar": "-fno-tree-vectorize", "avx2": "-mavx2", "avx512f": "-mavx512f"}


def test(compiler):
    source = Path("kernel.c").read_text(encoding="utf-8")
    mutant = Path(".build/mutant.c")
    executable = Path(".build/mutant")
    killed = 0
    for target, name, before, after in PROBES:
        if source.count(before) != 1:
            raise ValueError(f"ambiguous or missing mutation site for {name}")
        mutant.write_text(source.replace(before, after), encoding="utf-8")
        unchanged = [f".build/{p}.o" for p in PATHS if p != target]
        subprocess.run([*compiler, PATHS[target], "-I.", str(mutant), ".build/driver.o",
                        *unchanged, "-o", str(executable)], check=True)
        with Path(".build/vectors").open("rb") as vectors:
            result = subprocess.run([str(executable)], stdin=vectors, capture_output=True,
                                    text=True, check=False)
        counts = re.findall(r"vs rational oracle (\d+),", result.stdout)
        different = [int(value) > 0 for value in counts]
        if (result.returncode != 2 or result.stderr != "kernel output mismatch\n"
                or different != [path == target for path in PATHS]):
            raise RuntimeError(f"{name} survived or failed for the wrong reason\n"
                               f"{result.stdout}{result.stderr}")
        print(f"Detected {target} mutation ({name})")
        killed += 1
    print(f"Native mutations killed {killed}/{len(PROBES)} (100%)")


if __name__ == "__main__":
    test(sys.argv[1:])
