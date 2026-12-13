"""Compile one changed kernel at a time and require its numerical mismatch."""

from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory


BUILD = Path("build/native")
VARIANTS = {
    "scalar": ("scalar", ["-fno-tree-vectorize"]),
    "avx2": ("AVX2", ["-mavx2", "-DBVD_AVX2"]),
    "avx512f": ("AVX-512F", ["-mavx512f", "-DBVD_AVX512F"]),
}
CHANGES = (
    ("scalar", "den == 0 ? 2", "den == 0 ? 0"),
    ("scalar", "ADD(d2, MUL(e, e))", "SUB(d2, MUL(e, e))"),
    ("scalar", "MUL(SPLAT(4), norm)", "MUL(SPLAT(3), norm)"),
    ("scalar", "MUL(k, y_den)", "MUL(k, d2)"),
    ("scalar", "ADD(load, SPLAT(1))", "ADD(load, SPLAT(2))"),
    ("avx2", "blendv_epi8(normal, SPLAT(2)", "blendv_epi8(normal, SPLAT(-1)"),
    ("avx2", "_mm256_cmpgt_epi32(b, a)", "_mm256_cmpgt_epi32(a, b)"),
    ("avx2", "ADD(ideal_den, norm)", "SUB(ideal_den, norm)"),
    ("avx2", "MUL(d, residual)", "MUL(d, scale)"),
    ("avx2", "MUL(k, e)", "ADD(k, e)"),
    ("avx512f", "_mm512_cmpgt_epi32_mask(a, b)", "_mm512_cmpge_epi32_mask(a, b)"),
    ("avx512f", "cmpeq_epi32_mask(den, SPLAT(0))", "cmpeq_epi32_mask(den, SPLAT(1))"),
    ("avx512f", "MUL(scale, e)", "MUL(d, e)"),
    ("avx512f", "compare(MUL(d, load), scale)", "compare(MUL(d, k), scale)"),
    ("avx512f", "MUL(scale, ADD(scale, d))", "MUL(scale, SUB(scale, d))"),
)


def run(cc, flags):
    compiler = shlex.split(cc) + shlex.split(flags)
    source = Path("native/kernel.c").read_text(encoding="ascii")
    killed = 0
    with TemporaryDirectory(dir=BUILD) as temp:
        modified = Path(temp) / "kernel.c"
        binary = Path(temp) / "mutated"
        for variant, old, new in CHANGES:
            if source.count(old) != 1:
                raise ValueError(f"ambiguous mutation site {old}")
            name, options = VARIANTS[variant]
            objects = [BUILD / f"{other}.o" for other in VARIANTS if other != variant]
            modified.write_text(source.replace(old, new), encoding="ascii")
            subprocess.run(compiler + options + ["-Inative", modified, BUILD / "check.o"]
                           + objects + ["-o", binary], check=True)
            result = subprocess.run([binary, BUILD / "cases.bin"], capture_output=True,
                                    text=True, timeout=20, check=False)
            if result.returncode != 3 or not result.stderr.startswith(f"{name} mismatch at row "):
                raise RuntimeError(f"expected numerical rejection of {variant} {old} -> {new}"
                                   f"\n{result.stdout}{result.stderr}")
            killed += 1
    print(f"Native mutations killed {killed}/{len(CHANGES)} (100%)")


if __name__ == "__main__":
    run(sys.argv[1], sys.argv[2])
