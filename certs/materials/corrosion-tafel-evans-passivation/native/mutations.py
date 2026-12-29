"""Replace one expression at a time and demand a numerical oracle mismatch."""

from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shlex
import subprocess
import sys
from tempfile import TemporaryDirectory

ENGINES = {"scalar": "scalar", "avx2": "AVX2", "avx512f": "AVX-512F"}


def edits(engine):
    scalar = engine == "scalar"
    # All substituted products remain within the original integer bounds.
    for before, after in (("CATHODE", "ANODE"), ("MOLAR", "VALENCE"),
                          ("DENSITY", "ANODE"), ("UTILISATION", "MASS"),
                          ("DEMAND", "CAPACITY")):
        expression = "x->col[{}][i]" if scalar else "READ({})"
        yield expression.format(before), expression.format(after)
    if scalar:
        yield "y->col[AREA][i] = area", "y->col[AREA][i] = n"
        yield "y->col[CHARGE][i] = n", "y->col[CHARGE][i] = area"
        yield "e >= x->col[E_PIT]", "e > x->col[E_PIT]"
        yield "e > x->col[E_PP]", "e >= x->col[E_PP]"
        yield "i < count", "i + 1 < count"
    else:
        yield "WRITE(AREA, area)", "WRITE(AREA, n)"
        yield "WRITE(CHARGE, n)", "WRITE(CHARGE, area)"
        for a, b in (("pit", "e"), ("e", "pp")):
            if engine == "avx2":
                yield (f"_mm256_cmpgt_epi32({a}, {b})",
                       f"_mm256_cmpgt_epi32(_mm256_add_epi32({a}, _mm256_set1_epi32(1)), {b})")
            else:
                yield (f"_mm512_cmpgt_epi32_mask({a}, {b})",
                       f"_mm512_cmpge_epi32_mask({a}, {b})")
        yield "lanes(count - i)", "lanes(count - i - 1)"


def check_mutation(job):
    compiler, engine, old, new = job
    source = Path("scalar.c" if engine == "scalar" else "vector.c").read_text()
    if source.count(old) != 1:
        raise ValueError(f"ambiguous mutation site {old!r}")
    with TemporaryDirectory(dir="build") as tmp:
        variant = Path(tmp, "changed.c")
        exe = Path(tmp, "audit")
        variant.write_text(source.replace(old, new))
        intact = [f"build/{other}.o" for other in ENGINES if other != engine]
        subprocess.run([*compiler, "-I.", variant, "build/verify.o", *intact, "-o", exe],
                       check=True)
        with Path("build/designs.txt").open("rb") as data:
            result = subprocess.run([exe], stdin=data, capture_output=True, text=True)
        diagnostic = f"Mismatch {ENGINES[engine]} vs oracle at row "
        if result.returncode != 3 or not result.stderr.startswith(diagnostic):
            raise RuntimeError(f"{engine} {old!r} -> {new!r} did not fail as expected"
                               f"\n{result.stdout}{result.stderr}")


def main():
    cc, flags, *targets = sys.argv[1:]
    jobs = []
    for engine, options in zip(ENGINES, targets, strict=True):
        compiler = shlex.split(cc) + shlex.split(flags) + shlex.split(options)
        jobs.extend((compiler, engine, old, new) for old, new in edits(engine))
    if len(jobs) != 30:
        raise ValueError("incomplete native mutation inventory")
    with ThreadPoolExecutor(max_workers=4) as pool:
        killed = len(list(pool.map(check_mutation, jobs)))
    print(f"Native source mutations killed {killed}/{len(jobs)} (100%)")


if __name__ == "__main__":
    main()
