# SPDX-License-Identifier: Apache-2.0
"""Compile one fault at a time. Only a numerical mismatch counts as a kill."""

from pathlib import Path
import re
import subprocess
import sys
import tempfile

FLAGS = {"scalar": "-fno-tree-vectorize", "avx2": "-mavx2", "avx512f": "-mavx512f"}


def changes(name):
    if name == "scalar":
        return [
            ("16384 - u * u", "16383 - u * u"),
            ("2 * u * v", "u * v"),
            ("sign(floor - p)", "sign(floor - p + 1)"),
            ("sign(d + p * a)", "sign(d + p * a + 1)"),
        ]
    width = 256 if name == "avx2" else 512
    add = f"_mm{width}_add_epi32"
    one = f"_mm{width}_set1_epi32(1)"
    floor = f"_mm{width}_sub_epi32(floor, p)"
    return [
        ("set1_epi32(16384)", "set1_epi32(16383)"),
        ("mullo_epi32(u, v), 1)", "mullo_epi32(u, v), 0)"),
        (f"sign({floor})", f"sign({add}({floor}, {one}))"),
        ("sign(margin)", f"sign({add}(margin, {one}))"),
    ]


def reject_invalid(work):
    bad_rows = [
        b"0 2 1", b"225 2 1", b"128 0 1", b"160 -1 1", b"160 33 1",
        b"160 2 -1", b"160 2 32769", b"9" * 60 + b" 2 1", b"1+2 1",
    ]
    cases = [prefix + b" 0 -1 1 1 1\n" for prefix in bad_rows]
    cases += [b"160 2 1\n", b"160 2 1 0 -1 1 1 1 extra\n",
              b"160 2 1 0 -1 1 1 1\0\n", b"160 2 1 0 -1 1 1 1"]
    path = work / "invalid.txt"
    for case in cases:
        path.write_bytes(case)
        result = subprocess.run(["build/check.san", path], capture_output=True)
        if result.returncode != 2 or result.stderr != b"invalid grid row 1\n":
            raise RuntimeError(f"unexpected rejection result for {case!r}: {result.stderr!r}")
    print(f"rejected {len(cases)} invalid native inputs")


def test_mutants(work, compiler):
    mutant = work / "mutant.c"
    runner = work / "check"
    total = 0
    for name, flag in FLAGS.items():
        source = Path(f"native/{name}.c").read_text(encoding="utf-8")
        others = [f"build/{k}.o" for k in FLAGS if k != name]
        for original, fault in changes(name):
            if source.count(original) != 1:
                raise ValueError(f"non-unique mutation site {name} {original}")
            mutant.write_text(source.replace(original, fault), encoding="utf-8")
            subprocess.run([*compiler, flag, "-Inative", mutant, *others,
                            "build/check.o", "-o", runner], check=True)
            result = subprocess.run([runner, "build/grid.txt"], text=True, capture_output=True)
            expected = rf"{name} vs oracle: [1-9][0-9]* differing bits\n"
            if result.returncode != 1 or not re.fullmatch(expected, result.stderr):
                raise RuntimeError(f"{name} {original} escaped detection: {result.stderr!r}")
            total += 1
    if total != 12:
        raise RuntimeError("incomplete native mutation suite")
    print(f"native mutations killed {total}/12 (100%)")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir="build") as directory:
        reject_invalid(Path(directory))
        test_mutants(Path(directory), sys.argv[1:] or ["cc", "-std=c11", "-O3"])
