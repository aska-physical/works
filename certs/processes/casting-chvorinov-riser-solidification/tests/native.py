"""Exercise the table reader and require numerical disagreement for every mutant."""

from concurrent.futures import ThreadPoolExecutor
import os
from pathlib import Path
import shlex
import struct
import subprocess
import tempfile


BATCH = Path("build/batch.bin")
LIMITS = (450, 450, 450, 450, 10000, 10000, 450, 450, 450, 450,
          100, 100, 4, 2, 10000, 10000, 20, 20, 20)
HEADER = struct.Struct("<8sI")
WORD = struct.Struct("<I")
ROWS = 33  # Two complete 16-lane vectors followed by a single row.


def sample():
    """Take a valid prefix from every column, including the oracle answers."""
    with BATCH.open("rb") as stream:
        magic, count = HEADER.unpack(stream.read(HEADER.size))
        if magic != b"CHVOR001" or count < ROWS:
            raise ValueError("unexpected oracle batch")
        data = HEADER.pack(magic, ROWS)
        for column in range(len(LIMITS) + 1):
            stream.seek(HEADER.size + column * count * WORD.size)
            data += stream.read(ROWS * WORD.size)
        return data


def change(data, offset, value):
    return data[:offset] + WORD.pack(value) + data[offset + WORD.size:]


def malformed(data):
    yield "empty", b""
    yield "magic", b"?" + data[1:]
    yield "version", data[:7] + b"2" + data[8:]
    yield "short header", data[:HEADER.size - 1]
    yield "zero rows", HEADER.pack(b"CHVOR001", 0)
    yield "too many rows", change(data, 8, 1048577)
    yield "incorrect count", change(data, 8, ROWS + 1)
    yield "trailing byte", data + b"\x00"
    for column, maximum in enumerate((*LIMITS, 2047)):
        end = HEADER.size + (column + 1) * ROWS * WORD.size
        yield f"short column {column}", data[:end - 1]
        low = (0,) if column < len(LIMITS) else ()
        for value in (*low, maximum + 1, 0xffffffff):
            yield f"column {column} = {value}", change(data, end - WORD.size, value)


def expect(program, table, label, code):
    run = subprocess.run([program, table], capture_output=True, text=True, timeout=30)
    err = run.stderr
    diagnosed = {0: not err, 1: "mismatch" in err, 2: err.startswith("invalid:")}
    if (run.returncode != code or not diagnosed[code] or
            "Sanitizer" in err or "runtime error:" in err):
        raise RuntimeError(f"{label}, expected {code}, got {run.returncode}\n"
                           f"{run.stdout}{err}")


def check_reader(program, table):
    data = sample()
    table.write_bytes(data)
    expect(program, table, "valid sample", 0)
    rejected = 0
    for label, payload in malformed(data):
        table.write_bytes(payload)
        expect(program, table, label, 2)
        rejected += 1
    for bit in range(11):
        # Distribute bad answers across both vector blocks and the scalar tail.
        offset = len(data) - (ROWS - (0, 16, 32)[bit % 3]) * WORD.size
        answer, = WORD.unpack_from(data, offset)
        table.write_bytes(change(data, offset, answer ^ (1 << bit)))
        expect(program, table, f"false answer at bit {bit}", 1)
    print(f"{program} rejected {rejected}/{rejected} malformed tables "
          "and 11/11 false answers", flush=True)


# First change the treatment of ties on each of the eleven bits in order.
# Then disturb the Caine denominator, shrinkage volume and time exponent.
SCALAR = (
    ("5 * p >=", "5 * p >"),
    ("* y >= 2", "* y > 2"),
    ("in[ETA][i] >=", "in[ETA][i] >"),
    ("* ac < vc", "* ac <= vc"),
    ("in[AN][i] <", "in[AN][i] <="),
    ("* ar < vr", "* ar <= vr"),
    ("side == ends", "side >= ends"),
    ("side > ends", "side >= ends"),
    ("vc * vc >=", "vc * vc >"),
    ("v * v < s", "v * v <= s"),
    ("(l + w) <=", "(l + w) <"),
    ("20 * vr - vc", "20 * vr + vc"),
    ("(vc + vr)", "vc"),
    ("in[B][i] * vc * vc", "in[B][i] * vc"),
)

TAIL = ("remainder_rows(in, out, i, n);", "remainder_rows(in, out, i, n - (i < n));")

AVX2 = (
    ("ge8(five_p,", "_mm256_cmpgt_epi32(five_p,"),
    ("ge8(lhs,", "_mm256_cmpgt_epi32(lhs,"),
    ("ge8(feed,", "_mm256_cmpgt_epi32(feed,"),
    ("_mm256_cmpgt_epi32(second,", "ge8(second,"),
    ("_mm256_cmpgt_epi32(neck,", "ge8(neck,"),
    ("_mm256_cmpgt_epi32(riser,", "ge8(riser,"),
    ("_mm256_cmpeq_epi32(side,", "ge8(side,"),
    ("_mm256_cmpgt_epi32(side,", "ge8(side,"),
    ("ge8(elapsed,", "_mm256_cmpgt_epi32(elapsed,"),
    ("_mm256_cmpgt_epi32(box,", "ge8(box,"),
    ("ge8(face,", "_mm256_cmpgt_epi32(face,"),
    ("y = _mm256_sub_epi32", "y = _mm256_add_epi32"),
    ("_mm256_add_epi32(vc, vr)", "vc"),
    ("_mm256_mullo_epi32(vc, vc)", "vc"),
    TAIL,
)

AVX512F = (
    ("cmpge_epi32_mask(five_p,", "cmpgt_epi32_mask(five_p,"),
    ("cmpge_epi32_mask(lhs,", "cmpgt_epi32_mask(lhs,"),
    ("cmpge_epi32_mask(feed,", "cmpgt_epi32_mask(feed,"),
    ("cmplt_epi32_mask(first,", "cmple_epi32_mask(first,"),
    ("cmplt_epi32_mask(before,", "cmple_epi32_mask(before,"),
    ("cmplt_epi32_mask(last,", "cmple_epi32_mask(last,"),
    ("cmpeq_epi32_mask(side,", "cmpge_epi32_mask(side,"),
    ("cmpgt_epi32_mask(side,", "cmpge_epi32_mask(side,"),
    ("cmpge_epi32_mask(elapsed,", "cmpgt_epi32_mask(elapsed,"),
    ("cmplt_epi32_mask(cube,", "cmple_epi32_mask(cube,"),
    ("cmpge_epi32_mask(face,", "cmpgt_epi32_mask(face,"),
    ("y = _mm512_sub_epi32", "y = _mm512_add_epi32"),
    ("_mm512_add_epi32(vc, vr)", "vc"),
    ("_mm512_mullo_epi32(vc, vc)", "vc"),
    TAIL,
)


def mutants():
    source = Path("native/kernels.c").read_text()
    for name, changes in (("scalar", SCALAR), ("avx2", AVX2), ("avx512f", AVX512F)):
        start = source.index(f"void {name}(")
        end = source.index("\n}", start)
        body = source[start:end]
        for index, (before, after) in enumerate(changes):
            if body.count(before) != 1 or before == after:
                raise ValueError(f"ambiguous mutation in {name} for {before!r}")
            changed = body.replace(before, after)
            yield f"{name}-{index}", source[:start] + changed + source[end:]


COMMON = "-std=c11 -Wall -Wextra -Werror -Wpedantic -fno-tree-vectorize -Inative"
BUILDS = (
    ("", "-O3"),
    ("-san", "-O1 -g -fno-omit-frame-pointer -fno-pie -no-pie "
             "-fsanitize=address,undefined -fno-sanitize-recover=all"),
)


def main():
    compiler = shlex.split(os.environ.get("CC", "cc"))
    variants = list(mutants())
    with tempfile.TemporaryDirectory(dir="build") as tmp:
        folder = Path(tmp)
        for suffix, flags in BUILDS:
            original = Path("build/verify" + suffix)
            expect(original, BATCH, "unmodified kernel", 0)
            check_reader(original, folder / "fixture.bin")
            command = compiler + COMMON.split() + flags.split()

            def check_mutant(variant):
                name, source = variant
                program = folder / name
                path = program.with_suffix(".c")
                path.write_text(source)
                subprocess.run([*command, path, f"build/main{suffix}.o", "-o", program],
                               check=True, timeout=60)
                expect(program, BATCH, f"{name}{suffix}", 1)

            with ThreadPoolExecutor(max_workers=4) as pool:
                list(pool.map(check_mutant, variants))
            print(f"{original} killed {len(variants)}/{len(variants)} native mutations",
                  flush=True)


if __name__ == "__main__":
    main()
