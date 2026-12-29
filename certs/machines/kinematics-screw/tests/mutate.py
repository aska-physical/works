"""Mutation audit. A crash, compiler error or sanitizer report never counts as a kill."""
from hashlib import sha256
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "python"), str(ROOT / "tests")]
from support import BATCHES, BUILDS, DATA, MODES, data, peak, require, run
from verify import Q, record

# Each edit must apply exactly once. Reject valid data for the specified reason.
# Changing a bracket argument tests an algebraic error, independent of the
# comparison operator. The two implementations use different expressions.
PYTHON = [
    ("motors", "dot(a[:4], a[4:]) == 0", "dot(a[:4], a[4:]) != 0", "Study orthogonality"),
    ("motors", "rot == mm(combine", "rot != mm(combine", "Cayley map"),
    ("motors", "dot(t, u) == slide", "dot(t, u) != slide", "screw advance"),
    ("motors", "line == int(b == 0)", "line == int(b != 0)", "Klein quadric"),
    ("motors", "nullspace(covectors) == forces", "nullspace(covectors) != forces", "reciprocal RREF"),
    ("motors", "bracket(c, ab))\n    check", "bracket(ab, c))\n    check", "Jacobi"),
    ("linkages", "kind == expected", "kind != expected", "Grashof class"),
    ("linkages", "(pose == eye(4)) == (not broken)", "(pose != eye(4)) == (not broken)", "Bennett closure"),
    ("linkages", "any(velocity) == broken", "any(velocity) != broken", "Bennett tangent"),
    ("singular", "(determinant == 0) == bool(kind)", "(determinant == 0) != bool(kind)", "singular determinant"),
    ("singular", "not any(mv(transpose(matrix), left))", "any(mv(transpose(matrix), left))", "left null vector"),
    ("kernel", "a + b for a, b in zip(rotated, shifted)", "a - b for a, b in zip(rotated, shifted)", "batch"),
]
C_EDITS = [
    ("motors", "check(zero(t.e[0])", "check(!zero(t.e[0])", "Study orthogonality"),
    ("motors", "&& meq(mm(rot,minus),plus)", "&& !meq(mm(rot,minus),plus)", "Cayley map"),
    ("motors", "eq(dot(u,t),slide)", "!eq(dot(u,t),slide)", "screw advance"),
    ("motors", "eq(x[13],z(zero(b)))", "eq(x[13],z(!zero(b)))", "Klein quadric"),
    ("motors", "meq(nullspace(a),w)", "!meq(nullspace(a),w)", "reciprocal RREF"),
    ("motors", "plus(sum,bracket(c,ab))", "plus(sum,bracket(ab,c))", "Jacobi"),
    ("linkages", "eq(x[0], z(kind))", "!eq(x[0], z(kind))", "Grashof class"),
    ("linkages", "meq(frame, eye(4)) == !broken", "meq(frame, eye(4)) != !broken", "Bennett closure"),
    ("linkages", "moving == broken", "moving != broken", "Bennett tangent"),
    ("singular", "zero(determinant) == (kind != 0)", "zero(determinant) != (kind != 0)", "singular determinant"),
    ("singular", "&& meq(mm(transpose(jac), left),", "&& !meq(mm(transpose(jac), left),", "left null vector"),
    ("kernel", "dot(r, d) == 0", "dot(r, d) >= 0", "nonorthogonal motor accepted"),
    ("kernel", "dot(d, d) <= bound * bound", "dot(d, d) < bound * bound", "boundary motor rejected"),
    ("kernel", "next.v[4 + j] += dr[j];", "next.v[4 + j] = dr[j];", "scalar mismatch"),
    ("kernel", "_mm512_add_epi32(next[j+4], dr[j])", "_mm512_sub_epi32(next[j+4], dr[j])", "AVX-512F mismatch"),
]
# Weaker guards pass valid data. Demand evidence that a specific bad row now
# reaches the last file hash check, after the original rejects it semantically.
WEAK = [
    (("verify", "str(value) == token", "str(value) != ''"),
     ("records", "value.d == d", "value.d > 0"), "noncanonical number"),
    (("motors", "line == int(b == 0)", "line in (0, 1)"),
     ("motors", "eq(x[13],z(zero(b)))", "x[13].d == 1"), "Klein quadric"),
]


def sweep():
    stream = bytearray()
    count = 0
    for i, original in enumerate(data().splitlines(keepends=True), 1):
        record(original)
        fields = original.split()
        for j in range(1, len(fields)):
            keep = fields[j]
            for delta in (1, -1):
                fields[j] = str(Q(keep.decode()) + delta).encode()
                bad = b" ".join(fields) + b"\n"
                try:
                    record(bad)
                except ValueError as error:
                    require(str(error) not in ("noncanonical number", "number syntax", "number range"),
                            f"unexpected malformed mutation {i}/{j}")
                else:
                    raise RuntimeError(f"Python accepted record {i} field {j}, delta {delta}")
                stream.extend(bad)
                count += 1
            fields[j] = keep
    require(count == 5158, "field coverage")
    for b in BUILDS:
        out, err = run([b+"/record_probe"], raw=bytes(stream))
        require(not err and int(out) == count, "C record audit")
    print(f"record_mutants={count}/{count} each Python, optimized C, sanitized C", flush=True)
    return count


def edit(src, dst, before, after):
    text = src.read_text()
    require(text.count(before) == 1 and before != after, f"stale edit {src} {before}")
    dst.write_text(text.replace(before, after))


def command(tmp, language, spec):
    name, before, after = spec
    kernel = name == "kernel"
    if language == "python":
        target = tmp / "py"
        shutil.copytree("python", target, dirs_exist_ok=True)
        edit(Path(f"python/{name}.py"), target / f"{name}.py", before, after)
        return MODES[-1] + [str(target / ("kernel.py" if kernel else "verify.py"))]
    source, binary = tmp / "edit.c", tmp / "mutant"
    edit(Path(f"c/{name}.c"), source, before, after)
    objects = ("records", "exact", "motors", "linkages", "singular", "verify", "check", "sha")
    link = [] if kernel else [f"build/san/{o}.o" for o in objects if o != name]
    run(["gcc", "-std=c11", "-Wall", "-Wextra", "-Werror", "-O1", "-Ic",
         "-fsanitize=address,undefined", "-fno-sanitize-recover=all", "-fno-omit-frame-pointer",
         "-no-pie", str(source), *link, "-o", str(binary)])
    return [str(binary)]


def bad_rows():
    raw = data()
    yield raw.replace(b"3/5", b"6/10", 1)
    row = next(r for r in raw.splitlines() if r.startswith(b"line "))
    fields = row.split()
    fields[-2] = b"0"
    yield raw.replace(row, b" ".join(fields), 1)


def sources(tmp, language, edits):
    _, info = run(["build/san/kernel", "4096"])
    total = 0
    for name, old, new, reason in edits:
        if reason == "AVX-512F mismatch" and "backend=avx512f" not in info:
            print("SKIP AVX-512F mutant: scalar-only host")
            continue
        cmd = command(tmp, language, (name, old, new))
        if reason == "batch":
            result, err = run(cmd + ["4096"])
            require(not err and len(result) == 4096*32 and sha256(result).hexdigest() != BATCHES[4096],
                    "surviving Python batch mutant")
        else:
            _, err = run(cmd + (["4096"] if name == "kernel" else [DATA]), 1)
            expected = ("kernel: " if name == "kernel" else "reject: ") + reason
            require(err.splitlines()[-1] == expected, f"expected {expected}, saw {err}")
        total += 1
    for (py, c, reason), bad in zip(WEAK, bad_rows(), strict=True):
        path = tmp / "altered.txt"
        path.write_bytes(bad)
        clean = MODES[-1]+["python/verify.py"] if language == "python" else ["build/san/verify"]
        _, err = run(clean + [str(path)], 1)
        require(err.strip() == "reject: "+reason, f"bad baseline {reason}")
        cmd = command(tmp, language, py if language == "python" else c)
        _, err = run(cmd + [str(path)], 1)
        require(err.strip() == "reject: corpus fingerprint", f"weak guard did not escape {reason}")
        total += 1
    print(f"{language}_source_mutants={total}/{total}", flush=True)
    return total


if __name__ == "__main__":
    count = sweep()
    with TemporaryDirectory(dir="build") as directory:
        count += sources(Path(directory), "python", PYTHON)
        count += sources(Path(directory), "c", C_EDITS)
    print(f"unique_mutants_killed={count}/{count}")
    peak()
