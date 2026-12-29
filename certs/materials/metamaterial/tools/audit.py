"""Explicit finite mutation campaign with isolated sources and sanitized C."""
import hashlib
import io
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "python"), str(ROOT / "tools")]
import verify
from mutants import ARITHMETIC, PAIRS

CORPUS = ROOT / "corpus/certificates.txt"
DATA = CORPUS.read_bytes()
ROWS = DATA.decode("ascii").splitlines()[1:]
C_VERIFIERS = ("build/verify", "build/verify-san")
ARITH_FAILURES = ("sum", "product", "min", "minmul", "denominator",
                  "zero", "reciprocal", "minnum", "minden")


def packet(*rows):
    return (f"certs 1 {len(rows)}\n" + "\n".join(rows) + "\n").encode("ascii")


def edits():
    # One reproducible witness change in every record, including every basis family.
    for i, row in enumerate(ROWS):
        fields = row.split()
        start = 1 + verify.ARITY[fields[0]]
        pos = start + (17*i + 5) % (len(fields)-start)
        fields[pos] = str(verify.parse(fields[pos]) + 2)
        yield f"row {i+2} field {pos}", packet(" ".join(fields))
    for tag in verify.ARITY:
        row = next(r for r in ROWS if r.startswith(tag+" "))
        yield "truncated "+tag, packet(row.rsplit(" ", 1)[0])
        yield "extra "+tag, packet(row+" 0")
    # Preserve every witness while changing selected inputs or particular claims.
    for prefix, field, change in (
        ("chain ", 1, "0"), ("chain ", 4, "-1"), ("chain ", 5, "-1/3"),
        ("chain ", 6, "65"), ("chain ", 6, "1/2"), ("chain ", 19, "0"),
        ("layers 1 ", 1, "5"), ("layers 1 ", 7, "0"),
        ("layers 1 0 0 0 0 5 40 ", -3, "2"),
        ("gap 1 2 ", 5, "2"), ("gap 1 2 ", 6, "1"), ("gap 1 2 ", -3, "0"),
        ("ssh 2 3 2 ", 4, "4/3"), ("ssh 2 3 2 ", 3, "9"),
        ("ssh 2 3 2 ", -3, "0"), ("wall ", -2, "1"), ("wall ", 2, "50"),
        ("frame 5 ", -8, "10"), ("frame 6 ", -16, "0"), ("frame 10 ", -1, "1"),
        ("frame 9 ", -1, "-1"), ("frame ", 1, "0"), ("frame ", 1, "12"),
        ("hinge ", 3, "1/3"), ("hinge ", -1, "1"), ("hinge ", 5, "0"),
        ("mixture ", 6, "1"), ("mixture ", 2, "-1"),
        ("stable 3 5000001/10000000 ", -1, "1"), ("stable 3 -10000001/10000000 ", -1, "1")
    ):
        fields = next(r for r in ROWS if r.startswith(prefix)).split()
        if fields[field] == change:
            raise ValueError(f"no change in {prefix} at {field}")
        fields[field] = change
        yield f"{prefix} field {field} to {change}", packet(" ".join(fields))
    for row in ROWS:
        if row.startswith("mixture "):
            fields = row.split()
            for pos in (-2, -1):
                if fields[pos] == "0":
                    fields[pos] = "1"
                    yield f"false HS verdict {row[:46]}", packet(" ".join(fields))
                    fields[pos] = "0"


def malformed():
    zero = "stable 3 0 1 1 1"
    base = packet(zero)
    padded = next(row for row in ROWS if row.startswith("layers 1 0 0 0 0 "))
    yield "padding", packet(padded.replace("layers 1 0 0", "layers 1 0 2", 1))
    yield "negative zero", packet(zero.replace(" 0 ", " -0 "))
    yield "duplicate", packet(zero, zero)
    yield "order", packet(ROWS[1], ROWS[0])
    yield "trailer", base + b"!"
    for i, data in enumerate((
        b"", b"certs 1 0\n", b"certs 1 100001\n", base[:-1], base.replace(b"1 1\n", b"1 01\n", 1),
        base.replace(b"certs 1 ", b"certs 2 "), base.replace(b"certs", b"CERTS"),
        base.replace(b"stable", b"unknown"), base.replace(b"stable", b"sta\x00ble"),
        base.replace(b"stable", b"\xff"), base.replace(b"stable", b"a"*65537),
        base.replace(b" 3 ", b"  3 "), base.replace(b" 3 ", b"\t3 "), base.replace(b"\n", b"\r\n"),
        base.replace(b" 3 ", b" 3/1 "), base.replace(b" 3 ", b" 9/3 "),
        base.replace(b" 3 ", b" 3/0 "), base.replace(b" 3 ", b" +3 "),
        base.replace(b" 3 ", b" 03 "), base.replace(b" 3 ", b" 3.0 "),
        base.replace(b" 3 ", b" 3e0 "), base.replace(b" 3 ", b" 3/-1 "),
        base.replace(b" 3 ", b" 3/01 "), base.replace(b" 3 ", b" 3//1 "),
        packet(f"stable 3 {2**127} 0 0 0"), packet(f"stable 3 -{2**127} 0 0 0"),
        packet(f"stable 3 1/{2**127} 0 0 0"), packet("stable 3 "+"9"*1024+" 0 0 0"),
        packet(f"chain {2**126} 8 1 1 1 2 0"), packet(f"stable 3 {2**127-1} 0 0 0"),
    )):
        yield f"format {i}", data


def probe(cmd, accept, output=b""):
    result = subprocess.run(cmd, capture_output=True, timeout=30)
    if accept:
        ok = result.returncode == 0 and result.stdout == output and not result.stderr
    else:
        ok = (result.returncode == 1 and result.stdout == b"" and
              re.fullmatch(rb"line [0-9]+: [^\n]+\n", result.stderr))
    if not ok:
        raise RuntimeError((cmd, "expected acceptance" if accept else "expected clean rejection",
                            result.returncode, result.stdout, result.stderr))


def digest(data):
    return (hashlib.sha256(data).hexdigest()+"\n").encode("ascii")


def reject(data, path):
    try:
        verify.verify(io.BytesIO(data))
    except ValueError:
        pass
    else:
        raise ValueError("Python accepted corrupt stream")
    path.write_bytes(data)
    for verifier in C_VERIFIERS:
        probe([verifier, path], False)


def compile_c(source, target):
    subprocess.run([os.environ.get("CC", "cc"), "-std=c11", "-O0", "-Wall", "-Wextra",
                    "-Werror", "-fsanitize=address,undefined", "-fno-omit-frame-pointer",
                    "-fno-sanitize-recover=all", "-no-pie", source, "-o", target], check=True)


def change(path, old, new):
    original = path.read_text()
    if original.count(old) != 1 or old == new:
        raise ValueError(f"ambiguous or empty source change in {path}: {old}")
    path.write_text(original.replace(old, new))
    return original


def sources(folder, packets):
    for tree in ("c", "python"):
        shutil.copytree(tree, folder/tree)
    executable = folder/"mutant"
    stream = folder/"case"
    for case, py, c in PAIRS:
        data = DATA if case == "valid" else packets[case]
        stream.write_bytes(data)
        for language, (stem, old, new) in (("python", py), ("c", c)):
            suffix = ".py" if language == "python" else ".c" if stem == "verify" else ".h"
            path = folder/language/(stem+suffix)
            original = change(path, old, new)
            if language == "python":
                cmd = [sys.executable, "-I", "-O", "-B", "-W", "error", folder/"python/verify.py"]
            else:
                compile_c(folder/"c/verify.c", executable)
                cmd = [executable]
            try:
                hashed = data[:-1] if case == "trailer" else data
                probe([*cmd, stream], case != "valid", digest(hashed))
            except RuntimeError as error:
                raise RuntimeError(f"source mutant {language} {stem} {old}") from error
            path.write_text(original)

    (folder/"tests").mkdir()
    test = folder/"tests/arith.c"
    shutil.copyfile(ROOT/"tests/arith.c", test)
    for case, old, new in ARITHMETIC:
        path = folder/"c/rational.h"
        original = change(path, old, new)
        compile_c(test, executable)
        probe([executable, case], True)
        path.write_text(original)


def main():
    if verify.verify(io.BytesIO(DATA)) != digest(DATA).decode().strip():
        raise ValueError("positive control")
    for program in C_VERIFIERS:
        probe([program, CORPUS], True, digest(DATA))
    probe(["build/arith-san", "valid"], True)
    for case in ARITH_FAILURES:
        probe(["build/arith-san", case], False)
    print("C arithmetic: 90000 rational pairs and", len(ARITH_FAILURES), "guard probes", flush=True)
    packets = dict(malformed())
    records = list(edits())
    corpus = records + list(packets.items())
    if len(set(data for _, data in corpus)) != len(corpus):
        raise ValueError("duplicate mutant")
    with tempfile.TemporaryDirectory(dir=ROOT/"build") as tmp:
        folder = Path(tmp)
        for label, data in corpus:
            try:
                reject(data, folder/"case")
            except (ValueError, RuntimeError) as error:
                raise RuntimeError(f"surviving or failed record mutant {label}") from error
        print("rejected by all three verifiers:", len(records), "records and",
              len(packets), "format/domain probes", flush=True)
        sources(folder, packets)
    total = len(corpus) + len(PAIRS)*2 + len(ARITHMETIC)
    print("source kills:", len(PAIRS), "Python and", len(PAIRS)+len(ARITHMETIC), "C")
    print(f"{total}/{total} killed, 100%, no sanitizer diagnostics")


if __name__ == "__main__":
    main()
