"""Replay damaged records and test deliberately modified verifier sources.

The original verifier must have the expected verdict before a changed
verdict can count. Compiler errors, crashes and sanitizer output fail the run.
"""
import ast
from collections import Counter
from fractions import Fraction
import hashlib
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run import FAST, FILES, ROOT, SAN, require, rss, setup
sys.path.insert(0, str(ROOT / "python"))
import verify

SWEEP_INDICES = (0, 2070, 2071, 4999, 5000, 5001, 9141, 9142, 9999)
SAN_FLAGS = ("-std=c11", "-Wall", "-Wextra", "-Werror", "-O1", "-g",
             "-fsanitize=address,undefined", "-fno-omit-frame-pointer",
             "-fno-sanitize-recover=all", "-no-pie", "-Ic")


def static_checks():
    for p in Path("python").glob("*.py"):
        tree = ast.parse(p.read_bytes())
        for node in ast.walk(tree):
            require(not isinstance(node, ast.Assert), f"unconditional checks required in {p}")
            if p.name != "drift.py":
                require(not (isinstance(node, ast.Constant) and
                             type(node.value).__name__ in ("float", "complex")),
                        f"inexact constant in {p}")
                require(not (isinstance(node, ast.Name) and node.id in ("float", "complex")),
                        f"inexact type in {p}")
    for p in Path("c").glob("*.[ch]"):
        source = re.sub(r"/\*.*?\*/|//[^\n]*", "", p.read_text(), flags=re.S)
        require(not re.search(r"\b(float|double|assert)\b|\b\d+\.\d+", source),
                f"inexact or conditional verification in {p}")


def py_verdict(path):
    try:
        verify.verify_files([path])
    except ValueError:
        return False
    return True


def process_verdict(command, path, payload):
    result = subprocess.run([*command, str(path)], check=False, capture_output=True)
    if result.returncode == 0:
        count = payload.count(b"\n")
        expected = f"{hashlib.sha256(payload).hexdigest()}  {count}\n".encode()
        require(result.stdout == expected and not result.stderr,
                f"bad output from {command} {result.stderr!r}")
        return True
    require(result.returncode == 1 and not result.stdout and
            result.stderr.startswith(b"rejected: ") and result.stderr.count(b"\n") == 1
            and b"Sanitizer" not in result.stderr and b"runtime error" not in result.stderr,
            f"abnormal exit from {command} {result.returncode} {result.stderr!r}")
    return False


def altered(row, index, replacement):
    fields = row.split()
    fields[index+1] = str(replacement).encode()
    return b" ".join(fields) + b"\n"


def rows_by_tag(corpus, tag):
    return [row for row in corpus if row.startswith(tag.encode() + b" ")]


def bad_records(corpus, sweep):
    # Perturb every numeric field in the full corpus and in points near
    # either edge of the gap, the cavity boundary and the sweep ends.
    for label, rows in (("field", corpus), ("sweep", sweep)):
        for row in rows:
            for j, field in enumerate(row.split()[1:]):
                yield label, altered(row, j, Fraction(field.decode()) + 1)
    for row in (*corpus, *sweep):
        yield "truncation", row.rsplit(b" ", 1)[0] + b"\n"
        yield "extension", row[:-1] + b" 0\n"
    row = corpus[0]
    for value in ("-0", "01", "00", "1/1", "2/2", "+1", "1/-1", "1/0",
                  "1/01", "1/", "1//1", "1.0", "1e0", "1_0", str(1 << 127),
                  str(-(1 << 127)), "1/" + str(1 << 127), "9"*81):
        yield "syntax", altered(row, 0, value)
    for damaged in (b"", b"\n", row[:-1], row[:-1]+b"\r\n", row+b"\n", row+b"bad",
                    b" "+row, b"X"+row, row.replace(b" ", b"  ", 1),
                    row.replace(b" ", b"\t", 1), row.replace(b" ", b"\0", 1),
                    row.replace(b" ", b"\xff", 1), b"A"*32768+b"\n",
                    b"STACK"+b" 1"*257+b"\n", row+row[:-1]):
        yield "syntax", damaged
    maximum = str((1 << 127) - 1)
    # Overflow in rational squaring, addition, a reserved minimum product,
    # zero division and the fixed-width multilayer accumulator.
    for payload in (altered(row, 2, maximum),
                    f"CAVITY 1 1 0 {maximum} 1 0 0 0 0 0 0 0\n".encode(),
                    f"RAY 2 {1 << 126} 1 0 1 0 0 1\n".encode(),
                    b"RAY 1 0 1 0 1 0 1 1\n",
                    b"STACK 1 1 32" + (f" {maximum} 0 1".encode()*32) + b" 1 0 0 0\n"):
        yield "arithmetic", payload


def probes(corpus, sweep):
    """name, valid input?, input, (Python stem, old, new), (C stem, old, new)."""
    def row(tag, index=0):
        return rows_by_tag(corpus, tag)[index]

    snell = b"FRESNEL 1 1 3/5 4/5 4/5 3/5 -1/7 6/7 -1/7 6/7 1/49 48/49 1/49 48/49\n"
    yield ("Snell", False, snell,
           ("fresnel", "a * si == b * st", "True"),
           ("fresnel", "eq(mul(a, si), mul(b, st))", "true"))
    yield ("critical equality", False, altered(row("CRITICAL"), 6, 1),
           ("fresnel", "k0 == _kappa2", "_kappa2"),
           ("fresnel", "v[6].n == 0 && ", ""))
    yield ("phase norm", True, row("TIR"),
           ("fresnel", "x**2 + d * y**2", "x**2 - d * y**2"),
           ("fresnel", "add(sq(x), mul(d, sq(y)))", "sub(sq(x), mul(d, sq(y)))"))
    yield ("Brewster zero", True, row("BREWSTER", 1),
           ("fresnel", "v[10] == v[14] == 0", "v[10] == v[14] != 0"),
           ("fresnel", "v[14].n == 0", "v[14].n != 0"))
    yield ("trace claim", False, altered(row("DBR"), 5, 0),
           ("bragg", "claimed == actual and ", ""),
           ("stack", "eq(v[5], trace) && ", ""))
    yield ("DBR law", True, row("DBR"),
           ("bragg", "((1-x)/(1+x))", "((1-x)/(1-x))"),
           ("stack", "times(r,squared(plus(p,s)))", "times(r,squared(difference(p,s)))"))
    yield ("defect flank", True, row("FLANK"),
           ("bragg", "2*t < den", "2*t > den"),
           ("stack", "compare(plus(t,t),den) < 0", "compare(plus(t,t),den) > 0"))
    yield ("gap flag", True, sweep[0],
           ("bragg", "int(abs(tr) > 2)", "int(abs(tr) < 2)"),
           ("stack", "cmp(sq(tr),qi(4)) > 0", "cmp(sq(tr),qi(4)) < 0"))
    yield ("ray type", False, altered(row("RAY", 3), 0, 7),
           ("cavity", "check(kind == 2,", "check(True,"),
           ("cavity", "check(kind == 2,", "check(true,"))
    yield ("elliptic boundary", True, row("CAVITY"),
           ("cavity", "(abs(tr) < 2), \"Kogelnik", "(abs(tr) <= 2), \"Kogelnik"),
           ("cavity", "classify(tr) < 0", "classify(tr) <= 0"))
    yield ("orbit endpoint", False, altered(row("CAVITY", 4), 19, 9),
           ("cavity", "(h, t) == (final_x, final_y)", "True"),
           ("cavity", "eq(state.h, w[7]) && eq(state.t, w[8])", "true"))
    yield ("beam curvature", False, altered(row("CAVITY", 4), 16, 3),
           ("cavity", "inv_r*(x*x+z2) == x", "True"),
           ("cavity", "eq(inv, divq(x, add(z2, sq(x))))", "eq(inv, inv)"))
    yield ("Cloude rank", False, altered(row("POLAR"), 16, 3),
           ("polar", "rank == v[16]", "rank > 0"),
           ("polar", "eq(qi(rank), proof[0])", "rank > 0"))
    # The transpose contraction at t = 3/4 with a correctly reconstructed
    # LDL containing one negative pivot. All six axes and the norm pass.
    negative = (b"POLAR 1 0 0 0 0 3/4 0 0 0 0 3/4 0 0 0 0 -3/4 "
                b"3 7/16 1/16 -35/16 7/16 0 0 0 0 6 0 0 0 0 0 0 0\n")
    yield ("pivot sign", False, negative,
           ("polar", "check(d >= 0,", "check(True,"),
           ("polar", "check(d[i].n >= 0,", "check(true,"))
    zero = b" ".join(row("REJECT").split()[:18] + [b"0"]*8) + b"\n"
    yield ("negative direction", False, zero,
           ("polar", "_real(rayleigh) < 0", "_real(rayleigh) <= 0"),
           ("polar", "form.re.n < 0", "form.re.n <= 0"))
    yield ("canonical integer", False, altered(row("FRESNEL"), 0, "01"),
           ("verify", "str(x) == token", "True"),
           ("main", "**cursor != '0' || p == *cursor + 1", "true"))


def rewrite(path, destination, old, new):
    source = path.read_text()
    require(source.count(old) == 1, f"mutation point missing or ambiguous in {path} {old}")
    destination.write_text(source.replace(old, new))


def compile_c(*args):
    subprocess.run(("gcc", *SAN_FLAGS, *args), check=True)


def source_audit(directory, path, cases):
    # Always mutate pristine copies. Reuse unaffected C objects.
    py = directory / "py"
    shutil.copytree("python", py)
    objects = {}
    for source in sorted(Path("c").glob("*.c")):
        objects[source.stem] = directory / (source.stem + ".o")
        compile_c("-c", source, "-o", objects[source.stem])
    kills = Counter()
    for name, valid, payload, python_edit, c_edit in cases:
        path.write_bytes(payload)
        require(py_verdict(path) == valid, f"wrong Python baseline for {name}")
        for exe in (FAST, SAN):
            require(process_verdict(exe, path, payload) == valid, f"wrong C baseline for {name}")
        stem, old, new = python_edit
        original = Path("python") / (stem + ".py")
        changed = py / original.name
        rewrite(original, changed, old, new)
        command = (sys.executable, "-I", "-O", "-B", "-W", "error", str(py / "verify.py"))
        require(process_verdict(command, path, payload) != valid, f"Python survived {name}")
        kills["Python"] += 1
        shutil.copyfile(original, changed)

        stem, old, new = c_edit
        changed = directory / (stem + ".c")
        rewrite(Path("c") / changed.name, changed, old, new)
        binary = directory / "mutated"
        compile_c(changed, *(obj for key, obj in objects.items() if key != stem), "-o", binary)
        require(process_verdict((binary,), path, payload) != valid, f"C survived {name}")
        kills["C"] += 1
    require(kills["Python"] == kills["C"] == len(cases), "source mutation total")
    print("source mutants killed", dict(kills), flush=True)


def main():
    setup()
    static_checks()
    corpus = Path(FILES[0]).read_bytes().splitlines(keepends=True)
    with open(FILES[1], "rb") as file:
        sweep = [line for i, line in enumerate(file) if i in SWEEP_INDICES]
    require(len(corpus) == 122 and len(sweep) == len(SWEEP_INDICES), "audit inputs")
    cases = list(probes(corpus, sweep))
    with TemporaryDirectory(dir=".tmp") as tmp:
        path = Path(tmp) / "case.txt"
        source_audit(Path(tmp), path, cases)
        counts = Counter()
        seen = set()
        for category, payload in bad_records(corpus, sweep):
            require(payload not in seen, "duplicate mutation")
            seen.add(payload)
            path.write_bytes(payload)
            require(not py_verdict(path), f"Python accepted {payload[:100]!r}")
            for exe in (FAST, SAN):
                require(not process_verdict(exe, path, payload), f"{exe} accepted {payload[:100]!r}")
            counts[category] += 1
    print("record mutants killed by Python and both C builds", dict(counts))
    total = sum(counts.values()) + 2*len(cases)
    print(f"{total}/{total} killed, peak RSS {rss()} KiB")


if __name__ == "__main__":
    main()
