"""Rebuild the data, compare the verifiers, and exercise their boundaries."""
import ast
from hashlib import sha256
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from support import BATCHES, BUILDS, DATA, MODES, data, peak, require, run


def source_policy():
    for path in (*Path("python").glob("*.py"), *Path("tests").glob("*.py")):
        for node in ast.walk(ast.parse(path.read_bytes(), filename=str(path))):
            require(not isinstance(node, ast.Assert), f"assertion in {path}")
            if path.name == "drift.py":
                continue
            if isinstance(node, ast.Constant):
                require(type(node.value) not in (float, complex), f"inexact literal in {path}")
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                require(node.func.id not in ("float", "complex"), f"inexact cast in {path}")
    for path in (*Path("c").glob("*.[ch]"), *Path("tests").glob("*.c")):
        text = re.sub(r'/\*.*?\*/|//[^\n]*|"(?:[^"\\]|\\.)*"', "", path.read_text(), flags=re.S)
        require(not re.search(r"\b(float|double|assert)\b|\b\d+\.\d", text), f"policy in {path}")


def parity():
    raw = data()
    generated, log = run(MODES[-1] + ["python/generate.py"])
    require(not log and generated == raw, "generation mismatch")
    want = (sha256(raw).hexdigest() + "\n").encode("ascii")
    commands = [mode + ["python/verify.py"] for mode in MODES]
    commands.extend([[f"{build}/verify"] for build in BUILDS])
    for command in commands:
        out, log = run(command + [DATA])
        require(not log and out == want, f"verification mismatch {command}")
    print(f"records={len(raw.splitlines())} basis_triples=512+216 modes={len(commands)} "
          f"sha256={want.decode().strip()}", flush=True)


def boundary():
    raw = data()
    rows = raw.splitlines(keepends=True)
    first = rows[0]
    ben = [r for r in rows if r.startswith(b"bennett ")]
    reordered = rows[1]+rows[0]+b"".join(rows[2:])
    invalid = [b"", b"\n", first[:-1], first.replace(b" ", b"  ", 1),
               first.replace(b"group", b"unknown"), first.replace(b" ", b"\t", 1),
               first.replace(b" ", b"\x00", 1), first.replace(b" ", b"\xff", 1),
               first[:-1]+b"\r\n", first[:-1]+b" \n", first[:-1]+b" 0\n",
               b"group"+b" 1"*69+b"\n", b"x"*4096+b"\n", raw[:-1], raw+first,
               raw[len(first):], raw.replace(ben[1], ben[0]), reordered]
    for value in ("+1", "-0", "00", "01", "3/05", "0/2", "6/10", "1/0", "1/1",
                  "1/-1", "1//2", "3.0", "3e1", "3_0", str(2**127), str(-(2**127)),
                  "1/"+str(2**127), str(2**127-1)):
        invalid.append(first.replace(b"3/5", value.encode(), 1))
    path = Path("build/bad.txt")
    for i, bad in enumerate(invalid):
        path.write_bytes(bad)
        for command in (MODES[-1]+["python/verify.py"], *([b+"/verify"] for b in BUILDS)):
            _, err = run(command + [str(path)], 1)
            require(err.startswith("reject: "), f"unclean rejection for case {i}")
            require(("corpus fingerprint" in err) == (bad == reordered), f"wrong rejection for case {i}")
    path.unlink()
    arithmetic = dict(sum="addition overflow", min="negation overflow", product="multiplication overflow",
                      denominator="zero denominator", division="zero denominator",
                      size="matrix size", inverse="singular inverse")
    for b in BUILDS:
        run([b+"/numbers"])
        for case, message in arithmetic.items():
            _, err = run([b+"/numbers", case], 1)
            require(err.strip() == "reject: " + message, case)
    bad_sizes = ("0", "15", "65535", "65537", "-4096", "4096x", "04096")
    for command in (MODES[-1]+["python/kernel.py"], *([b+"/kernel"] for b in BUILDS)):
        for size in bad_sizes:
            run(command+[size], 2)
    print(f"boundary_cases={len(invalid)} corpus + {len(arithmetic)+1} arithmetic + "
          f"{len(bad_sizes)} batch sizes", flush=True)


def kernels(bench_only):
    for n, digest in BATCHES.items():
        baseline = None
        for mode in MODES[:1] if bench_only else MODES:
            out, log = run(mode + ["python/kernel.py", str(n)])
            require(not log and len(out) == 32*n and sha256(out).hexdigest() == digest,
                    "Python batch fingerprint")
            if baseline is None:
                baseline = out
            require(out == baseline, "Python output bytes")
        timing = ""
        for build in BUILDS[:1] if bench_only else BUILDS:
            for forced in (False, True):
                args = ["--scalar"] if forced else (["--bench"] if build == BUILDS[0] else [])
                result, log = run([build+"/kernel", *args, str(n)])
                require(result == baseline, "kernel output bytes")
                first, *values = log.splitlines()
                has_avx = "avx512f=1" in first
                backend = "avx512f" if has_avx and not forced else "scalar"
                require(first == f"N={n} avx512f={int(has_avx)} backend={backend}", "dispatch")
                if "--bench" in args:
                    timing, = values
                    require("scalar_ns=" in timing and ("speedup=" in timing) == has_avx, "timings")
                else:
                    require(not values, "extra kernel diagnostics")
        print(f"N={n} {timing} differing_bits=0", flush=True)


if __name__ == "__main__":
    bench = sys.argv[1:] == ["--bench"]
    require(bench or len(sys.argv) == 1, "usage: check.py [--bench]")
    if not bench:
        source_policy()
        parity()
        boundary()
    kernels(bench)
    peak()
