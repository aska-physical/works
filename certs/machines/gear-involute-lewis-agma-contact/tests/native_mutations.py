"""Compile single source edits in a disposable tree and demand wrong bits."""

from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
BUILDS = ("opt", "san")
SCALAR = (
    ("m*(p+q)", "m*(p+q+1)"),
    ("12*m*q", "13*m*q"),
    ("13*GET(A)*c", "13*GET(B)*c"),
    ("GET(V1)*p +", "GET(V1)*p -"),
    ("676*(z+1)", "676*z"),
    ("4826*c", "5000*c"),
    ("p*116977", "p*117648"),
    ("2*GET(X) >= 338", "2*GET(X) > 338"),
    ("32*w <= bending", "32*w < bending"),
    ("2*w*GET(K)", "w*GET(K)"),
    ("GET(E)*w*(p+q)", "GET(E)*w*q"),
    ("(raw + 15 +", "(raw + 7 +"),
    ("sun + 2*GET(PLANET)", "sun + GET(PLANET)"),
    ("(sun + ring) %", "(sun - ring) %"),
    ("GET(WS)-carrier", "GET(WS)+carrier"),
    ("GET(TR) + GET(TC)", "GET(TR) - GET(TC)"),
    ("GET(TC)*carrier", "GET(TC)*GET(WS)"),
    ("chord > 220*", "chord >= 220*"),
)
VECTOR = (
    ("mul(get(A),c),13", "mul(get(A),c),12"),
    ("add(t,u),c", "sub(t,u),c"),
    ("scale(p,62690)", "scale(p,65000)"),
    ("scale(get(X),2)", "scale(get(X),3)"),
    ("scale(mul(w,get(K)),2)", "scale(mul(w,get(K)),3)"),
    ("mul(mul(get(E),w),total)", "mul(mul(get(E),w),q)"),
    ("broadcast(15),parity", "broadcast(7),parity"),
    ("reciprocals(count)),16", "reciprocals(count)),15"),
    ("sub(get(WR),wc)", "add(get(WR),wc)"),
    ("mul(get(TC),wc)", "mul(get(TC),get(WR))"),
    ("gt(chord,tips)", "gt(tips,chord)"),
    ("stride,out+i,n-i);", "stride,out+i,n-i-1);"),
)


def run(path, table, expected):
    proc = subprocess.run([path, "verify", table], text=True, capture_output=True,
                          check=False, timeout=60)
    errors = proc.stderr.splitlines()
    clean = all(" mismatch at row " in line or line.endswith(" differing bits")
                for line in errors)
    failed = {line.split()[0] for line in errors if " mismatch at row " in line}
    if proc.returncode != int(bool(expected)) or not expected <= failed or not clean:
        raise RuntimeError(f"{path} expected failures in {expected}\n{proc.stdout}{proc.stderr}")
    if not expected and proc.stdout.count("0 differing bits") != 3:
        raise RuntimeError("all three engines are required for mutation tests")


def check(tree, table, make):
    shutil.copy2(ROOT / "Makefile", tree)
    shutil.copytree(ROOT / "native", tree / "native")
    targets = [f"build/{kind}/gear" for kind in BUILDS]
    for kind, target in zip(BUILDS, targets, strict=True):
        shutil.copytree(ROOT / "build" / kind, tree / "build" / kind)
        run(tree / target, table, set())
    for stem, edits, expected in (("scalar", SCALAR, {"scalar"}),
                                  ("vector", VECTOR, {"AVX2", "AVX-512F"})):
        path = tree / "native" / (stem + ".c")
        original = path.read_text()
        for old, new in edits:
            if original.count(old) != 1 or old == new:
                raise ValueError(f"ambiguous mutation {old}")
            path.write_text(original.replace(old, new))
            subprocess.run([make, "-s", "--no-print-directory", "-W", f"native/{stem}.c",
                            *targets], cwd=tree, check=True, timeout=120)
            for target in targets:
                try:
                    run(tree / target, table, expected)
                except RuntimeError as problem:
                    raise RuntimeError(f"surviving mutation {old} -> {new}") from problem
        # Restore pristine objects before moving from scalar to vector faults.
        shutil.copy2(ROOT / "native" / path.name, path)
        for kind in BUILDS:
            shutil.copytree(ROOT / "build" / kind, tree / "build" / kind, dirs_exist_ok=True)
    total = len(SCALAR) + 2*len(VECTOR)
    print(f"Native mutations killed {total}/{total} per build "
          f"({len(SCALAR)} scalar, {len(VECTOR)} AVX2, {len(VECTOR)} AVX-512F), "
          "optimised and sanitised")


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check(Path(tmp), Path(sys.argv[1]).resolve(), sys.argv[2])
