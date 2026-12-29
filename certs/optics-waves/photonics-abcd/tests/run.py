"""Linux process-level parity, RSS and wall-clock measurements."""
import hashlib
import os
from pathlib import Path
import resource
import subprocess
import sys
from time import perf_counter_ns

ROOT = Path(__file__).resolve().parents[1]
FILES = ("data/certificates.txt", "data/sweep.txt")
PY_MODES = [
    (sys.executable, "-I", *flags, "python/verify.py")
    for flags in (("-B",), ("-O", "-B"), ("-B", "-W", "error"),
                  ("-O", "-B", "-W", "error"))
]
FAST = ("build/verify",)
SAN = ("build/verify-san",)


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def setup():
    os.chdir(ROOT)
    (ROOT / ".tmp").mkdir(exist_ok=True)
    os.environ.update(TMPDIR=str(ROOT / ".tmp"), OMP_NUM_THREADS="1",
                      CUDA_VISIBLE_DEVICES="", PYTHONDONTWRITEBYTECODE="1",
                      ASAN_OPTIONS="halt_on_error=1:detect_leaks=1",
                      UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1")


def rss():
    peak = max(resource.getrusage(who).ru_maxrss
               for who in (resource.RUSAGE_CHILDREN, resource.RUSAGE_SELF))
    require(peak < 250*1024, f"peak RSS {peak} KiB")
    return peak


def expected(files):
    h = hashlib.sha256()
    count = 0
    for path in files:
        with open(path, "rb") as data:
            for row in data:
                count += 1
                h.update(row)
    return f"{h.hexdigest()}  {count}\n".encode("ascii")


def timed(command, files, reference):
    start = perf_counter_ns()
    result = subprocess.run([*command, *files], capture_output=True, check=False)
    elapsed = perf_counter_ns() - start
    require(result.returncode == 0 and result.stdout == reference and not result.stderr,
            f"{command} verification failure {result.stdout!r} {result.stderr!r}")
    rss()
    return elapsed


def coverage():
    # Independent boundary checks using the factored gap polynomial.
    with open(FILES[0], "rb") as data:
        rows = data.readlines()
    require(len(set(rows)) == len(rows) == 122, "certificate coverage")
    with open(FILES[1], "rb") as data:
        total = gap_count = 0
        for i, line in enumerate(data):
            tag, j, _, gap, _, _, _, _, band = line.split()
            require(tag == b"SWEEP" and int(j) == i, "missing or repeated point")
            p2 = (i+5001)**2
            inside = (2*p2-10**8)*(p2-2*10**8) < 0
            require(int(gap) == inside, "stopband boundary")
            require(int(band) == (i > 5000) - (i < 5000), "stability boundary")
            gap_count += inside
            total += 1
    require(total == 10000 and gap_count == 7071, "sweep coverage")


def parity():
    coverage()
    reference = expected(FILES)
    for cmd in [*PY_MODES, FAST, SAN]:
        ns = timed(cmd, FILES, reference)
        print(" ".join((Path(cmd[0]).name, *cmd[1:])), ns, "ns", flush=True)
    print("6 identical outputs", reference.decode("ascii").strip())
    print("peak RSS", rss(), "KiB")


def benchmark():
    # Five fresh processes per language per workload. Alternating the
    # execution order avoids always putting the same runtime first.
    for label, files in [("certificates", FILES[:1]), ("sweep", FILES[1:]), ("both", FILES)]:
        reference = expected(files)
        samples = {PY_MODES[0]: [], FAST: []}
        for k in range(5):
            for command in list(samples)[::(-1 if k % 2 else 1)]:
                samples[command].append(timed(command, files, reference))
        py, c = (sorted(values)[2] for values in samples.values())
        hundredths = (py*100 + c//2)//c
        print(label, f"Python {py} ns, C {c} ns, "
              f"{hundredths//100}.{hundredths%100:02d}x", flush=True)
    print("peak RSS", rss(), "KiB")


if __name__ == "__main__":
    setup()
    require(sys.argv[1:] in (["parity"], ["benchmark"]), "specify parity or benchmark")
    (parity if sys.argv[1] == "parity" else benchmark)()
