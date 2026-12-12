"""Linux CLI benchmark. Measure child wall time and wait4 peak resident set."""
from hashlib import sha256
import os
from pathlib import Path
import sys
from tempfile import TemporaryFile
from time import perf_counter_ns


def measure(command, expected):
    env = {**os.environ, "OMP_NUM_THREADS": "1", "CUDA_VISIBLE_DEVICES": ""}
    with TemporaryFile(dir="build") as out:
        actions = [(os.POSIX_SPAWN_DUP2, out.fileno(), 1)]
        start = perf_counter_ns()
        pid = os.posix_spawn(command[0], command, env, file_actions=actions)
        _, status, usage = os.wait4(pid, 0)
        elapsed = perf_counter_ns() - start
        out.seek(0)
        data = out.read()
    if status or (expected is not None and data != expected):
        raise RuntimeError(f"failed or mismatched command {command}")
    if not 0 < usage.ru_maxrss < 250 * 1024:
        raise RuntimeError(f"RSS outside budget for {command}")
    return elapsed, usage.ru_maxrss, data


def bench(label, py, c, expected=None):
    timings = [[], []]
    peaks = [0, 0]
    for iteration in range(4):
        for j in (0, 1) if iteration % 2 == 0 else (1, 0):
            elapsed, rss, expected = measure((py, c)[j], expected)
            peaks[j] = max(peaks[j], rss)
            if iteration:
                timings[j].append(elapsed)
    a, b = (sorted(times)[1] for times in timings)
    ratio = (100*a + b//2)//b
    print(label, "Python and C times (ns)", *timings)
    print(f"median {a} / {b} ns, speedup {ratio//100}.{ratio%100:02}x, "
          f"peak RSS {peaks[0]} / {peaks[1]} KiB")
    return max(peaks)


if __name__ == "__main__":
    if not sys.platform.startswith("linux"):
        sys.exit("ru_maxrss requires Linux KiB units for this benchmark")
    python = [sys.executable, "-I", "-B"]
    path = "corpus/certificates.txt"
    digest = (sha256(Path(path).read_bytes()).hexdigest() + "\n").encode()
    corpus = bench("verify", python + ["python/verify.py", path], ["build/verify", path], digest)
    sweep = bench("sweep", python + ["python/sweep.py"], ["build/sweep"])
    print("overall peak RSS (KiB)", max(corpus, sweep))
