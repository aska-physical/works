"""Median full-grid rollout times with all supported native paths verified."""

import ctypes as ct
from pathlib import Path
import resource
from statistics import median
import sys
from time import perf_counter_ns

sys.path.insert(0, str(Path(__file__).resolve().parent / "src"))
from elasticerts.grid import pattern, rollout
from elasticerts.native import Native, PATHS, I32


def main():
    nx, ny, steps = 259, 127, 12
    repeats = 5
    args = (nx, ny, steps, 47, 97, 45)
    fields = pattern(nx, ny, 887)
    native = Native()
    reference = rollout(fields, *args)
    timings = {"Python": []}
    for path in native.paths:
        if native.run(fields, *args, path) != reference:
            raise RuntimeError(f"warmup failed for {PATHS[path]}")
        timings[PATHS[path]] = []

    initial = (I32 * len(fields))(*fields)
    work = type(initial)()
    for trial in range(repeats):
        start = perf_counter_ns()
        output = rollout(fields, *args)
        timings["Python"].append(perf_counter_ns() - start)
        if output != reference:
            raise RuntimeError("inconsistent reference")
        for path in (native.paths if trial % 2 == 0 else reversed(native.paths)):
            ct.memmove(work, initial, ct.sizeof(initial))
            start = perf_counter_ns()
            status = native.lib.ev_run(work, *args, path)
            timings[PATHS[path]].append(perf_counter_ns() - start)
            if status or work[:] != reference:
                raise RuntimeError(f"benchmark mismatch for {PATHS[path]}")

    times = {name: median(samples) for name, samples in timings.items()}
    print(f"{nx}x{ny} grid, {steps} steps, {repeats} trials, zero differing bits")
    # Keep the replay result reproducible. Send timing diagnostics to stderr.
    sys.stdout.flush()
    print("path       median_ns  vs_Python  vs_scalar   Mcell_steps/s", file=sys.stderr)
    for name, t in times.items():
        print(f"{name:<9} {t:10d} {times['Python']/t:10.2f} {times['scalar']/t:10.3f}"
              f" {nx*ny*steps*1000/t:14.3f}", file=sys.stderr)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform == "darwin":
        peak //= 1024
    print(f"peak RSS {peak} KiB", file=sys.stderr)


if __name__ == "__main__":
    main()
