# SPDX-License-Identifier: Apache-2.0
"""Wall-clock measurements on synthetic inputs. Machine dependent, so kept out of the
reproducible reports. Run alone on an idle machine.
"""
from __future__ import annotations

import platform
import statistics
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import bench1_attitude_wy as b1  # noqa: E402
import bench2_conjunction_schur as b2  # noqa: E402
from _common import sig, write  # noqa: E402
from orbitschur_flight import attitude_wy as att  # noqa: E402


def median_time(f, repeats, inner=1):
    f()
    out = []
    for _ in range(repeats):
        t = time.perf_counter()
        for _ in range(inner):
            f()
        out.append((time.perf_counter() - t) / inner)
    return statistics.median(out)


def compute():
    tumble, micro = b1.campaign()
    rates, q0 = tumble + micro, (0.5, 0.5, 0.5, 0.5)
    n = len(rates)
    flat, _ = att._flatten(rates)
    r0 = b1.dcm(q0)
    py = median_time(lambda: att.propagate(q0, rates, b1.DT), 9)
    c = median_time(lambda: att.propagate_flat(q0, flat, n, b1.DT), 51)
    c_lists = median_time(lambda: att.propagate(q0, rates, b1.DT, native=True), 9)
    rod = median_time(lambda: att.rodrigues(r0, rates, b1.DT), 9)
    rk = median_time(lambda: att.rk4(q0, rates, b1.DT, normalize=True), 9)
    state, case = b2.blackout_case()
    stations = range(len(case["stations"]))
    fast = median_time(lambda: [state.blackout_covariance((s,)) for s in stations], 51, 20)
    dense = median_time(lambda: [b2.rebuild_dense(case, (s,)) for s in stations], 51)
    lean = median_time(lambda: [b2.rebuild_structured(case, (s,)) for s in stations], 51, 4)
    k = len(stations)
    return {
        "note": "medians, one thread; not reproducible byte for byte",
        "machine": f"{platform.machine()}, {platform.python_implementation()} "
                   f"{platform.python_version()}, gcc -O3 -std=c99",
        "steps": n,
        "ns_per_step": {"wy_python": sig(py / n * 1e9, 4), "wy_c99": sig(c / n * 1e9, 4),
                        "wy_c99_with_python_list_conversion": sig(c_lists / n * 1e9, 4),
                        "rodrigues_python": sig(rod / n * 1e9, 4),
                        "rk4_python": sig(rk / n * 1e9, 4)},
        "wy_speedup_c99_over_python": sig(py / c, 4),
        "wy_speedup_c99_with_list_conversion": sig(py / c_lists, 3),
        "us_per_station_blackout_24_rows": {"woodbury": sig(fast / k * 1e6, 4),
                                            "dense_refactorization": sig(dense / k * 1e6, 4),
                                            "structured_rebuild": sig(lean / k * 1e6, 4)},
        "blackout_speedup_vs_dense": sig(dense / fast, 4),
        "blackout_speedup_vs_structured": sig(lean / fast, 4)}


if __name__ == "__main__":
    write("timing.json", compute())
