# SPDX-License-Identifier: Apache-2.0
"""Shared benchmark plumbing. Synthetic scenarios only, not flight-certified."""
from __future__ import annotations

import json
import multiprocessing
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from orbitschur_flight import DISCLAIMER  # noqa: E402


def sig(x: float, digits: int = 5) -> float:
    """Round to significant digits so reports carry no meaningless trailing bits."""
    return float(f"{x:.{digits}g}")


def encode(report: dict) -> bytes:
    body = {"disclaimer": DISCLAIMER, **report}
    return (json.dumps(body, indent=1, sort_keys=True, allow_nan=False) + "\n").encode()


def write(name: str, report: dict) -> None:
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / name).write_bytes(encode(report))
    print(f"wrote results/{name}")


def pmap(fn, tasks, workers: int = 4):
    """Ordered map over independent argument tuples in forked processes.

    Every task owns its seed, so the result does not depend on the worker count.
    """
    tasks = list(tasks)
    workers = min(workers, len(tasks), os.cpu_count() or 1)
    if workers < 2 or "fork" not in multiprocessing.get_all_start_methods():
        return [fn(*t) for t in tasks]
    context = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(workers, mp_context=context) as pool:
        return [f.result() for f in [pool.submit(fn, *t) for t in tasks]]
