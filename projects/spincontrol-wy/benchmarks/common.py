"""Shared benchmark plumbing: one BLAS thread, fixed seeds, process pool, deterministic JSON."""
import os

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")       # small arrays: BLAS threads only add cost
os.environ.setdefault("MKL_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")

import json
import multiprocessing
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

import numpy as np

from spincontrol_wy import native

SEED = 20241225
RESULTS = ROOT / "results"


def workers():
    """Pool size; results do not depend on it."""
    override = os.environ.get("SPINCONTROL_WY_WORKERS")
    return int(override) if override else max(1, min(4, (os.cpu_count() or 2) // 2))


def parallel(function, jobs):
    """Ordered map over independent jobs.  Every job is single-threaded and seeded by its input."""
    native.load()                                          # compile once, before forking
    if workers() == 1:
        return [function(job) for job in jobs]
    with multiprocessing.get_context("fork").Pool(workers()) as pool:
        return pool.map(function, jobs, chunksize=1)


def random_start(key, n, peak, pieces=8):
    """Random piecewise-constant amplitude and random-walk phase, the same for every method."""
    rng = np.random.default_rng([SEED, *key])
    index = np.arange(n) * pieces // n
    amplitude = rng.uniform(0.8, 1.0, pieces)[index]
    phase = np.cumsum(rng.normal(scale=1.2, size=pieces))[index]
    return peak * np.column_stack([amplitude * np.cos(phase), amplitude * np.sin(phase)])


def rounded(value, digits=6):
    """Nested structure with floats cut to ``digits`` significant digits."""
    if isinstance(value, dict):
        return {str(k): rounded(v, digits) for k, v in value.items()}
    if isinstance(value, (list, tuple, np.ndarray)):
        return [rounded(v, digits) for v in value]
    if isinstance(value, (bool, np.bool_)):
        return bool(value)
    if isinstance(value, (int, np.integer)):
        return int(value)
    if isinstance(value, (float, np.floating)):
        return float(f"{float(value):.{digits}g}")
    return value


def dump(data, digits=6):
    return json.dumps(rounded(data, digits), indent=1, sort_keys=True) + "\n"


def pack(pulses):
    """Waveforms at full precision, for storage."""
    return {name: {"u": np.asarray(u), "dt": np.broadcast_to(np.asarray(dt, dtype=float), (len(u),))}
            for name, (u, dt) in pulses.items()}


def load_pulse(benchmark, name):
    entry = json.loads((RESULTS / f"{benchmark}_pulses.json").read_text())[name]
    return np.array(entry["u"]), np.array(entry["dt"])
