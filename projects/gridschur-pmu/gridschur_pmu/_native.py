"""Build and load the C99 kernels.

The library is compiled on first use into a private temporary directory that is
removed as soon as it is loaded, so nothing is written to the package.  Without a
C compiler `lib()` returns None and callers fall back to NumPy.
"""
import ctypes
import os
import shutil
import subprocess
import tempfile

import numpy as np

_SOURCE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_kernels.c")
_BASE = ["-std=c99", "-O3", "-ffp-contract=fast", "-fPIC", "-shared"]
_state = {"lib": None, "tried": False, "flags": None}


def _load():
    # Idle OpenMP workers should sleep, not spin, when the machine is shared.
    os.environ.setdefault("OMP_WAIT_POLICY", "PASSIVE")
    cc = os.environ.get("CC") or shutil.which("gcc") or shutil.which("cc")
    if not cc or os.environ.get("GRIDSCHUR_NO_NATIVE"):
        return None
    for extra in (["-march=native", "-fopenmp"], ["-fopenmp"], []):
        with tempfile.TemporaryDirectory(prefix="gridschur_") as tmp:
            so = os.path.join(tmp, "kernels.so")
            cmd = [cc, *_BASE, *extra, "-o", so, _SOURCE, "-lm"]
            if subprocess.run(cmd, capture_output=True, check=False).returncode:
                continue
            try:
                handle = ctypes.CDLL(so)
            except OSError:
                continue
            _state["flags"] = " ".join(_BASE + extra)
            return handle
    return None


def lib():
    if not _state["tried"]:
        _state["tried"] = True
        _state["lib"] = _load()
    return _state["lib"]


def flags():
    lib()
    return _state["flags"]


def threads(requested=None, work=None):
    """Worker threads: the request, else half the logical CPUs (physical cores), or
    one thread when `work`, the number of line-flow evaluations, is too small to share."""
    if requested:
        return int(requested)
    if work is not None and work < 2_000_000:
        return 1
    return max(1, (os.cpu_count() or 2) // 2)


def ptr(a):
    """Pointer to a C-contiguous array (None maps to NULL)."""
    if a is None:
        return None
    if not a.flags["C_CONTIGUOUS"]:
        raise ValueError("native kernels need C-contiguous arrays")
    return a.ctypes.data_as(ctypes.c_void_p)


i64 = ctypes.c_int64
dbl = ctypes.c_double


def as_sets(sets, lines):
    """Validate line indices before converting them to the native layout."""
    s = np.atleast_2d(np.asarray(sets))
    if s.ndim != 2:
        raise ValueError("expected a batch of same-size outage sets")
    if s.size and (s.dtype.kind not in "iu" or s.min() < 0 or s.max() >= lines):
        raise ValueError("outage sets must contain valid integer line indices")
    return np.ascontiguousarray(s, dtype=np.int32)
