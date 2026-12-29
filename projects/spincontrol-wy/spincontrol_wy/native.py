"""Optional compiled fast path.

The C source is compiled once with the system C compiler into a private per-user cache directory,
keyed by a hash of the source, the flags and the compiler version.  Without a compiler (or with
``SPINCONTROL_WY_NATIVE=0``) the package falls back to NumPy and gives the same results to rounding.
"""
from __future__ import annotations

import ctypes
import hashlib
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

_SOURCE = Path(__file__).with_name("_kernels.c")
_FLAGS = ["-std=c99", "-O3", "-march=native", "-fno-math-errno", "-fno-trapping-math",
          "-ffp-contract=off", "-fPIC", "-shared"]
_state: dict = {"tried": False, "lib": None}


def _cache_dir() -> Path:
    override = os.environ.get("SPINCONTROL_WY_CACHE")
    if override:
        return Path(override)
    base = os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache")
    return Path(base) / "spincontrol_wy"


def _build() -> Path | None:
    compiler = shutil.which("gcc") or shutil.which("cc")
    if compiler is None:
        return None
    version = subprocess.run([compiler, "--version"], capture_output=True, text=True).stdout
    cpu = ""
    try:
        with open("/proc/cpuinfo", encoding="ascii", errors="replace") as handle:
            cpu = next((line for line in handle if line.startswith("flags")), "")
    except OSError:
        pass
    key = hashlib.sha256("\0".join([_SOURCE.read_text(), *_FLAGS, version, cpu]).encode())
    folder = _cache_dir()
    target = folder / f"kernels-{key.hexdigest()[:20]}.so"
    if target.exists():
        return target
    folder.mkdir(parents=True, exist_ok=True, mode=0o700)
    handle, temporary = tempfile.mkstemp(suffix=".so", dir=folder)
    os.close(handle)
    done = subprocess.run([compiler, *_FLAGS, str(_SOURCE), "-o", temporary, "-lm"],
                          capture_output=True, text=True)
    if done.returncode != 0:
        os.unlink(temporary)
        return None
    os.replace(temporary, target)
    return target


def load():
    """Return the ctypes library, or ``None`` if the native path is unavailable or disabled."""
    if os.environ.get("SPINCONTROL_WY_NATIVE", "1") == "0":
        return None
    if _state["tried"]:
        return _state["lib"]
    _state["tried"] = True
    try:
        path = _build()
        lib = None if path is None else ctypes.CDLL(str(path))
    except OSError:
        lib = None
    if lib is not None:
        size, integer = ctypes.c_ssize_t, ctypes.c_int
        array = np.ctypeslib.ndpointer(dtype=np.float64, flags="C_CONTIGUOUS")
        lib.scwy_forward.argtypes = [integer, size, size] + [array] * 6
        lib.scwy_backward.argtypes = [size, size] + [array] * 6 + [integer, array, array]
        lib.scwy_rk4_bloch_forward.argtypes = [size, size] + [array] * 5
        lib.scwy_rk4_bloch_backward.argtypes = [size, size] + [array] * 8
        for name in ("scwy_forward", "scwy_backward", "scwy_rk4_bloch_forward",
                     "scwy_rk4_bloch_backward"):
            getattr(lib, name).restype = None
    _state["lib"] = lib
    return lib
