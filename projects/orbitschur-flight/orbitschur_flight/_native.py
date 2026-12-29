# SPDX-License-Identifier: Apache-2.0
"""Compile and load the C99 kernels. Synthetic research use only, not flight software."""
from __future__ import annotations

import ctypes
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

SOURCE = Path(__file__).resolve().parent / "csrc" / "wy_attitude.c"
CFLAGS = ("-std=c99", "-O3", "-fPIC", "-shared", "-Wall", "-Wextra", "-Werror")
_cache: dict[str, ctypes.CDLL] = {}


def build(output: Path) -> None:
    """Compile the shared library to ``output``. Raises RuntimeError on failure."""
    compiler = os.environ.get("CC") or shutil.which("gcc") or shutil.which("cc")
    if not compiler:
        raise RuntimeError("no C compiler found; set CC or use the Python kernels")
    done = subprocess.run([compiler, *CFLAGS, str(SOURCE), "-o", str(output), "-lm"],
                          capture_output=True, text=True, check=False)
    if done.returncode:
        raise RuntimeError(f"C build failed:\n{done.stderr}")


def library() -> ctypes.CDLL:
    """Build once per process in a private directory, load, and declare signatures."""
    if "lib" in _cache:
        return _cache["lib"]
    with tempfile.TemporaryDirectory(prefix="orbitschur_") as folder:
        target = Path(folder) / "libwy_attitude.so"
        build(target)
        lib = ctypes.CDLL(str(target))  # stays mapped after the file is removed
    f64, i32, i64, u64 = (ctypes.POINTER(t) for t in (
        ctypes.c_double, ctypes.c_int32, ctypes.c_int64, ctypes.c_uint64))
    lib.osf_one_minus_q.argtypes = [ctypes.c_double, ctypes.c_double, f64]
    lib.osf_one_minus_q.restype = None
    lib.osf_wy_propagate.argtypes = [f64, ctypes.c_size_t, ctypes.c_double, f64, f64]
    lib.osf_wy_propagate.restype = ctypes.c_int
    lib.osf_q15_propagate.argtypes = [f64, ctypes.c_size_t, ctypes.c_double, i32, i64, u64,
                                      ctypes.c_int]
    lib.osf_q15_propagate.restype = ctypes.c_int
    _cache["lib"] = lib
    return lib
