"""Checked ctypes bindings. All native results are computed in separate storage."""

import ctypes as ct
from fractions import Fraction
from math import lcm
from pathlib import Path


I32, I64, Size = ct.c_int32, ct.c_int64, ct.c_size_t
P64 = ct.POINTER(I64)
LIB = Path(__file__).resolve().parents[2] / "build" / "libev.so"
PATHS = {1: "scalar", 2: "AVX2", 4: "AVX-512F"}


def _int(value, bits=64):
    if type(value) is Fraction and value.denominator == 1:
        value = value.numerator
    if type(value) is not int or not -(1 << (bits-1)) <= value < (1 << (bits-1)):
        raise ValueError("expected a representable integer")
    return value


def _scaled(values):
    if any(type(x) not in (int, Fraction) for x in values):
        raise TypeError("exact rationals required")
    den = lcm(*(x.denominator for x in values))
    return [_int(den*x) for x in values], _int(den)


def _matrix(a):
    return [x for row in a for x in row]


def _match_minors(values, scale, ldl):
    minors = tuple(Fraction(m, scale**k) for k, m in enumerate(values, 1))
    positive = all(m > 0 for m in minors)
    end = next((k for k, m in enumerate(minors, 1) if m <= 0), len(minors))
    if positive != ldl["positive"] or minors[:end] != ldl["minors"]:
        raise ArithmeticError("native determinant mismatch")


class Native:
    def __init__(self, library=LIB):
        lib = ct.CDLL(str(library))
        lib.ev_paths.argtypes = []
        lib.ev_paths.restype = ct.c_uint
        lib.ev_run.argtypes = [ct.POINTER(I32), Size, Size, Size, I32, I32, I32, ct.c_int]
        lib.ev_minors.argtypes = [P64] * 5
        lib.ev_rayleigh.argtypes = [I64] * 4
        lib.ev_scattering.argtypes = [I64, I64, P64, ct.c_int, P64, I64]
        for fn in (lib.ev_run, lib.ev_minors, lib.ev_rayleigh, lib.ev_scattering):
            fn.restype = ct.c_int
        self.lib = lib
        self.paths = tuple(path for path in PATHS if lib.ev_paths() & path)
        if 1 not in self.paths:
            raise RuntimeError("missing scalar path")

    def run(self, fields, nx, ny, steps, a, b, c, path):
        if any(type(k) is not int or not 0 <= k <= Size(-1).value for k in (nx, ny, steps)):
            raise ValueError("invalid size")
        if len(fields) != 5*nx*ny or any(type(x) is not int or not -2**31 <= x < 2**31
                                        for x in fields):
            raise ValueError("expected five int32 planes")
        data = (I32 * len(fields))(*fields)
        status = self.lib.ev_run(data, nx, ny, steps, *(_int(k, 32) for k in (a,b,c,path)))
        if status == 5:
            raise OverflowError("native range check failed")
        if status:
            raise ValueError(f"native step rejected, status {status}")
        return data[:]

    def elastic(self, material, direction, acoustic):
        entries, den = _scaled(_matrix(material["matrix"]))
        v, d = _scaled(direction)
        if len(entries) != 36 or len(v) != 3:
            raise ValueError("invalid tensor or direction size")
        gamma, cm, gm = (I64*9)(), (I64*6)(), (I64*3)()
        if not self.lib.ev_minors((I64*36)(*entries), (I64*3)(*v), gamma, cm, gm):
            raise ValueError("native matrix domain")
        scale = den*d*d
        if [Fraction(x, scale) for x in gamma] != _matrix(acoustic["matrix"]):
            raise ArithmeticError("native Christoffel mismatch")
        _match_minors(cm, den, material["ldl"])
        _match_minors(gm, scale, acoustic["ldl"])

    def rayleigh(self, nu, interval):
        if type(nu) not in (int, Fraction) or len(interval) != 2:
            raise ValueError("invalid root claim")
        lo, hi = (_int(x * 2**49) for x in interval)
        if not self.lib.ev_rayleigh(_int(nu.numerator), _int(nu.denominator), lo, hi):
            raise ValueError("native root rejection")

    def scattering(self, z1, z2, layers, R, T):
        packed = []
        for z, cosine, sine in layers:
            nums, den = _scaled((cosine, sine))
            packed.extend((_int(z), *nums, den))
        if len(R) != 2 or len(T) != 2:
            raise ValueError("expected two complex amplitudes")
        amps, d = _scaled((*R, *T))
        if not self.lib.ev_scattering(_int(z1), _int(z2), (I64*len(packed))(*packed),
                                      _int(len(packed)//4, 32), (I64*4)(*amps), d):
            raise ValueError("native scattering rejection")
