# SPDX-License-Identifier: Apache-2.0
"""Exact scalars used by the oracles: Gaussian rationals and logarithms of rationals.

Mathematical research prototype on synthetic scenarios. NOT flight-certified.
"""
from __future__ import annotations

import math
from fractions import Fraction as F


class GaussQ:
    """An element a + bi of Q[i]."""

    __slots__ = ("re", "im")

    def __init__(self, re=0, im=0):
        self.re, self.im = F(re), F(im)

    @staticmethod
    def of(x) -> "GaussQ":
        return x if isinstance(x, GaussQ) else GaussQ(x)

    def __add__(self, o):
        o = GaussQ.of(o)
        return GaussQ(self.re + o.re, self.im + o.im)

    __radd__ = __add__

    def __neg__(self):
        return GaussQ(-self.re, -self.im)

    def __sub__(self, o):
        return self + (-GaussQ.of(o))

    def __rsub__(self, o):
        return GaussQ.of(o) - self

    def __mul__(self, o):
        o = GaussQ.of(o)
        return GaussQ(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    __rmul__ = __mul__

    def conjugate(self):
        return GaussQ(self.re, -self.im)

    def norm2(self) -> F:
        return self.re * self.re + self.im * self.im

    def __eq__(self, o):
        if not isinstance(o, (GaussQ, int, F)):
            return NotImplemented
        o = GaussQ.of(o)
        return self.re == o.re and self.im == o.im

    def __hash__(self):
        return hash((self.re, self.im))

    def __repr__(self):
        return f"({self.re} + {self.im}i)"


def _factor(n: int) -> dict[int, int]:
    """Prime factorisation of n >= 1 by trial division (small structured inputs)."""
    out: dict[int, int] = {}
    p = 2
    while p * p <= n:
        while n % p == 0:
            out[p] = out.get(p, 0) + 1
            n //= p
        p += 1 if p == 2 else 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


_factor_cache: dict[int, dict[int, int]] = {}


class LogForm:
    """A sum of c_p * log(p) over primes p, with rational c_p.

    Logs of distinct primes are linearly independent over Q (unique factorisation),
    so two forms are equal as real numbers exactly when their coefficients agree.
    That makes every identity between finite Shannon quantities with rational masses
    decidable without floating point.
    """

    __slots__ = ("c",)

    def __init__(self, c=None):
        self.c = {p: v for p, v in (c or {}).items() if v}

    @classmethod
    def log(cls, x, weight=1) -> "LogForm":
        """weight * log(x) for rational x > 0."""
        x, weight = F(x), F(weight)
        if x <= 0:
            raise ValueError("log needs a positive rational")
        out: dict[int, F] = {}
        for n, sign in ((x.numerator, 1), (x.denominator, -1)):
            if n not in _factor_cache:
                _factor_cache[n] = _factor(n)
            for p, e in _factor_cache[n].items():
                out[p] = out.get(p, F(0)) + sign * e * weight
        return cls(out)

    def __add__(self, o):
        out = dict(self.c)
        for p, v in o.c.items():
            out[p] = out.get(p, F(0)) + v
        return LogForm(out)

    def scale(self, k) -> "LogForm":
        return LogForm({p: v * F(k) for p, v in self.c.items()})

    def __neg__(self):
        return self.scale(-1)

    def __sub__(self, o):
        return self + (-o)

    def __eq__(self, o):
        return isinstance(o, LogForm) and self.c == o.c

    def __hash__(self):
        return hash(frozenset(self.c.items()))

    def is_zero(self) -> bool:
        return not self.c

    def rational_bits(self) -> F | None:
        """The value in bits if it is rational, else None."""
        if any(p != 2 for p in self.c):
            return None
        return self.c.get(2, F(0))

    def bits(self) -> float:
        return math.fsum(float(v) * math.log2(p) for p, v in self.c.items())

    def __repr__(self):
        return " + ".join(f"({v})*log({p})" for p, v in sorted(self.c.items())) or "0"
