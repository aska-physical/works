# SPDX-License-Identifier: Apache-2.0
"""Rank-1 Householder-WY attitude propagation and exact fixed-point deadband analysis.

One body-rate sample w held for dt rotates by theta = |w| dt about n = w/|w|. On spinors

    exp(-i theta/2 n.sigma) = p (I - (1 - q) u u*),
    p = exp(i theta/2),  q = exp(-i theta),  u u* = (I + n.sigma)/2.

p is a global phase, so the rank-1 factor G = I - (1 - q) u u* already gives the full SO(3)
rotation. The propagator applies the SU(2) form as an increment,

    U <- U + U (step - I),   step - I = (cos h - 1) I - i sin(h) n.sigma,  h = theta/2,

where cos h - 1 and sin h are the real and imaginary parts of expm1(i h). The increment keeps
full relative accuracy as h -> 0, never divides by |w|, and can therefore be accumulated with
compensated summation. Quaternions (w, x, y, z) are stored scalar first, body rates multiply
on the right, and U = w I - i (x sx + y sy + z sz).

Mathematical research prototype on synthetic scenarios. NOT flight-certified avionics.
"""
from __future__ import annotations

import ctypes
import math
from dataclasses import dataclass
from fractions import Fraction as F

from ._native import library
from .exact import GaussQ

ARCSEC = 648000 / math.pi
Q15_ONE = 32768
MASK64 = (1 << 64) - 1


# ---------------------------------------------------------------- floating point

def one_minus_q(gamma: float, theta: float) -> complex:
    """1 - exp(-gamma - i theta) = -expm1(-gamma - i theta), free of cancellation."""
    s = math.sin(0.5 * theta)
    em1 = math.expm1(-gamma)
    return complex(2.0 * s * s - em1 * math.cos(theta), (1.0 + em1) * math.sin(theta))


def half_step(w, dt: float) -> tuple[float, float, float, float]:
    """(cos h - 1, sin(h) n) for h = |w| dt / 2. Defined for every finite w, including 0."""
    hx, hy, hz = 0.5 * dt * w[0], 0.5 * dt * w[1], 0.5 * dt * w[2]
    h2 = hx * hx + hy * hy + hz * hz
    if h2 < 1e-8:
        k = 1.0 - h2 / 6.0 + h2 * h2 / 120.0
        d0 = -0.5 * h2 + h2 * h2 / 24.0
    else:
        h = math.sqrt(h2)
        s = math.sin(0.5 * h)
        k = math.sin(h) / h
        d0 = -2.0 * s * s
    return d0, k * hx, k * hy, k * hz


def _increment(q, d):
    return (q[0] * d[0] - q[1] * d[1] - q[2] * d[2] - q[3] * d[3],
            q[1] * d[0] + q[0] * d[1] + q[2] * d[3] - q[3] * d[2],
            q[2] * d[0] + q[0] * d[2] + q[3] * d[1] - q[1] * d[3],
            q[3] * d[0] + q[0] * d[3] + q[1] * d[2] - q[2] * d[1])


def _check_rates(rates, dt):
    if not (math.isfinite(dt) and dt > 0):
        raise ValueError("dt must be positive and finite")
    for w in rates:
        if len(w) != 3 or not all(map(math.isfinite, w)):
            raise ValueError("each rate needs three finite components")


def _check_unit(q):
    if len(q) != 4 or not all(map(math.isfinite, q)):
        raise ValueError("a quaternion needs four finite components")
    if abs(math.fsum(x * x for x in q) - 1.0) > 1e-6:
        raise ValueError("the initial quaternion must have unit norm")


def propagate(q0, rates, dt: float, *, native: bool = False) -> tuple[float, ...]:
    """Propagate q0 through body rates (rad/s) held for dt seconds each.

    ``native=True`` runs the C99 kernel, which returns the same bits.
    """
    _check_unit(q0)
    if native:
        flat, n = _flatten(rates)
        q = (ctypes.c_double * 4)(*q0)
        carry = (ctypes.c_double * 4)()
        if library().osf_wy_propagate(flat, n, dt, q, carry):
            raise ValueError("rates and dt must be finite, dt positive")
        return tuple(q)
    _check_rates(rates, dt)
    q, carry = list(map(float, q0)), [0.0] * 4
    for w in rates:
        for j, inc in enumerate(_increment(q, half_step(w, dt))):
            y = inc - carry[j]
            t = q[j] + y
            carry[j] = (t - q[j]) - y
            q[j] = t
    return tuple(q)


def _flatten(rates):
    n = len(rates)
    if any(len(w) != 3 for w in rates):
        raise ValueError("each rate needs three components")
    return (ctypes.c_double * (3 * n))(*(x for w in rates for x in w)), n


def propagate_flat(q0, flat, n: int, dt: float) -> tuple[float, ...]:
    """C99 kernel on a prepared ctypes buffer, with no per-call conversion cost."""
    q = (ctypes.c_double * 4)(*q0)
    if library().osf_wy_propagate(flat, n, dt, q, (ctypes.c_double * 4)()):
        raise ValueError("rates and dt must be finite, dt positive")
    return tuple(q)


def rank1_factor(w, dt: float, gamma: float = 0.0):
    """The 2x2 complex factor G = I - (1 - q) u u*, returned with the SU(2) phase p.

    The axis is undefined at zero rate. There q = 1, so G = I for any choice.
    """
    rate = math.hypot(*w)
    if rate == 0.0 and gamma == 0.0:
        return ((1 + 0j, 0j), (0j, 1 + 0j)), 1 + 0j
    if rate == 0.0:
        raise ValueError("a damped factor needs an axis")
    x, y, z = (c / rate for c in w)
    beta = one_minus_q(gamma, rate * dt)
    half = 0.5 * beta
    g = ((1 - half * (1 + z), -half * complex(x, -y)),
         (-half * complex(x, y), 1 - half * (1 - z)))
    h = 0.5 * rate * dt
    return g, complex(math.cos(h), math.sin(h))


def quaternion_to_su2(q):
    w, x, y, z = q
    return ((complex(w, -z), complex(-y, -x)), (complex(y, -x), complex(w, z)))


def polar_unitary(a):
    """Nearest unitary to a nonsingular 2x2 complex matrix (closed-form polar factor)."""
    (p, q), (r, s) = a
    det = p * s - q * r
    if det == 0:
        raise ValueError("singular matrix has no unique unitary polar factor")
    phase = det / abs(det)
    b = ((p + phase * s.conjugate(), q - phase * r.conjugate()),
         (r - phase * q.conjugate(), s + phase * p.conjugate()))
    scale = math.sqrt(abs(b[0][0] * b[1][1] - b[0][1] * b[1][0]))
    return tuple(tuple(v / scale for v in row) for row in b)


# ---------------------------------------------------------------- baselines

def rodrigues(r0, rates, dt: float, *, guard: bool = True):
    """Textbook direction-cosine update R <- R (I + sin K + (1 - cos) K^2).

    Without ``guard`` the axis normalisation divides by zero at zero rate.
    """
    r = [list(row) for row in r0]
    for wx, wy, wz in rates:
        rate = math.sqrt(wx * wx + wy * wy + wz * wz)
        if guard and rate == 0.0:
            continue
        x, y, z = wx / rate, wy / rate, wz / rate
        th = rate * dt
        s, c = math.sin(th), math.cos(th)
        v = 1.0 - c
        m = ((c + x * x * v, x * y * v - z * s, x * z * v + y * s),
             (y * x * v + z * s, c + y * y * v, y * z * v - x * s),
             (z * x * v - y * s, z * y * v + x * s, c + z * z * v))
        r = [[row[0] * m[0][j] + row[1] * m[1][j] + row[2] * m[2][j] for j in range(3)]
             for row in r]
    return r


def rk4(q0, rates, dt: float, *, normalize: bool):
    """Classical RK4 on dq/dt = q (0, w)/2 with the rate held over each step."""
    q = list(map(float, q0))
    for w in rates:
        d = (0.0, 0.5 * w[0], 0.5 * w[1], 0.5 * w[2])
        k1 = _increment(q, d)
        k2 = _increment([a + 0.5 * dt * b for a, b in zip(q, k1)], d)
        k3 = _increment([a + 0.5 * dt * b for a, b in zip(q, k2)], d)
        k4 = _increment([a + dt * b for a, b in zip(q, k3)], d)
        q = [a + dt / 6.0 * (b + 2.0 * c + 2.0 * e + f)
             for a, b, c, e, f in zip(q, k1, k2, k3, k4)]
        if normalize:
            n = math.sqrt(q[0] * q[0] + q[1] * q[1] + q[2] * q[2] + q[3] * q[3])
            q = [a / n for a in q]
    return tuple(q)


# ---------------------------------------------------------------- Q1.15 propagation

Q15_MODES = {"naive": 0, "dither": 1, "feedback": 2}


def _clamp15(v: int) -> int:
    return max(-32767, min(32767, v))


def propagate_q15(q0, rates, dt: float, mode: str, *, seed: int = 0x9E3779B97F4A7C15,
                  native: bool = False) -> tuple[int, int, int, int]:
    """Q1.15 quaternion propagation from integer state q0 (units of 2^-15).

    naive     rate increments and products rounded to nearest Q1.15 values
    dither    increments kept at 31 bits, unbiased random rounding, norm servo
    feedback  increments kept at 31 bits, rounding residue carried forward, norm servo
    """
    if mode not in Q15_MODES:
        raise ValueError(f"unknown mode {mode!r}")
    if len(q0) != 4 or any(not isinstance(v, int) or abs(v) > 32767 for v in q0):
        raise ValueError("Q1.15 state needs four integers within +-32767")
    if not 0 < seed <= MASK64:
        raise ValueError("seed must be a nonzero 64-bit integer")
    if native:
        flat, n = _flatten(rates)
        q = (ctypes.c_int32 * 4)(*q0)
        rng = ctypes.c_uint64(seed)
        if library().osf_q15_propagate(flat, n, dt, q, (ctypes.c_int64 * 4)(),
                                       ctypes.byref(rng), Q15_MODES[mode]):
            raise ValueError("invalid rates, dt or per-step angle")
        return tuple(q)
    _check_rates(rates, dt)
    if any(0.5 * dt * abs(c) > 0.5 for w in rates for c in w):
        raise ValueError("invalid rates, dt or per-step angle")
    q, residue, x = list(q0), [0] * 4, seed
    for w in rates:
        d = [round(v * 2147483648.0) for v in half_step(w, dt)]
        if mode == "naive":
            d = [(v + 32768) >> 16 for v in d]
            q = [_clamp15(a + ((b + 16384) >> 15)) for a, b in zip(q, _increment(q, d))]
            continue
        e = (1 << 30) - sum(v * v for v in q)
        new = []
        for j, a in enumerate(_increment(q, d)):
            t = a + ((q[j] * e) >> 6)
            if mode == "dither":
                x ^= x >> 12
                x ^= (x << 25) & MASK64
                x ^= x >> 27
                inc = (t + (((x * 0x2545F4914F6CDD1D) & MASK64) >> 33)) >> 31
            else:
                t += residue[j]
                inc = (t + (1 << 30)) >> 31
                residue[j] = t - (inc << 31)
            v = _clamp15(q[j] + inc)
            if v != q[j] + inc:
                residue[j] = 0
            new.append(v)
        q = new
    return tuple(q)


# ---------------------------------------------------------------- exact deadband oracle

ROUNDING = ("away", "even", "up", "trunc", "floor")


def round_exact(x: F, mode: str) -> int:
    """Round a rational to an integer. away/even/up are nearest with that tie rule."""
    lo, r = divmod(x.numerator, x.denominator)
    if mode == "floor":
        return lo
    if mode == "trunc":
        return lo + int(x < 0 and r != 0)
    twice = 2 * r - x.denominator
    if twice:
        return lo + int(twice > 0)
    if mode == "even":
        return lo + (lo & 1)
    if mode == "away":
        return lo + int(x > 0)
    if mode == "up":
        return lo + 1
    raise ValueError(f"unknown rounding mode {mode!r}")


@dataclass(frozen=True)
class StickyInterval:
    """All integer fixed points lo..hi of x -> round(q x)."""

    lo: int
    hi: int

    @property
    def radius(self) -> int:
        return max(-self.lo, self.hi)

    @property
    def count(self) -> int:
        return self.hi - self.lo + 1


def sticky_interval(q, mode: str = "away") -> StickyInterval:
    """Closed-form trap of the decay x -> round(q x), 0 < q < 1, in LSB.

    A decay by 1 - q moves a stored value only if the change is at least half an LSB.
    Values with (1 - q)|x| below 1/2 never move, so an error loop with gain 1 - q stops
    at R = floor(1 / (2 (1 - q))) LSB instead of zero.
    """
    q = F(q)
    if not 0 < q < 1:
        raise ValueError("q must lie strictly between 0 and 1")
    a = 1 / (2 * (1 - q))
    r = math.floor(a)
    if mode == "away":
        return StickyInterval(-r, r)
    if mode == "even":
        e = r - int(a == r and r % 2 == 1)
        return StickyInterval(-e, e)
    if mode == "up":
        return StickyInterval(1 - math.ceil(a), r)
    if mode == "trunc":
        return StickyInterval(0, 0)
    if mode == "floor":
        return StickyInterval(1 - math.ceil(2 * a), 0)
    raise ValueError(f"unknown rounding mode {mode!r}")


def stochastic_survival(q, x0: int, steps: int) -> list[F]:
    """Exact P(X_t != 0), t = 0..steps, for unbiased stochastic rounding of X <- q X."""
    q = F(q)
    if not 0 < q < 1:
        raise ValueError("q must lie strictly between 0 and 1")
    law, out = {x0: F(1)}, []
    for _ in range(steps + 1):
        out.append(1 - law.get(0, F(0)))
        nxt: dict[int, F] = {}
        for x, mass in law.items():
            lo = math.floor(q * x)
            up = q * x - lo
            for y, pr in ((lo, 1 - up), (lo + 1, up)):
                if pr:
                    nxt[y] = nxt.get(y, F(0)) + mass * pr
        law = nxt
    return out


def q15_rate_deadband() -> F:
    """Largest per-step angle component (rad) that naive Q1.15 always discards.

    The half angle must reach half an LSB, so |w_k| dt / 2 < 2^-16 gives |w_k| dt < 2^-15.
    """
    return F(1, 1 << 15)


# ---------------------------------------------------------------- exact Q[i] oracle

def exact_projector(axis):
    """u u* = (I + n.sigma)/2 over Q[i] for a rational unit axis n."""
    x, y, z = map(F, axis)
    if x * x + y * y + z * z != 1:
        raise ValueError("axis must be an exact rational unit vector")
    return ((GaussQ((1 + z) / 2), GaussQ(x / 2, -y / 2)),
            (GaussQ(x / 2, y / 2), GaussQ((1 - z) / 2)))


def exact_factor(axis, q: GaussQ):
    """G = I - (1 - q) u u* over Q[i]."""
    p = exact_projector(axis)
    b = 1 - GaussQ.of(q)
    return tuple(tuple(int(i == j) - b * p[i][j] for j in range(2)) for i in range(2))


def mat_mul(a, b):
    return tuple(tuple(sum((a[i][k] * b[k][j] for k in range(len(b))), GaussQ())
                       for j in range(len(b[0]))) for i in range(len(a)))


def adjoint(a):
    return tuple(tuple(a[i][j].conjugate() for i in range(len(a))) for j in range(len(a[0])))


def exact_quaternion_step(q, axis, c, s):
    """q (x) (c, s n) over Q, for rational c^2 + s^2 = 1."""
    if F(c) ** 2 + F(s) ** 2 != 1:
        raise ValueError("(c, s) must lie on the rational unit circle")
    inc = _increment(q, (F(c) - 1, *(F(s) * F(n) for n in axis)))
    return tuple(a + b for a, b in zip(q, inc))


def compact_wy(factors):
    """Compact form of prod_j (I - b_j u_j u_j*) = I - U T U* over Q[i].

    Returns (U columns, T) with T upper triangular. Zero columns are allowed.
    """
    cols, t = [], []
    for b, u in factors:
        b, u = GaussQ.of(b), [GaussQ.of(v) for v in u]
        k = len(cols)
        g = [sum((c[i].conjugate() * u[i] for i in range(len(u))), GaussQ()) for c in cols]
        last = [-(b * sum((t[i][j] * g[j] for j in range(k)), GaussQ())) for i in range(k)]
        t = [row + [v] for row, v in zip(t, last)] + [[GaussQ()] * k + [b]]
        cols.append(u)
    return cols, t


def aligned_condition(q, n: int) -> F:
    """Exact kappa_2 of (I - (1 - q) u u*)^n for a real damping factor 0 < q < 1.

    The eigenvalues are q^n on u and 1 on its complement, so kappa_2 = q^-n.
    """
    q = F(q)
    if not 0 < q < 1:
        raise ValueError("q must lie strictly between 0 and 1")
    return 1 / q ** n
