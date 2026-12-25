# SPDX-License-Identifier: Apache-2.0
"""Correlated multi-station conjunction fusion and a non-Gaussian fault audit.

A conjunction has a relative position x at closest approach with prior N(m0, P0). Stations
S report y_S = H_S x + noise with covariance Sigma_SS, whose off-diagonal blocks carry the
shared thermospheric-drag and solar-flux error. The posterior precision is

    P^-1 = P0^-1 + H_S^T Sigma_SS^-1 H_S.

``StationFusion`` changes S one station at a time. Eliminating a new station against the
noise already present (Schur complement) leaves an innovation row with independent noise,
so P changes by a Woodbury update whose rank is the number of new rows.

Second moments decide everything only while the noise is Gaussian. ``grounding_audit``
measures, exactly, what a score loses when that assumption fails.

Mathematical research prototype on synthetic scenarios. NOT operational space-traffic
software.
"""
from __future__ import annotations

import math
from fractions import Fraction as F
from operator import mul

from ._linalg import add, inverse_spd, ldl, matmul, matvec, solve_ldl, transpose
from .exact import LogForm


# ---------------------------------------------------------------- noise and direct fusion

def shared_noise(sigmas, loadings, rho):
    """Sigma_ij = s_i s_j [ (1 - rho |c_i|^2) delta_ij + rho c_i . c_j ].

    ``loadings`` holds c_i, the exposure of row i to the drag and flux errors, |c_i| <= 1.
    Marginal variances stay s_i^2 for every rho, so ignoring rho changes only correlation.
    """
    if not 0 <= rho < 1:
        raise ValueError("rho must lie in [0, 1)")
    if len(sigmas) != len(loadings) or any(not s > 0 for s in sigmas):
        raise ValueError("need one positive sigma per loading")
    if any(sum(v * v for v in c) > 1 + 1e-12 for c in loadings):
        raise ValueError("loadings must have norm at most one")
    n = len(sigmas)
    out = [[0] * n for _ in range(n)]
    for i, (si, ci) in enumerate(zip(sigmas, loadings)):
        out[i][i] = si * si
        for j in range(i):
            out[i][j] = out[j][i] = si * sigmas[j] * (rho * sum(map(mul, ci, loadings[j])))
    return out


def direct_fusion(p0, h, noise):
    """Posterior precision and covariance by full factorisation of the selected noise."""
    prior, _ = inverse_spd(p0)
    if not h:
        return prior, [list(r) for r in p0]
    lam = add(prior, matmul(transpose(h), solve_ldl(ldl(noise), h)))
    return lam, inverse_spd(lam)[0]


def low_rank_fusion(p0, h, own_variance, shared):
    """Posterior covariance when the noise is diag(own_variance) + C C^T with few columns C.

    Eliminating the shared error directly costs O(rows), so this is the fair rebuild
    baseline when the noise really has this form. Dense noise needs ``direct_fusion``.
    """
    n = len(p0)
    joint = [list(r) + list(c) for r, c in zip(h, shared)]
    k = len(joint[0])
    prior, _ = inverse_spd(p0)
    lam = [[prior[i][j] if i < n and j < n else int(i == j) for j in range(k)] for i in range(k)]
    for row, v in zip(joint, own_variance):
        scaled = [a / v for a in row]
        for i in range(k):
            for j in range(i, k):
                lam[i][j] = lam[i][j] + scaled[i] * row[j]
    for i in range(k):
        for j in range(i):
            lam[i][j] = lam[j][i]
    cross = [r[n:] for r in lam[:n]]
    core, _ = inverse_spd([r[n:] for r in lam[n:]])
    top = add([r[:n] for r in lam[:n]], matmul(matmul(cross, core), transpose(cross)), -1)
    return inverse_spd(top)[0]


def _pick(a, rows, cols):
    return [[a[i][j] for j in cols] for i in rows]


class StationFusion:
    """Posterior for a changing station set, updated in place.

    stations  list of row-index lists into ``h`` and ``noise``
    info_ratio is det(P0) / det(P), so the information gain is log(info_ratio) / 2 nats.
    Works on floats or Fractions. With Fractions every update is exact.
    """

    def __init__(self, p0, m0, h, noise, stations, y=None):
        n = len(h)
        if len(noise) != n or any(len(r) != n for r in noise):
            raise ValueError("noise must be square and match h")
        if transpose(noise) != noise:
            raise ValueError("noise must be symmetric")
        if sorted(i for s in stations for i in s) != list(range(n)) or not all(stations):
            raise ValueError("stations must partition the rows")
        self.h, self.noise, self.stations = h, noise, stations
        self.y = y
        self.active: list[int] = []
        self.rows: list[int] = []
        self.m = []           # inverse of the active noise block
        self.w = []           # m * H_S
        self.p = [list(r) for r in p0]
        self.precision, _ = inverse_spd(p0)
        self.eta = matvec(self.precision, m0)
        self.info_ratio = 1

    def _innovation(self, station):
        """Whiten a candidate against the active noise."""
        new = self.stations[station]
        cross = _pick(self.noise, self.rows, new)
        s = _pick(self.noise, new, new)
        ht = [list(self.h[i]) for i in new]
        gain = []
        if self.rows:
            gain = matmul(self.m, cross)
            ct = transpose(cross)
            s = add(s, matmul(ct, gain), -1)
            ht = add(ht, matmul(ct, self.w), -1)
        ph = matmul(self.p, transpose(ht))
        return new, gain, s, ht, ph, add(s, matmul(ht, ph))

    def gain_ratio(self, station) -> object:
        """det(P) before over after adding the station, without changing the state."""
        _, _, s, _, _, total = self._innovation(station)
        return inverse_spd(total)[1] / inverse_spd(s)[1]

    def add(self, station: int) -> None:
        if station in self.active:
            raise ValueError("station already active")
        new, gain, s, ht, ph, total = self._innovation(station)
        s_inv, s_det = inverse_spd(s)
        t_inv, t_det = inverse_spd(total)
        self.info_ratio = self.info_ratio * t_det / s_det
        self.p = add(self.p, matmul(matmul(ph, t_inv), transpose(ph)), -1)
        white = matmul(s_inv, ht)
        self.precision = add(self.precision, matmul(transpose(ht), white))
        if self.y is not None:
            r = [self.y[i] for i in new]
            if self.rows:
                old = [self.y[i] for i in self.rows]
                r = [a - b for a, b in zip(r, matvec(transpose(gain), old))]
            self.eta = [a + b for a, b in zip(self.eta, matvec(transpose(white), r))]
        # Border the inverse noise block and m * H.
        if self.rows:
            gs = matmul(gain, s_inv)
            m = add(self.m, matmul(gs, transpose(gain)))
            self.m = ([row + [-v for v in g] for row, g in zip(m, gs)]
                      + [[-gs[i][j] for i in range(len(gs))] + s_inv[j]
                         for j in range(len(new))])
            self.w = add(self.w, matmul(gain, white), -1) + white
        else:
            self.m, self.w = s_inv, white
        self.rows += new
        self.active.append(station)

    def _removal(self, dropped):
        gone = {i for s in dropped for i in self.stations[s]}
        out = [k for k, i in enumerate(self.rows) if i in gone]
        wd = [self.w[k] for k in out]
        mdd = _pick(self.m, out, out)
        pw = matmul(self.p, transpose(wd))
        return out, wd, mdd, pw, add(mdd, matmul(wd, pw), -1)

    def _check_active(self, dropped):
        if not dropped or len(set(dropped)) != len(dropped) or any(
                s not in self.active for s in dropped):
            raise ValueError("can only drop distinct active stations")

    def blackout_covariance(self, dropped):
        """Posterior covariance if the given stations go dark. State is unchanged."""
        self._check_active(dropped)
        _, _, _, pw, core = self._removal(dropped)
        return add(self.p, matmul(matmul(pw, inverse_spd(core)[0]), transpose(pw)))

    def drop(self, *dropped: int) -> None:
        """Remove stations by a downdate, without refactoring the remaining noise."""
        self._check_active(dropped)
        out, wd, mdd, pw, core = self._removal(dropped)
        keep = [k for k in range(len(self.rows)) if k not in out]
        c_inv, c_det = inverse_spd(core)
        m_inv, m_det = inverse_spd(mdd)
        self.info_ratio = self.info_ratio * c_det / m_det
        self.p = add(self.p, matmul(matmul(pw, c_inv), transpose(pw)))
        self.precision = add(self.precision, matmul(transpose(wd), matmul(m_inv, wd)), -1)
        if self.y is not None:
            old = [self.y[i] for i in self.rows]
            r = matvec(m_inv, matvec([self.m[k] for k in out], old))
            self.eta = [a - b for a, b in zip(self.eta, matvec(transpose(wd), r))]
        mkd = _pick(self.m, keep, out)
        f = matmul(mkd, m_inv)
        self.m = add(_pick(self.m, keep, keep), matmul(f, transpose(mkd)), -1)
        self.w = add([self.w[k] for k in keep], matmul(f, wd), -1)
        self.rows = [self.rows[k] for k in keep]
        self.active = [s for s in self.active if s not in dropped]

    def mean(self):
        return matvec(self.p, self.eta)

    def information_nats(self) -> float:
        return 0.5 * math.log(self.info_ratio)


def greedy_schedule(fusion: StationFusion, budget: int, visible=None) -> list[int]:
    """Repeatedly activate the visible station with the largest gain in log det(P^-1).

    With independent stations the objective is submodular and greedy is within 1 - 1/e of
    the best set. Shared noise breaks submodularity, so no such guarantee holds here (see
    the exact counterexample in the tests). Ties go to the lowest index.
    """
    pool = [s for s in (range(len(fusion.stations)) if visible is None else visible)
            if s not in fusion.active]
    if not 0 <= budget <= len(pool):
        raise ValueError("budget exceeds the visible stations")
    for _ in range(budget):
        best = max(pool, key=lambda s: (fusion.gain_ratio(s), -s))
        fusion.add(best)
        pool.remove(best)
    return list(fusion.active)


# ---------------------------------------------------------------- encounter plane

def encounter_basis(heading: float):
    """Plane normal to a relative velocity (0, cos a, sin a) in radial/along/cross axes."""
    return [[1.0, 0.0, 0.0], [0.0, -math.sin(heading), math.cos(heading)]]


def breach_probability(mean, cov, radius: float, nodes: int = 32) -> float:
    """P(|x| < radius) for a 2D Gaussian, by reduction to a one-dimensional integral.

    Diagonalise, substitute x = R sin(t) and apply Simpson's rule, with the inner integral
    in closed form through erf.
    """
    (a, b), (_, d) = cov
    if not (radius > 0 and a > 0 and a * d - b * b > 0):
        raise ValueError("need a positive radius and a positive definite covariance")
    angle = 0.5 * math.atan2(2 * b, a - d)
    c, s = math.cos(angle), math.sin(angle)
    v1 = a * c * c + 2 * b * c * s + d * s * s
    v2 = a * s * s - 2 * b * c * s + d * c * c
    s1, s2 = math.sqrt(v1), math.sqrt(v2)
    m1, m2 = c * mean[0] + s * mean[1], -s * mean[0] + c * mean[1]
    if s1 < s2:
        s1, s2, m1, m2 = s2, s1, m2, m1
    total, step = 0.0, math.pi / nodes
    k = math.sqrt(2.0) * s2
    for i in range(1, nodes):
        t = -0.5 * math.pi + i * step
        x, half = radius * math.sin(t), radius * math.cos(t)
        inner = 0.5 * (math.erf((half - m2) / k) + math.erf((half + m2) / k))
        z = (x - m1) / s1
        total += (4 if i % 2 else 2) * math.exp(-0.5 * z * z) * inner * half
    return min(1.0, total * step / 3.0 / (s1 * math.sqrt(2.0 * math.pi)))


# ---------------------------------------------------------------- exact information audit

def _entropy(joint, axes) -> LogForm:
    masses: dict[tuple, F] = {}
    for key, p in joint.items():
        k = tuple(key[i] for i in axes)
        masses[k] = masses.get(k, F(0)) + p
    out = LogForm()
    for p in masses.values():
        out = out - LogForm.log(p, p)
    return out


def mutual_information(joint, a, b, given=()) -> LogForm:
    """I(A; B | C) for coordinate groups of an exact rational joint law."""
    a, b, c = tuple(a), tuple(b), tuple(given)
    return (_entropy(joint, a + c) + _entropy(joint, b + c)
            - _entropy(joint, a + b + c) - _entropy(joint, c))


def grounding_audit(joint) -> dict:
    """Audit a score Z against the record it replaces, on coordinates (X, Y, E, Z).

    X is the fault label, Y the retained record, E the extra evidence, Z the score.
    Checks exactly, for this law,

      I(X;Z) - I(X;Y) = I(X;E|Y) - I(X;(Y,E)|Z) + I(X;Z|Y,E).

    ``lost`` = I(X;(Y,E)|Z) is what the score discards about X. The last term vanishes
    when Z is computed from (Y, E) alone. A positive value there means that Z had access
    to X by some route the record does not show.
    """
    law = {tuple(k): F(p) for k, p in joint.items() if p}
    if any(len(k) != 4 for k in law) or any(p < 0 for p in law.values()):
        raise ValueError("need nonnegative masses on (X, Y, E, Z)")
    if sum(law.values()) != 1:
        raise ValueError("masses must sum to one")
    x, y, e, z = (0,), (1,), (2,), (3,)
    gain = mutual_information(law, x, z) - mutual_information(law, x, y)
    channel = mutual_information(law, x, e, y)
    lost = mutual_information(law, x, y + e, z)
    unexplained = mutual_information(law, x, z, y + e)
    return {"identity_holds": gain == channel - lost + unexplained,
            "score_information": mutual_information(law, x, z),
            "record_information": mutual_information(law, x, y + e),
            "gain": gain, "channel": channel, "lost": lost, "unexplained": unexplained,
            "score_sufficient": lost.is_zero(), "score_grounded": unexplained.is_zero()}


def fault_residual_law():
    """Zero-mean non-Gaussian residual (E + b Y, Y) with covariance [[d, 100], [100, d]].

    d = 1001/10 and b = 1000/1001 is the regression slope, s = 2001/10010 its residual
    variance. A Gaussian with this covariance has E independent of Y. Here |Y| reveals
    |E|, although E and Y are uncorrelated. Returns (E, Y) -> mass, b, s.
    """
    d, b = F(1001, 10), F(1000, 1001)
    s = d - b * b * d
    outer = (d - 5 * s / 2) / (144 * (1 - s))
    law = {(-1, -2): s / 4, (-1, 2): s / 4, (1, -1): s / 4, (1, 1): s / 4,
           (0, -12): (1 - s) * outer / 2, (0, 12): (1 - s) * outer / 2,
           (0, 0): (1 - s) * (1 - outer)}
    return law, b, s


def fault_audit_joint(residual, slope, independent=False):
    """Joint (X, Y, E, Z) for a fair thruster-fault sign X = +-1.

    Channel 1 reads X + E + b Y, channel 2 (drag reference) reads Y, and Z = X + E is the
    score with maximal linear SNR. ``independent=True`` replaces the residual by the
    product of its marginals, the discrete analogue of the Gaussian case.
    """
    law = dict(residual)
    if independent:
        pe, py = {}, {}
        for (e, y), p in residual.items():
            pe[e] = pe.get(e, F(0)) + p
            py[y] = py.get(y, F(0)) + p
        law = {(e, y): p * r for e, p in pe.items() for y, r in py.items()}
    out: dict[tuple, F] = {}
    for x in (-1, 1):
        for (e, y), p in law.items():
            key = (x, y, x + e + slope * y, x + e)
            out[key] = out.get(key, F(0)) + p / 2
    return out


# ---------------------------------------------------------------- calibration floor

def _root_bounds(x: F, scale: int = 10 ** 40):
    lo = math.isqrt(math.floor(x * scale * scale))
    return F(lo, scale), F(lo + 1, scale)


def _outward(lo: F, hi: F, scale: int = 10 ** 60):
    return F(math.floor(lo * scale), scale), F(math.ceil(hi * scale), scale)


def _atan_bounds(x: F, terms: int = 60):
    total, power = F(0), x
    for k in range(terms):
        total += power / (2 * k + 1) * (-1) ** k
        power *= x * x
    return total, total + power / (2 * terms + 1)  # even count: next term is positive


def retention_confidence_bounds(max_n: int, retention=F(99, 100)):
    """Rational bounds on P(SNR retention >= r) for n = 3..max_n calibration samples.

    For n centred bivariate Gaussian noise samples the retained fraction of optimal SNR
    after estimating the regression slope is Beta((n-1)/2, 1/2). With v = n - 1 and
    x = sqrt(1 - r), the probability is I_v(x) / I_v(1), I_v(x) = int_0^x (1-z^2)^(v/2-1),
    and (v+1) I_{v+2}(x) = v I_v(x) + x (1-x^2)^{v/2}.
    """
    r = F(retention)
    if not 0 < r < 1 or max_n < 3:
        raise ValueError("need 0 < retention < 1 and max_n >= 3")
    x_lo, x_hi = _root_bounds(1 - r)
    a, b = _atan_bounds(F(1, 2)), _atan_bounds(F(1, 3))
    half_pi = 2 * (a[0] + b[0]), 2 * (a[1] + b[1])
    # arcsin x = sum of c_k x^(2k+1), positive terms, tail below a geometric series.
    def asin(x):
        total, c, power = F(0), F(1), x
        for k in range(120):
            total += c * power / (2 * k + 1)
            c *= F(2 * k + 1, 2 * k + 2)
            power *= x * x
            total, power = F(math.floor(total * 10**60), 10**60), F(math.ceil(power * 10**60), 10**60)
        return total
    if 1 - r > F(1, 4):
        raise ValueError("bounds are implemented for retention of at least 3/4")
    slack = F(1, 10 ** 50)
    num = {1: (asin(x_lo) - slack, asin(x_hi) + slack), 2: (x_lo, x_hi)}
    den = {1: half_pi, 2: (F(1), F(1))}
    root = {1: _root_bounds(r), 0: (F(1), F(1))}
    out = {}
    for n in range(3, max_n + 1):
        v = n - 1
        if v not in num:
            u = v - 2
            tail = r ** (u // 2)
            t_lo, t_hi = x_lo * tail * root[u % 2][0], x_hi * tail * root[u % 2][1]
            num[v] = _outward((u * num[u][0] + t_lo) / (u + 1), (u * num[u][1] + t_hi) / (u + 1))
            den[v] = _outward(F(u, u + 1) * den[u][0], F(u, u + 1) * den[u][1])
        out[n] = num[v][0] / den[v][1], num[v][1] / den[v][0]
    return out


def calibration_floor(retention=F(99, 100), confidence=F(95, 100), limit: int = 2000) -> int:
    """Smallest n whose slope estimate keeps the retention at the given confidence.

    Valid for centred Gaussian noise only. No sample size works for every law with the
    same covariance.
    """
    for n, (lo, hi) in retention_confidence_bounds(limit, retention).items():
        if lo >= confidence:
            return n
        if hi >= confidence:
            raise ArithmeticError("bounds too loose to decide")
    raise ValueError("no sample size within the limit")


# ---------------------------------------------------------------- residual detectors

def nis(residual, noise_inverse) -> float:
    """Normalised innovation squared of one residual vector."""
    return sum(a * b for a, b in zip(residual, matvec(noise_inverse, residual)))


def window_statistics(whitened) -> tuple[float, float]:
    """(mean square, mean fourth power) of whitened residual components.

    A same-covariance fault leaves the expectation of the first unchanged. The Gaussian
    value of the second is 3.
    """
    z = [v for row in whitened for v in row]
    if not z:
        raise ValueError("empty window")
    return math.fsum(v * v for v in z) / len(z), math.fsum(v ** 4 for v in z) / len(z)


__all__ = ["StationFusion", "breach_probability", "calibration_floor",
           "direct_fusion", "encounter_basis", "fault_audit_joint", "fault_residual_law",
           "greedy_schedule", "grounding_audit", "low_rank_fusion", "mutual_information", "nis",
           "retention_confidence_bounds", "shared_noise", "window_statistics"]
