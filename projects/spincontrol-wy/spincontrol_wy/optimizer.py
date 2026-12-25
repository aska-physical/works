"""Ensemble pulse optimisation with exact adjoint gradients.

The loss is ``(sum_m w_m |1 - F_m|^p)^(1/p) + sar * E + slew * S`` where F_m is the fidelity of
ensemble member m, ``E = sum |u_k|^2 dt / (peak^2 T)`` is the RF energy relative to a pulse at full
power (proportional to SAR for a fixed coil and duration), and
``S = sum |u_(k+1) - u_k|^2 / peak^2`` penalises fast changes of the waveform.  p = 1 is the mean
infidelity; larger p approaches the worst case.

Each problem returns the loss and its derivative with respect to every control from one forward
and one reverse pass.  The gradient is the derivative of the discrete map, not a discretised
adjoint equation, so it is accurate to rounding.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.optimize import minimize

from . import native
from .propagator import (PAULI, _as_controls, _ensemble_fields, _hyperbolic, _field_matrix,
                         bloch_affine, expm_batch, propagate_quaternions, pull_back, spinor_from_bloch)

__all__ = ["BlochProblem", "Ensemble", "LLGProblem", "PulseProblem", "Result", "rk4_bloch",
           "rotation_quaternion", "solve"]


@dataclass(frozen=True)
class Ensemble:
    """Control-amplitude scales ``b1``, offsets ``off`` (rad/s) and weights summing to one."""

    b1: np.ndarray
    off: np.ndarray
    weight: np.ndarray

    @classmethod
    def grid(cls, b1, off):
        """Uniformly weighted tensor grid."""
        bb, oo = np.meshgrid(np.asarray(b1, float), np.asarray(off, float), indexing="ij")
        return cls(bb.ravel(), oo.ravel(), np.full(bb.size, 1.0 / bb.size))


def rotation_quaternion(axis, angle):
    """Quaternion of the rotation by ``angle`` about ``axis``."""
    axis = np.asarray(axis, dtype=float)
    return np.concatenate([[np.cos(angle / 2)],
                           np.sin(angle / 2) * axis / np.linalg.norm(axis)])


def _aggregate(infidelity, weight, p):
    """Weighted p-norm of the infidelities and its derivative."""
    if p == 1:
        return float(weight @ infidelity), weight
    top = np.max(np.abs(infidelity))
    if top == 0:
        return 0.0, np.zeros_like(weight)
    ratio = np.abs(infidelity) / top
    total = float(weight @ ratio ** p)
    return (top * total ** (1 / p),
            weight * np.sign(infidelity) * ratio ** (p - 1) * total ** (1 / p - 1))


class _Penalised:
    """Shared penalties and the polar parametrisation used by the optimiser."""

    def penalties(self, u):
        weight = self.dt / (self.peak ** 2 * np.sum(self.dt))
        loss = self.sar * float(np.sum(weight[:, None] * u * u))
        grad = 2 * self.sar * weight[:, None] * u
        if self.slew:
            step = np.diff(u, axis=0) / self.peak ** 2
            loss += self.slew * float(np.sum(step * np.diff(u, axis=0)))
            grad[1:] += 2 * self.slew * step
            grad[:-1] -= 2 * self.slew * step
        return loss, grad


class PulseProblem(_Penalised):
    """Coherent ensemble control with a transverse pulse ``u`` (n, 2) in rad/s.

    ``target`` is either a quaternion (a gate; F = |tr V* U|^2 / 4) or a pair of unit Bloch vectors
    ``(start, goal)`` (state transfer; F = (1 + goal . final) / 2).  ``scheme`` selects the exact
    slice map or one of the discretised baselines; ``rk4_bloch`` integrates the Bloch vector and
    therefore supports state transfer only.
    """

    def __init__(self, ensemble, dt, n, target, peak, *, scheme="exact", p=1, sar=0.0, slew=0.0,
                 use_native=True):
        self.ensemble, self.peak, self.scheme = ensemble, float(peak), scheme
        self.dt = np.array(np.broadcast_to(np.asarray(dt, dtype=float), (n,)))
        self.n, self.p, self.sar, self.slew = n, p, float(sar), float(slew)
        self.use_native = use_native
        self.gate = len(target) == 4
        self.target = np.asarray(target, dtype=float)
        width = 3 if scheme == "rk4_bloch" else 4          # reused by every evaluation
        self._path = np.empty((n + 1, width, len(ensemble.b1)))
        self._work = np.empty((n, 4, len(ensemble.b1)))
        if scheme == "rk4_bloch" and self.gate:
            raise ValueError("rk4_bloch propagates a single Bloch vector, not a gate")

    def fidelity(self, u):
        """Fidelity of every member as predicted by this problem's own slice map."""
        return self._forward(u)[0]

    def _forward(self, u):
        e = self.ensemble
        if self.scheme == "rk4_bloch":
            x, cache = rk4_bloch(u, self.dt, e.b1, e.off, self.target[0], self.use_native,
                                 self._path)
            return 0.5 * (1 + self.target[1] @ x[-1]), x, cache
        q, cache = propagate_quaternions(u, self.dt, e.b1, e.off, self.scheme, self.use_native,
                                         (self._path, self._work))
        last = q[-1]
        if self.gate:
            return (self.target @ last) ** 2, q, cache
        a, b = self.target
        v = last[1:]
        va, vb = a @ v, b @ v
        rotated = (last[0] ** 2 - np.sum(v * v, axis=0)) * (a @ b) + 2 * va * vb \
            + 2 * last[0] * (np.cross(a, b) @ v)
        return 0.5 * (1 + rotated), q, cache

    def loss_and_grad(self, u):
        """Loss and dL/du (n, 2) for Cartesian controls."""
        u = np.asarray(u, dtype=float)
        fidelity, path, cache = self._forward(u)
        loss, outer = _aggregate(1 - fidelity, self.ensemble.weight, self.p)
        if self.scheme == "rk4_bloch":
            grad = _rk4_bloch_backward(path, cache, -0.5 * outer * self.target[1][:, None])
        else:
            last = path[-1]
            if self.gate:
                cot = 2 * (self.target @ last) * self.target[:, None]
            else:
                a, b = self.target
                v, axb = last[1:], np.cross(a, b)
                cot = np.empty_like(last)
                cot[0] = last[0] * (a @ b) + axb @ v
                cot[1:] = -v * (a @ b) + b[:, None] * (a @ v) + a[:, None] * (b @ v) \
                    + last[0] * axb[:, None]
            grad = pull_back(path, cache, -outer * cot)
        extra, extra_grad = self.penalties(u)
        return loss + extra, grad[:, :2] + extra_grad


class LLGProblem(_Penalised):
    """State transfer under dissipative LLG dynamics; the control is a field ``u`` (n, 3).

    Member ``i`` sees ``b1_i u_k + bias_i``.  The adjoint is propagated through the SL(2, C) slice
    matrices; the fidelity depends only on the spinor's direction, so per-slice rescaling that
    keeps the arithmetic in range leaves the gradient unchanged.
    """

    def __init__(self, b1, bias, weight, dt, n, start, goal, peak, *, gamma=1.0, alpha=0.1, p=1,
                 sar=0.0, slew=0.0):
        self.b1, self.bias = np.asarray(b1, float), np.asarray(bias, float)
        self.weight, self.n, self.peak = np.asarray(weight, float), n, float(peak)
        self.dt = np.array(np.broadcast_to(np.asarray(dt, dtype=float), (n,)))
        self.start, self.goal = np.asarray(start, float), np.asarray(goal, float)
        self.rate, self.p, self.sar, self.slew = 0.5 * (alpha - 1j * gamma), p, sar, slew

    def _forward(self, u):
        m = len(self.b1)
        w = np.empty((self.n + 1, m, 2), dtype=complex)
        w[0] = spinor_from_bloch(np.broadcast_to(self.start, (m, 3)))
        store = []
        for k in range(self.n):
            h = self.b1[:, None] * u[k] + self.bias
            c = self.rate * self.dt[k]
            cosh, s, d, _ = _hyperbolic(c * c * np.sum(h * h, axis=1), c)
            e = cosh[:, None, None] * np.eye(2) + s[:, None, None] * _field_matrix(h)
            raw = np.einsum("mij,mj->mi", e, w[k])
            size = np.linalg.norm(raw, axis=1)
            w[k + 1] = raw / size[:, None]
            store.append((h, c, s, d, e, size))
        return w, store

    def fidelity(self, u):
        w = self._forward(np.asarray(u, dtype=float))[0][-1]
        return self._readout(w)[0]

    def _readout(self, w):
        p = 0.5 * (np.eye(2) + np.einsum("j,jab->ab", self.goal, PAULI))
        pw = w @ p.T
        fid = np.sum(np.conj(w) * pw, axis=1).real
        return fid, np.conj(pw) - fid[:, None] * np.conj(w)

    def loss_and_grad(self, u):
        u = np.asarray(u, dtype=float)
        w, store = self._forward(u)
        fid, chi = self._readout(w[-1])
        loss, outer = _aggregate(1 - fid, self.weight, self.p)
        chi = -outer[:, None] * chi
        grad = np.empty((self.n, 3))
        for k in range(self.n - 1, -1, -1):
            h, c, s, d, e, size = store[k]
            chi = chi / size[:, None]
            a0 = np.sum(chi * w[k], axis=1)
            a = np.einsum("mi,jil,ml->mj", chi, PAULI, w[k])
            dh = 2 * ((c * s * a0 + d * np.sum(h * a, axis=1))[:, None] * h + s[:, None] * a).real
            grad[k] = self.b1 @ dh
            chi = np.einsum("mi,mij->mj", chi, e)
        extra, extra_grad = self.penalties(u)
        return loss + extra, grad + extra_grad


class BlochProblem(_Penalised):
    """State transfer with T1/T2 relaxation.  F = (1 + goal . s(T)) / 2 with |s| <= 1."""

    def __init__(self, ensemble, dt, n, start, goal, peak, *, t1, t2, m0=1.0, p=1, sar=0.0,
                 slew=0.0):
        self.ensemble, self.n, self.peak = ensemble, n, float(peak)
        self.dt = np.array(np.broadcast_to(np.asarray(dt, dtype=float), (n,)))
        self.start, self.goal = np.asarray(start, float), np.asarray(goal, float)
        self.r1, self.r2, self.m0 = 1 / t1, 1 / t2, m0
        self.p, self.sar, self.slew = p, sar, slew

    def _generators(self, u):
        e = self.ensemble
        h = np.empty((self.n, len(e.b1), 3))
        h[..., 0], h[..., 1] = u[:, :1] * e.b1, u[:, 1:2] * e.b1
        h[..., 2] = e.off
        return bloch_affine(h, self.r1, self.r2, self.m0) * self.dt[:, None, None, None]

    def _forward(self, a):
        e = expm_batch(a)
        x = np.empty((self.n + 1, len(self.ensemble.b1), 4))
        x[0] = np.append(self.start, 1.0)
        for k in range(self.n):
            x[k + 1] = np.einsum("mij,mj->mi", e[k], x[k])
        return e, x

    def fidelity(self, u):
        x = self._forward(self._generators(np.asarray(u, dtype=float)))[1]
        return 0.5 * (1 + x[-1, :, :3] @ self.goal)

    def loss_and_grad(self, u):
        u = np.asarray(u, dtype=float)
        a = self._generators(u)
        e, x = self._forward(a)
        fid = 0.5 * (1 + x[-1, :, :3] @ self.goal)
        loss, outer = _aggregate(1 - fid, self.ensemble.weight, self.p)
        lam = np.empty_like(x)
        lam[-1] = -0.5 * outer[:, None] * np.append(self.goal, 0.0)
        for k in range(self.n - 1, -1, -1):
            lam[k] = np.einsum("mji,mj->mi", e[k], lam[k + 1])
        # Adjoint Frechet derivative of the exponential from one block-triangular exponential.
        block = np.zeros(a.shape[:2] + (8, 8))
        at = np.swapaxes(a, -1, -2)
        block[..., :4, :4] = block[..., 4:, 4:] = at
        block[..., :4, 4:] = lam[1:, :, :, None] * x[:-1, :, None, :]
        da = expm_batch(block)[..., :4, 4:] * self.dt[:, None, None, None]
        gx = (da[..., 2, 1] - da[..., 1, 2]) @ self.ensemble.b1
        gy = (da[..., 0, 2] - da[..., 2, 0]) @ self.ensemble.b1
        extra, extra_grad = self.penalties(u)
        return loss + extra, np.column_stack([gx, gy]) + extra_grad


# --------------------------------------------------------------------------- RK4 baseline


def rk4_bloch(u, dt, b1, off, start, use_native=True, buffer=None):
    """Bloch vectors (n+1, 3, m) from classical RK4 with one step per slice.  Not norm-preserving."""
    u = _as_controls(u)
    b1, off = _ensemble_fields(b1, off)
    n, m = len(u), len(b1)
    dt = np.ascontiguousarray(np.broadcast_to(np.asarray(dt, dtype=float), (n,)))
    x = np.empty((n + 1, 3, m)) if buffer is None else buffer
    if x.shape != (n + 1, 3, m) or not x.flags.writeable:
        raise ValueError("trajectory buffer must be writable and have shape (n + 1, 3, m)")
    x[0] = np.asarray(start, dtype=float)[:, None]
    lib = native.load() if use_native else None
    if lib is not None:
        lib.scwy_rk4_bloch_forward(n, m, u, dt, b1, off, x)
    else:
        for k in range(n):
            h = dt[k] * np.stack([b1 * u[k, 0], b1 * u[k, 1], u[k, 2] + off])
            v = x[k]
            x[k + 1] = v
            for j in range(1, 5):
                v = np.cross(h, v, axis=0) / j
                x[k + 1] += v
    return x, (u, dt, b1, off, lib)


def _rk4_bloch_backward(x, cache, lam):
    u, dt, b1, off, lib = cache
    n, m = len(u), len(b1)
    lam = np.array(lam, order="C")
    grad = np.empty((n, 3))
    if lib is not None:
        lib.scwy_rk4_bloch_backward(n, m, u, dt, b1, off, x, lam, grad, np.empty((3, m)))
        return grad
    inverse_factorial = [1.0, 1 / 2, 1 / 6, 1 / 24]
    for k in range(n - 1, -1, -1):
        h = dt[k] * np.stack([b1 * u[k, 0], b1 * u[k, 1], u[k, 2] + off])
        right, left = [x[k]], [lam]
        for _ in range(3):
            right.append(np.cross(h, right[-1], axis=0))
        for _ in range(4):
            left.append(-np.cross(h, left[-1], axis=0))
        dh = sum(inverse_factorial[i + j] * np.cross(right[j], left[i], axis=0)
                 for i in range(4) for j in range(4 - i)) * dt[k]
        grad[k] = b1 @ dh[0], b1 @ dh[1], dh[2].sum()
        lam = left[0] + left[1] + left[2] / 2 + left[3] / 6 + left[4] / 24
    return grad


# --------------------------------------------------------------------------- optimiser


@dataclass
class Result:
    u: np.ndarray
    loss: float
    evaluations: int


def solve(problem, u0, *, maxiter=500, rounds=4, tol=1e-3):
    """L-BFGS-B over amplitude and phase, so |u_k| <= peak holds exactly at every iterate.

    ``maxiter`` iterations are spent per round.  Every round rescales the loss to one, because the
    optimiser's stopping test is absolute below one and would otherwise give up at infidelities
    near 1e-4.  Stops early once a round improves the loss by less than the fraction ``tol``.
    """
    u0 = np.asarray(u0, dtype=float)
    n, peak = problem.n, problem.peak
    x = np.concatenate([np.minimum(np.hypot(u0[:, 0], u0[:, 1]) / peak, 1.0),
                        np.arctan2(u0[:, 1], u0[:, 0])])

    def cartesian(x):
        return peak * np.column_stack([x[:n] * np.cos(x[n:]), x[:n] * np.sin(x[n:])])

    def polar(x, scale):
        cos, sin = np.cos(x[n:]), np.sin(x[n:])
        loss, grad = problem.loss_and_grad(cartesian(x))
        radial = peak * (grad[:, 0] * cos + grad[:, 1] * sin)
        angular = peak * x[:n] * (grad[:, 1] * cos - grad[:, 0] * sin)
        return loss * scale, np.concatenate([radial, angular]) * scale

    bounds = [(0.0, 1.0)] * n + [(None, None)] * n
    loss, evaluations = polar(x, 1.0)[0], 1
    for _ in range(rounds):
        out = minimize(polar, x, args=(1 / max(abs(loss), 1e-14),), jac=True, method="L-BFGS-B",
                       bounds=bounds, options={"maxiter": maxiter, "maxfun": 2 * maxiter + 50,
                                               "ftol": 1e-9, "gtol": 1e-9, "maxcor": 20})
        x, evaluations = out.x, evaluations + int(out.nfev)
        previous, loss = loss, polar(x, 1.0)[0]
        if previous - loss <= tol * abs(previous):
            break
    return Result(cartesian(x), float(loss), evaluations)
