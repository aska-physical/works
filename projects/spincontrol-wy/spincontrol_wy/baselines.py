"""Reference pulses and reference integrators.

Composite pulses are returned as ``(u, dt)``: transverse controls (n, 2) in rad/s and slice
durations, at constant amplitude ``peak``.  Flip angles and phases follow the standard
definitions; phi is the phase of the rotation being implemented.
"""
from __future__ import annotations

import numpy as np

from .propagator import _as_controls

__all__ = ["bb1", "bir4", "composite", "corpse", "corpse_in_bb1", "hard", "levitt_180",
           "llg_explicit_cayley", "llg_implicit_midpoint", "llg_rhs", "llg_rk4", "sk1", "split"]


def composite(segments, peak):
    """Pulse from ``[(flip angle, phase), ...]`` in time order."""
    segments = np.asarray(segments, dtype=float)
    angle, phase = segments[:, 0], segments[:, 1]
    return peak * np.column_stack([np.cos(phase), np.sin(phase)]), angle / peak


def hard(theta, peak, phi=0.0):
    return composite([(theta, phi)], peak)


def levitt_180(peak, phi=0.0):
    """90_x 180_y 90_x composite inversion pulse."""
    q = np.pi / 2
    return composite([(q, phi), (np.pi, phi + q), (q, phi)], peak)


def sk1(theta, peak, phi=0.0):
    """First-order compensation of amplitude errors."""
    a = np.arccos(-theta / (4 * np.pi))
    return composite([(theta, phi), (2 * np.pi, phi + a), (2 * np.pi, phi - a)], peak)


def bb1(theta, peak, phi=0.0):
    """Second-order compensation of amplitude errors."""
    a = np.arccos(-theta / (4 * np.pi))
    return composite([(theta, phi), (np.pi, phi + a), (2 * np.pi, phi + 3 * a),
                      (np.pi, phi + a)], peak)


def _corpse_segments(theta, phi):
    k = np.arcsin(np.sin(theta / 2) / 2)
    return [(2 * np.pi + theta / 2 - k, phi), (2 * np.pi - 2 * k, phi + np.pi),
            (theta / 2 - k, phi)]


def corpse(theta, peak, phi=0.0):
    """First-order compensation of detuning errors."""
    return composite(_corpse_segments(theta, phi), peak)


def corpse_in_bb1(theta, peak, phi=0.0):
    """Reduced CORPSE-in-BB1: compensates amplitude and detuning errors at the same time."""
    a = np.arccos(-theta / (4 * np.pi))
    return composite(_corpse_segments(theta, phi)
                     + [(np.pi, phi + a), (2 * np.pi, phi + 3 * a), (np.pi, phi + a)], peak)


def bir4(theta, peak, duration, sweep, beta, kappa, n=1024):
    """BIR-4 adiabatic plane rotation with tanh amplitude and tan frequency modulation.

    ``sweep`` is the largest frequency offset in rad/s.  The frequency modulation is integrated
    into the RF phase, so the pulse is an ordinary transverse control on ``n`` slices.
    """
    t = (np.arange(n) + 0.5) / n
    quarter = np.minimum((4 * t).astype(int), 3)
    local = 4 * t - np.array([0, 2, 2, 4])[quarter]            # frequency crosses zero at 0, 2, 4
    amplitude = np.tanh(beta * (1 - np.abs(local)))
    phase = np.cumsum(sweep * np.tan(kappa * local) / np.tan(kappa)) * duration / n
    phase = phase - 0.5 * sweep * np.tan(kappa * local) / np.tan(kappa) * duration / n
    phase = phase + np.where((quarter == 1) | (quarter == 2), np.pi + theta / 2, 0.0)
    return (peak * amplitude[:, None] * np.column_stack([np.cos(phase), np.sin(phase)]),
            np.full(n, duration / n))


def split(u, dt, parts):
    """The same waveform with every slice cut into ``parts`` equal slices."""
    dt = np.broadcast_to(np.asarray(dt, dtype=float), (len(u),))
    return np.repeat(_as_controls(u)[:, :2], parts, axis=0), np.repeat(dt / parts, parts)


# --------------------------------------------------------------------------- LLG integrators


def _cross(a, b):
    """Cross product over the last axis (much faster than numpy.cross for single vectors)."""
    ax, ay, az = a[..., 0], a[..., 1], a[..., 2]
    bx, by, bz = b[..., 0], b[..., 1], b[..., 2]
    return np.stack([ay * bz - az * by, az * bx - ax * bz, ax * by - ay * bx], axis=-1)


def llg_rhs(s, h, gamma, alpha):
    torque = _cross(s, h)
    return -gamma * torque - alpha * _cross(s, torque)


def llg_rk4(s, h, dt, gamma, alpha, renormalize=False):
    """One classical RK4 step.  Does not preserve |s| unless ``renormalize``."""
    a = llg_rhs(s, h, gamma, alpha)
    b = llg_rhs(s + 0.5 * dt * a, h, gamma, alpha)
    c = llg_rhs(s + 0.5 * dt * b, h, gamma, alpha)
    d = llg_rhs(s + dt * c, h, gamma, alpha)
    out = s + dt / 6 * (a + 2 * b + 2 * c + d)
    return out / np.linalg.norm(out, axis=-1, keepdims=True) if renormalize else out


def _cayley_rotate(s, omega_dt):
    """Solve s' - s = omega x (s' + s)/2, a rotation about omega."""
    half = 0.5 * omega_dt
    v = s + _cross(half, s)
    scale = 2 / (1 + np.sum(half * half, axis=-1, keepdims=True))
    return s + scale * _cross(half, v)


def _angular_velocity(s, h, gamma, alpha):
    return gamma * h + alpha * _cross(s, h)


def llg_explicit_cayley(s, h, dt, gamma, alpha):
    """Cayley step with the angular velocity frozen at the start of the step."""
    return _cayley_rotate(s, dt * _angular_velocity(s, h, gamma, alpha))


def llg_implicit_midpoint(s, h, dt, gamma, alpha, iterations=30):
    """Implicit midpoint step, solved by Newton iteration to rounding."""
    s = np.asarray(s, dtype=float)
    h = np.broadcast_to(np.asarray(h, dtype=float), s.shape)
    mid, eye, last = s.copy(), np.eye(3), np.inf
    minus_cross = np.stack([_cross(np.broadcast_to(h, s.shape), np.broadcast_to(eye[j], s.shape))
                            for j in range(3)], axis=-1)               # m -> -(m x h)
    for _ in range(iterations):
        residual = mid - s - 0.5 * dt * llg_rhs(mid, h, gamma, alpha)
        along = np.sum(mid * h, axis=-1)[..., None, None]
        jac = gamma * minus_cross - alpha * (along * eye + mid[..., :, None] * h[..., None, :]
                                             - 2 * h[..., :, None] * mid[..., None, :])
        step = np.linalg.solve(eye - 0.5 * dt * jac, residual[..., None])[..., 0]
        mid = mid - step
        size = float(np.max(np.abs(step)))
        if size < 1e-14 or (size < 1e-9 and size >= last):
            break
        last = size
    return 2 * mid - s
