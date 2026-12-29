"""Exact propagators for two-level spins under piecewise-constant fields.

Three physical models are covered.  They are different equations, not interchangeable descriptions.

``coherent``  ds/dt = H x s.  Rotation of the Bloch vector, U in SU(2).
``LLG``       ds/dt = -gamma s x H - alpha s x (s x H).  Damping turns s towards H and keeps
              |s| = 1.  The spinor w with s = w* sigma w / w* w obeys a *linear* equation, so one
              slice is one 2x2 matrix.
``Bloch``     ds/dt = H x s - R s + R1 M0 z, with R = diag(1/T2, 1/T2, 1/T1).  Relaxation moves s
              into the interior of the Bloch ball.  No spinor describes this; one slice is one
              4x4 affine matrix.

"Exact" means no time-discretisation error for a field that is constant on each slice, at any slice
length.  A field that varies inside a slice still has to be sampled, and that sampling error is a
property of the slicing, not of the propagator.

The LLG slice is the rank-one update

    G = I - (1 - q) u u*,     q = exp(-(alpha - i gamma) |H| dt),

with u the spinor antiparallel to H.  G has determinant q, so it lies in GL(2, C).  Dividing by
sqrt(q) gives the SL(2, C) form exp((alpha - i gamma) dt/2 H.sigma), which has the same action on
Bloch vectors and reduces to the SU(2) rotation when alpha = 0.
"""
from __future__ import annotations

import numpy as np

from . import native

__all__ = [
    "PAULI", "SCHEMES", "bloch_affine", "bloch_from_spinor", "bloch_propagate", "expm_batch",
    "llg_factor", "llg_propagate", "llg_sl2", "prefix_scan", "propagate_quaternions",
    "quaternion_matrix", "quaternion_rotate", "sequential_scan", "spinor_from_bloch",
    "su2_slice_coefficients",
]

PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], dtype=complex)

#: Slice maps understood by :func:`propagate_quaternions`.  Only ``exact`` has no step-size error.
SCHEMES = {"exact": 0, "rk4_spinor": 1, "cayley_spinor": 2, "cayley_bloch": 3}

# --------------------------------------------------------------------------- spinors


def spinor_from_bloch(s):
    """Unit spinor (..., 2) whose Bloch vector is the unit vector ``s`` (..., 3)."""
    s = np.asarray(s, dtype=float)
    x, y, z = s[..., 0], s[..., 1], s[..., 2]
    north = z >= 0
    big = np.sqrt((1 + np.abs(z)) / 2)
    up = np.where(north, big, (x - 1j * y) / (2 * big))
    down = np.where(north, (x + 1j * y) / (2 * big), big)
    return np.stack([up, down], axis=-1)


def bloch_from_spinor(w):
    """Hopf map: Bloch vector of a nonzero spinor.  The result has unit norm by construction."""
    w = np.asarray(w)
    a, b = w[..., 0], w[..., 1]
    n = np.abs(a) ** 2 + np.abs(b) ** 2
    c = 2 * np.conj(a) * b
    return np.stack([c.real / n, c.imag / n, (np.abs(a) ** 2 - np.abs(b) ** 2) / n], axis=-1)


# --------------------------------------------------------------------------- LLG


def _field_matrix(h):
    x, y, z = h[..., 0], h[..., 1], h[..., 2]
    out = np.empty(h.shape[:-1] + (2, 2), dtype=complex)
    out[..., 0, 0], out[..., 0, 1] = z, x - 1j * y
    out[..., 1, 0], out[..., 1, 1] = x + 1j * y, -z
    return out


def llg_factor(h, dt, gamma=1.0, alpha=0.0):
    """Rank-one slice matrix ``I - (1 - q) u u*`` for field ``h`` (..., 3) and duration ``dt``.

    For alpha >= 0 its norm is at most 1, so it cannot overflow however long the slice is.
    """
    h = np.asarray(h, dtype=float)
    size = np.sqrt(np.sum(h * h, axis=-1))
    y = (alpha - 1j * gamma) * np.asarray(dt) * size
    drop = -np.expm1(-y)                                  # 1 - q without cancellation
    unit = h / np.where(size > 0, size, 1.0)[..., None]
    identity = np.eye(2)
    projector = 0.5 * (identity - _field_matrix(unit))    # u u*
    return identity - drop[..., None, None] * projector


def _hyperbolic(z, c):
    """cosh, S = c sinh(x)/x and D = c^3 (x cosh x - sinh x)/x^3 for x^2 = z, all divided by
    exp(|Re x|), which is returned as its logarithm."""
    small = np.abs(z) < 1.0
    zs = np.where(small, z, 0.0)
    x = np.sqrt(np.where(small, 1.0, z).astype(complex))
    log_scale = np.where(small, 0.0, np.abs(x.real))
    plus, minus = np.exp(x - log_scale), np.exp(-x - log_scale)
    ch, sh = 0.5 * (plus + minus), 0.5 * (plus - minus)
    cosh_s = sinc_s = der_s = 0.0
    for k in range(10, 0, -1):                            # Horner over the Taylor series
        cosh_s = 1.0 + zs / ((2 * k - 1) * (2 * k)) * (cosh_s if k < 10 else 1.0)
        sinc_s = 1.0 + zs / ((2 * k) * (2 * k + 1)) * (sinc_s if k < 10 else 1.0)
    term = np.ones_like(zs) / 3.0
    for k in range(1, 11):                                # sum of 2k z^(k-1) / (2k+1)!
        der_s = der_s + term
        term = term * zs * (k + 1) / (k * (2 * k + 2) * (2 * k + 3))
    cosh = np.where(small, cosh_s, ch)
    s = np.where(small, sinc_s, sh / x)
    d = np.where(small, der_s, (ch - sh / x) / (x * x))
    return cosh, c * s, c ** 3 * d, log_scale


def llg_sl2(h, dt, gamma=1.0, alpha=0.0):
    """Determinant-one slice matrix ``exp((alpha - i gamma) dt/2 h.sigma)``.

    Overflows for alpha |h| dt above about 1400; :func:`llg_factor` does not.
    """
    h = np.asarray(h, dtype=float)
    c = 0.5 * (alpha - 1j * gamma) * np.asarray(dt)
    cosh, s, _, log_scale = _hyperbolic(c * c * np.sum(h * h, axis=-1), c)
    scale = np.exp(log_scale)
    return ((scale * cosh)[..., None, None] * np.eye(2)
            + (scale * s)[..., None, None] * _field_matrix(h))


def llg_propagate(s0, h, dt, gamma=1.0, alpha=0.0):
    """Exact LLG trajectory.  ``h`` is (n, ..., 3), ``s0`` (..., 3); returns (n+1, ..., 3)."""
    h = np.asarray(h, dtype=float)
    dt = np.broadcast_to(np.asarray(dt, dtype=float), h.shape[:1])
    w = spinor_from_bloch(np.broadcast_to(s0, h.shape[1:]))
    out = np.empty((h.shape[0] + 1,) + h.shape[1:])
    out[0] = bloch_from_spinor(w)
    for k in range(h.shape[0]):
        w = np.einsum("...ij,...j->...i", llg_factor(h[k], dt[k], gamma, alpha), w)
        w = w / np.linalg.norm(w, axis=-1, keepdims=True)
        out[k + 1] = bloch_from_spinor(w)
    return out


# --------------------------------------------------------------------------- products


def sequential_scan(mats):
    """All prefix products P_k = A_k ... A_1 A_0, one after the other."""
    mats = np.asarray(mats)
    out = np.empty_like(mats)
    out[0] = mats[0]
    for k in range(1, mats.shape[0]):
        out[k] = mats[k] @ out[k - 1]
    return out


def prefix_scan(mats, normalize=False):
    """All prefix products by recursive doubling.  Returns ``(products, depth, multiplications)``.

    Depth is ceil(log2 n) rounds of independent products, against n - 1 dependent ones for the
    sequential loop, at the price of about n log2 n multiplications instead of n.  With
    ``normalize`` every product is rescaled to unit largest entry, which leaves its action on
    Bloch vectors unchanged and prevents underflow for strongly damped sequences.
    """
    out = np.array(mats, copy=True)
    n, depth, work, step = out.shape[0], 0, 0, 1
    while step < n:
        out[step:] = out[step:] @ out[:-step]
        if normalize:
            out /= np.max(np.abs(out), axis=(-2, -1), keepdims=True)
        depth, work, step = depth + 1, work + n - step, 2 * step
    return out, depth, work


# --------------------------------------------------------------------------- coherent ensembles


def su2_slice_coefficients(h2, hd, scheme="exact"):
    """Slice quaternion ``(e0, s h)`` for squared field ``h2`` and half duration ``hd``.

    Returns ``e0, s, g, d`` with d e0/d h_j = g h_j and d s/d h_j = d h_j.
    """
    z = hd * hd * h2
    if scheme == "exact":
        cosh, s, d, _ = _hyperbolic(-np.asarray(z, dtype=float), 1.0)
        s = s.real * hd
        return cosh.real, s, -hd * s, -hd ** 3 * d.real
    if scheme == "rk4_spinor":
        return (1 - z / 2 + z * z / 24, hd * (1 - z / 6), hd * hd * (z / 6 - 1),
                np.full_like(z, -hd ** 3 / 3))
    if scheme == "cayley_spinor":
        w = 1 / (1 + z / 4)
        return (1 - z / 4) * w, hd * w, -(hd * w) ** 2, -0.5 * hd ** 3 * w * w
    if scheme == "cayley_bloch":
        w = 1 / np.sqrt(1 + z)
        return w, hd * w, -hd * hd * w ** 3, -hd ** 3 * w ** 3
    raise ValueError(f"unknown scheme {scheme!r}")


def _qmul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return np.stack([a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3,
                     a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
                     a0 * b2 + a2 * b0 + a3 * b1 - a1 * b3,
                     a0 * b3 + a3 * b0 + a1 * b2 - a2 * b1])


def _as_controls(u):
    u = np.asarray(u, dtype=float)
    if u.ndim != 2 or u.shape[1] not in (2, 3):
        raise ValueError("controls must have shape (n, 2) or (n, 3)")
    if u.shape[1] == 2:
        u = np.column_stack([u, np.zeros(len(u))])
    return np.ascontiguousarray(u)


def _ensemble_fields(b1, off):
    b1, off = (np.atleast_1d(np.asarray(value, dtype=float)) for value in (b1, off))
    if b1.ndim != 1 or off.ndim != 1:
        raise ValueError("amplitude scales and offsets must be scalars or one-dimensional arrays")
    return tuple(np.ascontiguousarray(value) for value in np.broadcast_arrays(b1, off))


def propagate_quaternions(u, dt, b1, off, scheme="exact", use_native=True, buffers=None):
    """Propagate an ensemble through the pulse ``u`` (n, 2 or 3), in rad/s.

    Member ``i`` sees the field ``(b1_i u_x, b1_i u_y, u_z + off_i)``. Scalars broadcast over the
    ensemble. Returns ``(q, cache)``
    with ``q`` (n+1, 4, m), where ``U = q0 I - i q.sigma``; ``cache`` feeds :func:`pull_back`.
    ``buffers`` is an optional pair of arrays (n+1, 4, m), (n, 4, m) to write into.
    """
    u = _as_controls(u)
    n = len(u)
    dt = np.ascontiguousarray(np.broadcast_to(np.asarray(dt, dtype=float), (n,)))
    b1, off = _ensemble_fields(b1, off)
    m = len(b1)
    if buffers is None:
        q, work = np.empty((n + 1, 4, m)), np.empty((n, 4, m))
    else:
        q, work = buffers
        if q.shape != (n + 1, 4, m) or work.shape != (n, 4, m):
            raise ValueError("trajectory and work buffers have incompatible shapes")
        if not q.flags.writeable or not work.flags.writeable:
            raise ValueError("trajectory and work buffers must be writable")
    q[0] = 0.0
    q[0, 0] = 1.0
    lib = native.load() if use_native else None
    if lib is not None:
        lib.scwy_forward(SCHEMES[scheme], n, m, u, dt, b1, off, q, work)
    else:
        for k in range(n):
            h = np.stack([b1 * u[k, 0], b1 * u[k, 1], u[k, 2] + off])
            e0, s, g, d = su2_slice_coefficients(np.sum(h * h, axis=0), 0.5 * dt[k], scheme)
            q[k + 1] = _qmul(np.concatenate([e0[None], s * h]), q[k])
            work[k] = e0, s, g, d
    return q, (u, b1, off, work, lib)


def pull_back(q, cache, p, per_member=False):
    """Reverse pass: gradient of a loss with terminal cotangent ``p = dL/dq_n`` (4, m).

    Returns dL/du (n, 3) summed over members, or dL/dH (n, 3, m) if ``per_member``.
    """
    u, b1, off, work, lib = cache
    n, m = len(u), len(b1)
    p = np.array(p, dtype=float, order="C")
    if p.shape != (4, m):
        raise ValueError("terminal cotangent must have shape (4, m)")
    grad = np.empty((n, 3, m) if per_member else (n, 3))
    if lib is not None:
        lib.scwy_backward(n, m, u, b1, off, q, work, p, int(per_member), grad, np.empty((3, m)))
        return grad
    conj = np.array([1.0, -1.0, -1.0, -1.0])[:, None]
    for k in range(n - 1, -1, -1):
        h = np.stack([b1 * u[k, 0], b1 * u[k, 1], u[k, 2] + off])
        e0, s, g, d = work[k]
        v = _qmul(p, conj * q[k])
        dh = (v[0] * g + d * np.sum(v[1:] * h, axis=0)) * h + s * v[1:]
        grad[k] = dh if per_member else (b1 @ dh[0], b1 @ dh[1], dh[2].sum())
        p = _qmul(conj * np.concatenate([e0[None], s * h]), p)
    return grad


def quaternion_rotate(q, s):
    """Apply the quaternions ``q`` (4, m) to Bloch vectors ``s`` (3,) or (3, m); returns (3, m)."""
    s = np.asarray(s, dtype=float)
    s = np.broadcast_to(s[:, None] if s.ndim == 1 else s, (3, q.shape[1]))
    v = q[1:]
    return ((q[0] ** 2 - np.sum(v * v, axis=0)) * s + 2 * v * np.sum(v * s, axis=0)
            + 2 * q[0] * np.cross(v, s, axis=0))


def quaternion_matrix(q):
    """2x2 matrices (m, 2, 2) of quaternions (4, m)."""
    q = np.asarray(q)
    return (q[0][:, None, None] * np.eye(2) - 1j * np.einsum("jm,jab->mab", q[1:], PAULI))


# --------------------------------------------------------------------------- Bloch T1/T2


def expm_batch(a):
    """Exponential of a stack of small matrices by scaling and squaring of a Taylor polynomial.

    Truncation error is below 1e-17 relative to the scaled norm; the result is accurate to
    rounding for the well-scaled generators used here.
    """
    a = np.asarray(a)
    size = np.max(np.sum(np.abs(a), axis=-1)) if a.size else 0.0
    squarings = max(0, int(np.ceil(np.log2(size / 0.5)))) if size > 0.5 else 0
    x = a / 2.0 ** squarings
    out = np.broadcast_to(np.eye(a.shape[-1], dtype=a.dtype), a.shape)
    for k in range(14, 0, -1):
        out = np.eye(a.shape[-1]) + (x @ out) / k
    for _ in range(squarings):
        out = out @ out
    return out


def bloch_affine(h, r1, r2, m0=1.0):
    """Generator (..., 4, 4) of the Bloch equation acting on (s_x, s_y, s_z, 1)."""
    h = np.asarray(h)
    x, y, z = h[..., 0], h[..., 1], h[..., 2]
    a = np.zeros(h.shape[:-1] + (4, 4), dtype=h.dtype)
    a[..., 0, 1], a[..., 0, 2] = -z, y
    a[..., 1, 0], a[..., 1, 2] = z, -x
    a[..., 2, 0], a[..., 2, 1] = -y, x
    a[..., 0, 0] = a[..., 1, 1] = -r2
    a[..., 2, 2] = -r1
    a[..., 2, 3] = r1 * m0
    return a


def bloch_propagate(s0, u, dt, b1, off, t1=np.inf, t2=np.inf, m0=1.0, trajectory=False):
    """Exact Bloch evolution with relaxation for an ensemble; returns (3, m) or (n+1, 3, m).

    Requires 1/T2 >= 1/(2 T1), which every completely positive relaxation satisfies.
    """
    r1, r2 = 1.0 / t1, 1.0 / t2
    if r2 < 0.5 * r1 * (1 - 1e-12):
        raise ValueError("T2 > 2 T1 is unphysical")
    u = _as_controls(u)
    dt = np.broadcast_to(np.asarray(dt, dtype=float), (len(u),))
    b1, off = np.atleast_1d(b1), np.atleast_1d(off)
    s = np.empty((len(b1), 4))
    s[:, :3], s[:, 3] = np.broadcast_to(np.asarray(s0, dtype=float), (len(b1), 3)), 1.0
    path = [s[:, :3].T.copy()]
    for k in range(len(u)):
        h = np.column_stack([b1 * u[k, 0], b1 * u[k, 1], u[k, 2] + off])
        s = np.einsum("mij,mj->mi", expm_batch(bloch_affine(h, r1, r2, m0) * dt[k]), s)
        if trajectory:
            path.append(s[:, :3].T.copy())
    return np.array(path) if trajectory else s[:, :3].T
