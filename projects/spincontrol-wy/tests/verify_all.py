"""Independent verification.

    python -I -B tests/verify_all.py                 everything
    python -I -B tests/verify_all.py llg gradients   selected sections

Reference values come from code in this file only: exact rational arithmetic, adaptive high-order
integration (DOP853), SciPy's matrix exponential, and closed forms on real 3-vectors.  None of it
calls the library's propagation or gradient code.  Prints a JSON report, identical from run to run
on one machine, and exits nonzero if any check fails.
"""
import os

for _name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_name, "1")

import ast
import json
import sys
from fractions import Fraction
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import minimize

from spincontrol_wy import baselines, native, optimizer, propagator

REPORT = {}
SECTION = [""]


def record(name, value, limit, *, above=False):
    """Pass if ``value`` < ``limit`` (or > with ``above``, used for negative controls)."""
    value = float(value)
    ok = bool(value > limit if above else value < limit)
    REPORT.setdefault(SECTION[0], {})[name] = {
        "value": float(f"{value:.3g}"), ("must_exceed" if above else "limit"): limit, "pass": ok}


# ------------------------------------------------------------------ reference implementations


def ode(rhs, start, duration):
    out = solve_ivp(lambda t, y: rhs(y), (0.0, duration), start, method="DOP853", rtol=1e-13,
                    atol=1e-14)
    return out.y[:, -1]


def llg_ode(s, h, dt, gamma, alpha):
    hx, hy, hz = h

    def rhs(v):
        x, y, z = v
        a, b, c = y * hz - z * hy, z * hx - x * hz, x * hy - y * hx
        return [-gamma * a - alpha * (y * c - z * b), -gamma * b - alpha * (z * a - x * c),
                -gamma * c - alpha * (x * b - y * a)]
    return ode(rhs, s, dt)


def cross(a, b):
    return np.stack([a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                     a[0] * b[1] - a[1] * b[0]])


def llg_closed(s, h, dt, gamma, alpha):
    """LLG slice on a real 3-vector: rapidity addition along h, damped rotation across it.

    Analytic in ``h``, so it accepts complex perturbations.
    """
    size = np.sqrt(h[0] ** 2 + h[1] ** 2 + h[2] ** 2)
    n = h / size
    along = n[0] * s[0] + n[1] * s[1] + n[2] * s[2]
    across = s - along * n
    x, f = alpha * size * dt, gamma * size * dt
    down = np.cosh(x) + along * np.sinh(x)
    return ((np.sinh(x) + along * np.cosh(x)) * n + np.cos(f) * across
            + np.sin(f) * cross(n, across)) / down


def rotate(v, h, dt):
    """Rodrigues rotation of v by |h| dt about h; analytic in ``h``."""
    size = np.sqrt(h[0] ** 2 + h[1] ** 2 + h[2] ** 2)
    n, f = h / size, size * dt
    along = n[0] * v[0] + n[1] * v[1] + n[2] * v[2]
    return along * n + np.cos(f) * (v - along * n) + np.sin(f) * cross(n, v)


def field(u, b1, off):
    """Member fields (3, m) for one slice."""
    return np.stack([u[0] * b1, u[1] * b1, 0 * u[0] + off])


def final_rotation(u, dt, b1, off):
    """Images of the three axes under the whole pulse: columns of the rotation, (3, 3, m)."""
    out = []
    for j in range(3):
        v = np.zeros((3, len(b1)), dtype=np.asarray(u).dtype)
        v[j] = 1.0
        for k in range(len(u)):
            v = rotate(v, field(u[k], b1, off), dt[k])
        out.append(v)
    return np.stack(out, axis=1)


def gate_fidelity(rotation, target):
    """|tr V* U|^2 / 4 from rotation matrices: (1 + tr R_V^T R_U) / 4."""
    return 0.25 * (1 + np.einsum("ij,ijm->m", target, rotation))


def rotation_about(axis, angle):
    axis = np.asarray(axis, float) / np.linalg.norm(axis)
    k = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return expm(angle * k)


def bloch_generator(h, r1, r2):
    x, y, z = h
    return np.array([[-r2, -z, y, 0], [z, -r2, -x, 0], [-y, x, -r1, r1], [0 * x, 0, 0, 0]])


def loss_of(infidelity, weight, p, u, dt, peak, sar, slew):
    """The documented loss, restated."""
    core = np.sum(weight * infidelity) if p == 1 else np.sum(weight * infidelity ** p) ** (1 / p)
    energy = np.sum(np.sum(u * u, axis=1) * dt) / (peak ** 2 * np.sum(dt))
    step = u[1:] - u[:-1]
    return core + sar * energy + slew * np.sum(step * step) / peak ** 2


def complex_step(function, u):
    grad = np.empty(u.shape)
    for index in np.ndindex(u.shape):
        v = u.astype(complex)
        v[index] += 1e-30j
        grad[index] = np.imag(function(v)) / 1e-30
    return grad


def relative(a, b):
    return np.max(np.abs(a - b)) / max(1e-300, np.max(np.abs(b)))


def unit(rng, *shape):
    v = rng.normal(size=shape + (3,))
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


# ------------------------------------------------------------------ sections


def rational():
    """The spinor formula solves the LLG equation: identities over Q, no rounding anywhere."""
    def mul(a, b):
        return a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]

    def add(*terms):
        return sum(t[0] for t in terms), sum(t[1] for t in terms)

    def conj(a):
        return a[0], -a[1]

    def hopf(w):
        n = sum(x * x for c in w for x in c)
        c = mul(conj(w[0]), w[1])
        up, down = sum(x * x for x in w[0]), sum(x * x for x in w[1])
        return [2 * c[0] / n, 2 * c[1] / n, (up - down) / n]

    def matrix(n, q):
        """I - (1 - q) (I - n.sigma) / 2"""
        half = Fraction(1, 2)
        plus, minus = (half * (1 + q[0]), half * q[1]), (half * (1 - q[0]), -half * q[1])
        x, y, z = n
        return [[add(plus, mul(minus, (z, 0))), mul(minus, (x, -y))],
                [mul(minus, (x, y)), add(plus, mul(minus, (-z, 0)))]]

    def apply(m, w):
        return [add(mul(m[i][0], w[0]), mul(m[i][1], w[1])) for i in (0, 1)]

    def dot(a, b):
        return sum(x * y for x, y in zip(a, b))

    def vec(a, b):
        return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]

    axes = [(1, 2, 2, 3), (2, 3, 6, 7), (-1, 4, 8, 9), (4, -4, 7, 9), (2, 6, -9, 11), (0, 0, 1, 1),
            (-6, -6, 7, 11)]
    phases = [(3, 4, 5), (5, -12, 13), (-8, 15, 17), (1, 0, 1), (0, 1, 1)]
    radii = [Fraction(1), Fraction(1, 2), Fraction(1, 1000), Fraction(99, 100)]
    spinors = [((1, 0), (0, 0)), ((1, 2), (3, -1)), ((0, 1), (1, 0)), ((-2, 5), (7, 3))]
    flow = semigroup = generator = library = cases = 0
    for ax in axes:
        n = [Fraction(c, ax[3]) for c in ax[:3]]
        for ph in phases:
            cos, sin = Fraction(ph[0], ph[2]), Fraction(ph[1], ph[2])
            for r in radii:
                q = (r * cos, r * sin)
                m = matrix(n, q)
                for w0 in spinors:
                    w = [tuple(Fraction(c) for c in pair) for pair in w0]
                    s, got = hopf(w), hopf(apply(m, w))
                    along = dot(s, n)
                    across = [a - along * b for a, b in zip(s, n)]
                    turn = vec(n, across)
                    down = (1 + along) + r * r * (1 - along)
                    want = [(((1 + along) - r * r * (1 - along)) * n[i]
                             + 2 * r * (cos * across[i] + sin * turn[i])) / down for i in range(3)]
                    flow += got != want
                    q2 = mul(q, q)
                    semigroup += hopf(apply(m, apply(m, w))) != hopf(apply(matrix(n, q2), w))
                    # d/dt at t = 0 with |H| = 1: dG = (i gamma - alpha) P_minus
                    for gamma, alpha in ((Fraction(3, 2), Fraction(1, 5)), (Fraction(-2), Fraction(3))):
                        zero = matrix(n, (Fraction(0), Fraction(0)))      # P_plus
                        minus = [add(a, (-b[0], -b[1])) for a, b in zip(w, apply(zero, w))]
                        dw = [mul((-alpha, gamma), c) for c in minus]
                        size = sum(x * x for c in w for x in c)
                        dsize = 2 * sum(x * y for c, d in zip(w, dw) for x, y in zip(c, d))
                        c = add(mul(conj(dw[0]), w[1]), mul(conj(w[0]), dw[1]))
                        dz = 2 * (dot(w[0], dw[0]) - dot(w[1], dw[1]))
                        ds = [(v - dsize * si) / size for v, si in zip((2 * c[0], 2 * c[1], dz), s)]
                        torque = vec(s, n)
                        rhs = [-gamma * a - alpha * b for a, b in zip(torque, vec(s, torque))]
                        generator += ds != rhs
                    cases += 1
                got = propagator.llg_factor([float(c) for c in n], 1.0, np.arctan2(float(sin), float(cos)),
                                            -np.log(float(r)))
                want = np.array([[complex(float(c[0]), float(c[1])) for c in row] for row in m])
                library = max(library, np.max(np.abs(got - want)))
    record("cases_checked", cases, 500, above=True)
    record("flow_map_defects", flow, 0.5)
    record("semigroup_defects", semigroup, 0.5)
    record("generator_equals_llg_defects", generator, 0.5)
    record("library_factor_vs_rational", library, 1e-15)


def llg():
    """Exact LLG propagation against DOP853, including steps far beyond explicit stability."""
    rng = np.random.default_rng(1)
    worst = closed = drift = 0.0
    for damping, turn in ((0.1, 0.5), (1.0, 3.0), (2.5, 0.0), (3.0, 10.0), (6.0, 20.0), (0.0, 25.0)):
        for _ in range(3):
            s, n, size = unit(rng), unit(rng), rng.uniform(0.3, 4)
            gamma, alpha = turn / size, damping / size
            got = propagator.llg_propagate(s, (size * n)[None], 1.0, gamma, alpha)[-1]
            worst = max(worst, np.max(np.abs(got - llg_ode(s, size * n, 1.0, gamma, alpha))))
            closed = max(closed, np.max(np.abs(got - llg_closed(s, size * n, 1.0, gamma, alpha))))
            drift = max(drift, abs(np.linalg.norm(got) - 1))
    record("single_large_step_vs_DOP853", worst, 1e-12)
    record("single_large_step_vs_closed_form", closed, 1e-13)
    record("norm_error", drift, 1e-14)
    h, dt = rng.normal(size=(30, 3)) * 2, rng.uniform(0.2, 1.5, 30)
    path, worst = propagator.llg_propagate(unit(rng), h, dt, 1.3, 0.4), 0.0
    s = path[0]
    for k in range(30):
        s = llg_ode(s, h[k], dt[k], 1.3, 0.4)
        worst = max(worst, np.max(np.abs(path[k + 1] - s)))
    record("trajectory_30_slices_vs_DOP853", worst, 1e-12)
    many = rng.normal(size=(200, 3))
    w = propagator.spinor_from_bloch(unit(rng, 200))
    a = np.einsum("nij,nj->ni", propagator.llg_sl2(many, 2.0, 1.3, 0.4), w)
    b = np.einsum("nij,nj->ni", propagator.llg_factor(many, 2.0, 1.3, 0.4), w)
    record("determinant_one_form_same_action",
           np.max(np.abs(propagator.bloch_from_spinor(a) - propagator.bloch_from_spinor(b))), 1e-13)
    record("determinant_one", np.max(np.abs(np.linalg.det(propagator.llg_sl2(many, 0.7, 1.3, 0.4)) - 1)),
           1e-12)
    long = propagator.llg_propagate(np.array([0.6, 0.0, -0.8]), np.array([[0.0, 0, 50.0]]), 100.0, 1.0, 1.0)
    record("huge_step_reaches_field_direction", np.max(np.abs(long[-1] - [0, 0, 1])), 1e-14)


def integrators():
    """Negative controls: what the usual one-step integrators do at large steps."""
    s, h = np.array([0.6, 0.0, 0.8]), np.array([0.0, 1.0, 0.0])
    gamma, alpha = 1.0, 1.0
    truth = llg_ode(s, h, 3.0, gamma, alpha)
    rk4 = baselines.llg_rk4(s, h, 3.0, gamma, alpha)
    record("rk4_error_at_h_alpha_H_3", np.max(np.abs(rk4 - truth)), 1.0, above=True)
    record("rk4_norm_error_at_h_alpha_H_3", abs(np.linalg.norm(rk4) - 1), 1.0, above=True)
    for name, step in (("explicit_cayley", baselines.llg_explicit_cayley),
                       ("implicit_midpoint", baselines.llg_implicit_midpoint)):
        got = step(s, h, 3.0, gamma, alpha)
        record(f"{name}_error_at_h_alpha_H_3", np.max(np.abs(got - truth)), 0.1, above=True)
        record(f"{name}_norm_error", abs(np.linalg.norm(got) - 1), 1e-12)

    def ratio(step, dt):
        """Growth of a small displacement from the stable pole in one step."""
        tilt = 1e-5
        out = step(np.array([np.sin(tilt), 0.0, np.cos(tilt)]), np.array([0.0, 0, 1]), dt, 0.0, 1.0)
        return np.hypot(out[0], out[1]) / np.sin(tilt)
    record("explicit_cayley_contracts_at_1.9", ratio(baselines.llg_explicit_cayley, 1.9), 1.0)
    record("explicit_cayley_expands_at_2.1", ratio(baselines.llg_explicit_cayley, 2.1), 1.0, above=True)
    record("implicit_midpoint_contracts_at_10", ratio(baselines.llg_implicit_midpoint, 10.0), 1.0)
    record("rk4_contracts_at_2.7", ratio(baselines.llg_rk4, 2.7), 1.0)
    record("rk4_expands_at_2.9", ratio(baselines.llg_rk4, 2.9), 1.0, above=True)
    exact = ratio(lambda s, h, dt, g, a: propagator.llg_propagate(s, h[None], dt, g, a)[-1], 10.0)
    record("exact_contraction_at_10_vs_exp", abs(exact / np.exp(-10.0) - 1), 1e-8)
    # small steps: the baselines are implemented correctly and have their nominal order
    for name, step, order in (("rk4", baselines.llg_rk4, 5), ("explicit_cayley", baselines.llg_explicit_cayley, 2),
                              ("implicit_midpoint", baselines.llg_implicit_midpoint, 3)):
        field_ = np.array([0.3, -1.0, 0.5])
        errors = [np.max(np.abs(step(s, field_, d, 1.3, 0.4) - llg_closed(s, field_, d, 1.3, 0.4)))
                  for d in (0.2, 0.1)]
        record(f"{name}_local_order_minus_{order}", abs(np.log2(errors[0] / errors[1]) - order), 0.35)


def coherent():
    """SU(2) ensemble propagation against the matrix exponential, on both code paths."""
    rng = np.random.default_rng(2)
    n, m = 40, 6
    u, dt = rng.normal(size=(n, 3)) * 3, rng.uniform(0.01, 3.0, n)
    b1, off = rng.uniform(0.8, 1.2, m), rng.normal(size=m)
    x, y, z = np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])
    reference = []
    for i in range(m):
        total = np.eye(2, dtype=complex)
        for k in range(n):
            hx, hy, hz = b1[i] * u[k, 0], b1[i] * u[k, 1], u[k, 2] + off[i]
            total = expm(-0.5j * dt[k] * (hx * x + hy * y + hz * z)) @ total
        reference.append(total)
    q = {}
    for path, flag in (("native", True), ("numpy", False)):
        q[path] = propagator.propagate_quaternions(u, dt, b1, off, use_native=flag)[0][-1]
        record(f"{path}_vs_expm", np.max(np.abs(propagator.quaternion_matrix(q[path]) - reference)), 1e-12)
    record("native_vs_numpy", np.max(np.abs(q["native"] - q["numpy"])), 1e-13)
    vectors = final_rotation(u[:, :2], dt, b1, off)
    q = propagator.propagate_quaternions(u[:, :2], dt, b1, off)[0][-1]
    record("rotation_vs_rodrigues",
           max(np.max(np.abs(propagator.quaternion_rotate(q, np.eye(3)[j]) - vectors[:, j])) for j in range(3)),
           1e-12)

    angles = np.array([1e4, 1e8, 1e20])
    q = propagator.propagate_quaternions([[2.0, 0.0]], 1.0, angles, 0.0)[0][-1]
    expected = np.stack([np.cos(angles), np.sin(angles), np.zeros(3), np.zeros(3)])
    record("large_angles_and_scalar_offset", np.max(np.abs(q - expected)), 1e-13)

    invalid = [([[1, 0, 0, 0]], [1.0], [0.0]), ([[1, 0]], [1.0, 1.0, 1.0], [0.0, 0.0])]
    refused = 0
    for controls, scale, offset in invalid:
        try:
            propagator.propagate_quaternions(controls, 1.0, scale, offset)
        except ValueError:
            refused += 1
    record("invalid_native_input_shapes_refused", abs(len(invalid) - refused), 0.5)


def bloch():
    """Bloch T1/T2 propagation, and why it is not the LLG equation."""
    rng = np.random.default_rng(3)
    n, m, t1, t2 = 12, 4, 3.0, 0.8
    u, dt = rng.normal(size=(n, 2)) * 2, rng.uniform(0.1, 2.0, n)
    b1, off, s0 = rng.uniform(0.8, 1.2, m), rng.normal(size=m), unit(rng)
    got = propagator.bloch_propagate(s0, u, dt, b1, off, t1, t2)
    by_expm, by_ode = np.empty((3, m)), np.empty((3, m))
    for i in range(m):
        a, b = np.append(s0, 1.0), s0
        for k in range(n):
            g = bloch_generator((b1[i] * u[k, 0], b1[i] * u[k, 1], off[i]), 1 / t1, 1 / t2)
            a = expm(g * dt[k]) @ a
            b = ode(lambda v, g=g: g[:3, :3] @ v + g[:3, 3], b, dt[k])
        by_expm[:, i], by_ode[:, i] = a[:3], b
    record("vs_expm", np.max(np.abs(got - by_expm)), 1e-13)
    record("vs_DOP853", np.max(np.abs(got - by_ode)), 1e-12)
    lengths = {}
    for label, pair in (("T2_much_shorter", (3.0, 0.8)), ("T1_equals_2_T2", (2.0, 1.0)),
                        ("T2_equals_2_T1", (1.0, 2.0))):
        path = propagator.bloch_propagate([1.0, 0, 0], np.zeros((40, 2)), 0.05, [1.0], [0.0], *pair,
                                          trajectory=True)
        lengths[label] = np.min(np.linalg.norm(path, axis=1))
        record(f"bloch_shrinks_{label}", 1 - lengths[label], 0.1, above=True)
    level = np.linalg.norm(propagator.llg_propagate(unit(rng), rng.normal(size=(40, 3)), 0.5, 1.0, 0.3), axis=-1)
    record("llg_keeps_unit_length", np.max(np.abs(level - 1)), 1e-14)
    try:
        propagator.bloch_propagate([1.0, 0, 0], np.zeros((1, 2)), 1.0, [1.0], [0.0], 1.0, 2.5)
        refused = 0
    except ValueError:
        refused = 1
    record("unphysical_T2_refused", refused, 0.5, above=True)


def gradients():
    """Analytic adjoints against complex-step derivatives of the reference propagators."""
    rng = np.random.default_rng(4)
    n, m, peak = 9, 5, 3.0
    dt = rng.uniform(0.1, 1.2, n)
    ens = optimizer.Ensemble(rng.uniform(0.8, 1.2, m), rng.normal(size=m), rng.dirichlet(np.ones(m)))
    u = rng.normal(size=(n, 2)) * 1.5
    axis, angle = np.array([1.0, 0.5, -0.3]), 2.1
    target, matrix = optimizer.rotation_quaternion(axis, angle), rotation_about(axis, angle)
    start, goal = unit(rng), unit(rng)
    gate_loss, state_loss = {}, {}
    for p in (1, 4):
        def gate(v, p=p):
            infid = 1 - gate_fidelity(final_rotation(v, dt, ens.b1, ens.off), matrix)
            return loss_of(infid, ens.weight, p, v, dt, peak, 0.2, 0.1)

        def state(v, p=p):
            s = np.repeat(start[:, None], m, axis=1).astype(v.dtype)
            for k in range(n):
                s = rotate(s, field(v[k], ens.b1, ens.off), dt[k])
            return loss_of(0.5 * (1 - goal @ s), ens.weight, p, v, dt, peak, 0.2, 0.1)

        def rk4(v, p=p):
            s = np.repeat(start[:, None], m, axis=1).astype(v.dtype)
            for k in range(n):
                h, d = field(v[k], ens.b1, ens.off), dt[k]
                a = cross(h, s)
                b = cross(h, s + 0.5 * d * a)
                c = cross(h, s + 0.5 * d * b)
                s = s + d / 6 * (a + 2 * b + 2 * c + cross(h, s + d * c))
            return loss_of(0.5 * (1 - goal @ s), ens.weight, p, v, dt, peak, 0.2, 0.1)

        for label, function, goal_, scheme in (("gate", gate, target, "exact"),
                                               ("state", state, (start, goal), "exact"),
                                               ("rk4_state", rk4, (start, goal), "rk4_bloch")):
            want = complex_step(function, u)
            for path, flag in (("native", True), ("numpy", False)):
                problem = optimizer.PulseProblem(ens, dt, n, goal_, peak, scheme=scheme, p=p, sar=0.2,
                                                 slew=0.1, use_native=flag)
                loss, grad = problem.loss_and_grad(u)
                record(f"{label}_p{p}_{path}_loss", abs(loss / function(u) - 1), 1e-12)
                record(f"{label}_p{p}_{path}_gradient", relative(grad, want), 1e-9)
    # LLG with a three-component field
    bias, v3 = rng.normal(size=(m, 3)) * 0.3, rng.normal(size=(n, 3))

    def llg_loss(v):
        s = np.repeat(start[:, None], m, axis=1).astype(v.dtype)
        for k in range(n):
            s = llg_closed(s, v[k][:, None] * ens.b1 + bias.T, dt[k], 1.3, 0.4)
        return loss_of(0.5 * (1 - goal @ s), ens.weight, 2, v, dt, peak, 0.2, 0.1)

    problem = optimizer.LLGProblem(ens.b1, bias, ens.weight, dt, n, start, goal, peak, gamma=1.3, alpha=0.4,
                                   p=2, sar=0.2, slew=0.1)
    loss, grad = problem.loss_and_grad(v3)
    record("llg_loss", abs(loss / llg_loss(v3) - 1), 1e-12)
    record("llg_gradient", relative(grad, complex_step(llg_loss, v3)), 1e-9)

    def bloch_loss(v):
        out = []
        for i in range(m):
            s = np.append(start, 1.0)
            for k in range(n):
                h = (ens.b1[i] * v[k, 0], ens.b1[i] * v[k, 1], ens.off[i])
                s = expm(bloch_generator(h, 1 / 5.0, 1 / 2.0) * dt[k]) @ s
            out.append(0.5 * (1 - goal @ s[:3]))
        return loss_of(np.array(out), ens.weight, 2, v, dt, peak, 0.2, 0.1)

    problem = optimizer.BlochProblem(ens, dt, n, start, goal, peak, t1=5.0, t2=2.0, p=2, sar=0.2, slew=0.1)
    loss, grad = problem.loss_and_grad(u)
    record("bloch_loss", abs(loss / bloch_loss(u) - 1), 1e-12)
    record("bloch_gradient", relative(grad, complex_step(bloch_loss, u)), 1e-9)
    # small-angle branch, and a realistic size checked along one direction
    tiny = u * 1e-6
    ens0 = optimizer.Ensemble(ens.b1, ens.off * 1e-6, ens.weight)
    problem = optimizer.PulseProblem(ens0, dt, n, (start, goal), peak)

    def small(v):
        s = np.repeat(start[:, None], m, axis=1).astype(v.dtype)
        for k in range(n):
            s = rotate(s, field(v[k], ens0.b1, ens0.off), dt[k])
        return np.sum(ens0.weight * 0.5 * (1 - goal @ s))
    record("small_angle_gradient", relative(problem.loss_and_grad(tiny)[1], complex_step(small, tiny)), 1e-9)
    big_u, big_dt = rng.normal(size=(256, 2)), np.full(256, 0.05)
    grid = optimizer.Ensemble.grid(np.linspace(0.8, 1.2, 7), np.linspace(-3, 3, 21))
    way = rng.normal(size=big_u.shape)

    def along(eps):
        infid = 1 - gate_fidelity(final_rotation(big_u + eps * way, big_dt, grid.b1, grid.off), matrix)
        return np.sum(grid.weight * infid)
    grad = optimizer.PulseProblem(grid, big_dt, 256, target, peak).loss_and_grad(big_u)[1]
    want = np.imag(along(1e-30j)) / 1e-30
    record("256_slices_147_members_directional", abs(np.sum(grad * way) / want - 1), 1e-9)


def scan():
    """Tree-reduced prefix products against the sequential loop."""
    rng = np.random.default_rng(5)
    for n in (1, 2, 7, 64, 1000, 4096):
        mats = propagator.llg_sl2(rng.normal(size=(n, 3)), 0.4, 1.0, 0.0)
        tree, depth, _ = propagator.prefix_scan(mats)
        total, worst = np.eye(2, dtype=complex), 0.0
        for k in range(n):
            total = mats[k] @ total
            worst = max(worst, np.max(np.abs(tree[k] - total)))
        record(f"unitary_n{n}", worst, 1e-13)
        record(f"depth_excess_n{n}", abs(depth - int(np.ceil(np.log2(n)))), 0.5)
    fields = rng.normal(size=(4096, 3))
    tree = propagator.prefix_scan(propagator.llg_factor(fields, 0.4, 1.0, 0.2), normalize=True)[0]
    s0 = unit(rng)
    path = propagator.llg_propagate(s0, fields, 0.4, 1.0, 0.2)[1:]
    by_tree = propagator.bloch_from_spinor(tree @ propagator.spinor_from_bloch(s0))
    record("damped_n4096_bloch_vectors", np.max(np.abs(by_tree - path)), 1e-13)


def load(name):
    return json.loads((ROOT / "results" / f"{name}.json").read_text())


def stored_mri():
    """Published MRI numbers recomputed from the stored waveforms."""
    results, pulses = load("mri"), load("mri_pulses")
    hz = 2 * np.pi
    peak = hz * 42.577478518e6 * 20e-6
    scale, offset = np.linspace(0.8, 1.2, 21), hz * np.linspace(-500, 500, 81)
    b1, off = (a.ravel() for a in np.meshgrid(scale, offset, indexing="ij"))
    worst = excess = energy = relaxed = 0.0
    count = 0
    for task, rows in results["tasks"].items():
        for name, row in rows.items():
            entry = pulses[f"mri_{task}_{name}"]
            u, dt = np.array(entry["u"]), np.array(entry["dt"])
            if len(u) > 256:
                continue                                    # the 1024-slice adiabatic pulses are slow
            count += 1
            safe = np.where(off == 0, 1e-9, off)            # keeps the reference off its 0/0 point
            r = final_rotation(u, dt, b1, safe)
            fid = (gate_fidelity(r, np.diag([1.0, -1, -1])) if task == "refocus" else
                   0.5 * (1 + r[0, 2]) if task == "excite" else 0.5 * (1 - r[2, 2]))
            worst = max(worst, abs(np.mean(fid) - row["mean"]), abs(np.min(fid) - row["worst"]))
            excess = max(excess, np.max(np.hypot(u[:, 0], u[:, 1])) / peak - 1)
            got = np.sum(np.sum(u * u, axis=1) * dt) / (peak / 20) ** 2 * 1e3
            energy = max(energy, abs(got / row["energy_uT2ms"] - 1))
    record("pulses_checked", count, 20, above=True)
    record("fidelity_differences", worst, 2e-6)
    record("peak_amplitude_excess", excess, 1e-12)
    record("energy_relative_difference", energy, 1e-5)
    entry, row = pulses["mri_excite_exact_N32"], results["tasks"]["excite"]["exact_N32"]
    values = []
    for a in np.linspace(0.8, 1.2, 9):
        for f in hz * np.linspace(-500, 500, 21):
            s = np.array([0.0, 0, 1, 1])
            for (x, y), d in zip(entry["u"], entry["dt"]):
                s = expm(bloch_generator((a * x, a * y, f), 1 / 0.832, 1 / 0.0796) * d) @ s
            values.append(0.5 * (1 + s[0]))
    relaxed = max(abs(np.mean(values) - row["mean_relaxed"]), abs(np.min(values) - row["worst_relaxed"]))
    record("fidelity_with_relaxation_difference", relaxed, 2e-6)


def stored_gates():
    """Published gate numbers: plane areas, and a continuous search for the true worst case."""
    results, pulses = load("gates"), load("gates_pulses")
    targets = {"X": rotation_about([1, 0, 0], np.pi), "H_virtual_z": rotation_about([0, 1, 0], np.pi / 2),
               "H_direct": rotation_about([1, 0, 1], np.pi)}
    axis = np.linspace(-0.1, 0.1, 80)                       # no node at zero, unlike the benchmark
    a, d = (v.ravel() for v in np.meshgrid(axis, axis, indexing="ij"))
    area = worst = 0.0
    full = {}
    for gate, rows in results["gates"].items():
        for name, row in rows.items():
            entry = pulses[f"gate_{gate}_{name}"]
            u, dt = np.array(entry["u"]), np.array(entry["dt"])
            infid = 1 - gate_fidelity(final_rotation(u, dt, 1 + a, d), targets[gate])
            for key, level in (("area_1e-4", 1e-4), ("area_1e-3", 1e-3)):
                area = max(area, abs(np.mean(infid < level) - row[key]))
            worst = max(worst, np.max(infid) / row["worst"] - 1)
            if row["area_1e-4"] == 1.0:
                def negative(x, u=u, dt=dt, target=targets[gate]):
                    r = final_rotation(u, dt, np.array([1 + x[0] / 10]), np.array([x[1] / 10 + 1e-12]))
                    return -1e4 * (1 - gate_fidelity(r, target)[0])
                seeds = np.argsort(-infid)[[0, 40, 400]]
                full[f"{gate}_{name}"] = max(
                    -minimize(negative, [10 * a[i], 10 * d[i]], method="L-BFGS-B",
                              bounds=[(-1, 1), (-1, 1)]).fun * 1e-4 for i in seeds)
    record("area_difference", area, 0.02)
    record("grid_worst_case_exceeded_by", worst, 0.01)
    record("gates_claimed_below_1e-4_everywhere", len(full), 5, above=True)
    record("largest_infidelity_found_among_them", max(full.values()), 1e-4)


def stored_sensing():
    """Comb selectivity against closed forms, and one pulse train simulated from scratch."""
    results = load("sensing")
    chosen = results["selectivity"]
    t1, t2, h = 1.0, 0.5, 0.05

    def iterated(theta):
        """Matched over anti-phase amplitude after iterating the pulse train to its steady state."""
        values = []
        for sign in (1.0, -1.0):
            free = expm(bloch_generator((0.0, 0.0, 0.0), 1 / t1, 1 / t2) * h)
            kick = np.eye(4)
            kick[:3, :3] = rotation_about([1, 0, 0], theta)
            cycle = np.diag([sign, sign, 1.0, 1.0]) @ kick @ free
            s = np.linalg.matrix_power(cycle, 4000) @ np.array([0.0, 0, 1, 1])
            values.append(np.hypot(s[0], s[1]))
        return values[0] / values[1]
    record("coth_law_at_1e-6_rad", abs(iterated(1e-6) * np.tanh(h / (2 * t2)) - 1), 1e-8)
    record("stored_small_angle_rows", max(abs(r["measured"] * np.tanh(r["h_over_T2"] / 2) - 1)
                                          for r in chosen["small_angle"]), 1e-5)
    record("selectivity_is_one_at_cos_theta_exp_minus_h_over_T1", abs(iterated(np.arccos(np.exp(-h / t1))) - 1),
           1e-10)
    worst = max(abs(iterated(np.radians(r["theta_deg"])) / r["measured"] - 1) for r in chosen["saturation"])
    record("saturation_vs_iterated_train", worst, 1e-5)
    record("coth_law_fails_at_90_degrees", chosen["saturation"][-1]["coth"] / chosen["saturation"][-1]["measured"],
           100.0, above=True)
    # XY-8 with 20 ns pulses: response to a weak tone by finite difference of the full simulation
    rabi, spacing, omega = 2 * np.pi * 25e6, 1e-6, np.pi / 1e-6
    b1 = np.repeat([0.95, 1.0, 1.05], 3)
    off = 2 * np.pi * 2.16e6 * np.tile([-1.0, 1e-9, 1.0], 3)
    phases = np.array([0, 1, 0, 1, 1, 0, 1, 0]) * np.pi / 2

    def readout(rate, shift):
        s = np.zeros((3, 9))
        s[0], now = 1.0, 0.0

        def advance(s, now, duration, x, y, parts):
            step = duration / parts
            for j in range(parts):
                tone = rate * (np.sin(omega * (now + step) + shift) - np.sin(omega * now + shift)) / omega / step
                s, now = rotate(s, field(np.array([x, y]), b1, off + tone), step), now + step
            return s, now
        for k in range(8):
            s, now = advance(s, now, (0.49 if k == 0 else 0.98) * spacing, 0.0, 0.0, 1)
            s, now = advance(s, now, 20e-9, rabi * np.cos(phases[k]), rabi * np.sin(phases[k]), 40)
        return np.mean(advance(s, now, 0.49 * spacing, 0.0, 0.0, 1)[0][1])
    parts = [(readout(2e3, f) - readout(-2e3, f)) / 4e3 for f in (0.0, -np.pi / 2)]
    ideal = 2 / np.pi * 8 * spacing
    row = next(r for r in results["trains"]["xy8_hard"] if r["pulses"] == 8)
    chi_free = row["response_retained"] * np.exp(row["chi_mean"])
    record("xy8_response_vs_direct_simulation", abs(np.hypot(*parts) / ideal / chi_free - 1), 1e-4)
    checks = results["monte_carlo_64_pulses"]
    record("noise_model_vs_monte_carlo_sigmas",
           max(abs(c["predicted"] - c["simulated"]) / c["standard_error"] for name, c in checks.items()
               if name.startswith("xy8")), 4.0)
    eta = {name: r["eta_nT_per_rtHz"] for name, r in results["best"].items()}
    record("ideal_cpmg_equals_ideal_xy8", abs(eta["cpmg_hard_no_pulse_error"] / eta["xy8_hard_no_pulse_error"] - 1),
           1e-3)


def hygiene():
    """Repository rules: no bare assert statements, no byte-code caches, no private paths."""
    asserts = private = caches = 0
    marker = "/" + "home" + "/"
    for path in sorted(ROOT.rglob("*")):
        if path.name == "__pycache__" or path.suffix == ".pyc":
            caches += 1
        if path.is_file() and path.suffix in {".py", ".md", ".c", ".json", ".toml", ""}:
            text = path.read_text()
            private += marker in text
            if path.suffix == ".py":
                asserts += sum(isinstance(node, ast.Assert) for node in ast.walk(ast.parse(text)))
    record("assert_statements", asserts, 0.5)
    record("bytecode_caches", caches, 0.5)
    record("files_with_private_paths", private, 0.5)


SECTIONS = [rational, llg, integrators, coherent, bloch, gradients, scan, stored_mri, stored_gates,
            stored_sensing, hygiene]


def main(names):
    known = {f.__name__: f for f in SECTIONS}
    unknown = [n for n in names if n not in known]
    if unknown:
        print(f"unknown sections: {unknown}; choose from {list(known)}")
        return 2
    for name in names or known:
        SECTION[0] = name
        known[name]()
    checks = [c["pass"] for section in REPORT.values() for c in section.values()]
    REPORT["summary"] = {"checks": len(checks), "failed": checks.count(False),
                         "native_kernel": native.load() is not None}
    print(json.dumps(REPORT, indent=1, sort_keys=True))
    return int(not all(checks))


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
