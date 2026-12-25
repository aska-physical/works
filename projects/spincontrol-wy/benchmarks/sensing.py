"""Benchmark 3: AC magnetometry with a single NV centre, and what limits comb selectivity.

Sensor: 0.5 MHz target tone, pulse spacing h = 1 us, peak Rabi frequency 25 MHz (20 ns pi pulse).
Errors: 14N hyperfine detuning -2.16, 0, +2.16 MHz and Rabi errors -5, 0, +5 %, nine members.
Noise: Ornstein-Uhlenbeck bath (40 kHz rms, 10 us correlation time) + 1/f noise (10 kHz rms between
100 Hz and 10 MHz) + a Markovian coherence time of 500 us.

The sensing response is exact to first order in the signal and exact in the pulses: the derivative
of the readout with respect to the detuning in every slice is what the adjoint pass returns, so
finite pulse width and pulse errors are included without a filter-function approximation.  Noise
enters through the Gaussian (second-cumulant) formula with the same response, which a Monte Carlo
simulation of the full dynamics checks.
"""
from common import SEED, parallel

import numpy as np
from scipy.optimize import minimize

from spincontrol_wy import baselines
from spincontrol_wy.propagator import (bloch_affine, expm_batch, propagate_quaternions, pull_back,
                                       quaternion_rotate)

GAMMA_E = 2 * np.pi * 28.02495e9                           # rad/s/T
H = 1e-6                                                   # pulse spacing = half signal period
OMEGA = np.pi / H
RABI = 2 * np.pi * 25e6
CONTRAST, OVERHEAD, T2_MARKOV = 0.03, 5e-6, 500e-6
HYPERFINE = 2 * np.pi * 2.16e6
ERRORS = (0.05, HYPERFINE)                                  # Rabi error, detuning
OU_RMS, OU_TIME = 2 * np.pi * 40e3, 10e-6
PINK_RMS, PINK_BAND, PINK_BETA = 2 * np.pi * 10e3, (2 * np.pi * 100, 2 * np.pi * 1e7), 1.0
XY8 = np.array([0, 1, 0, 1, 1, 0, 1, 0]) * np.pi / 2
GRAIN = 10e-9                                              # s, time resolution for noise integrals


def members(errors=ERRORS):
    """Nine ensemble members: every combination of (-1, 0, 1) times the two error sizes."""
    amplitude, detuning = errors
    return (np.repeat(1 + amplitude * np.array([-1.0, 0, 1]), 3),
            np.tile(detuning * np.array([-1.0, 0, 1]), 3))


def noise_psd(w):
    """Two-sided spectrum of the detuning noise, rad^2/s."""
    w = np.maximum(np.abs(w), 1e-9)
    low, high = PINK_BAND
    level = np.pi * PINK_RMS ** 2 / np.log(high / low)
    pink = np.where((w >= low) & (w <= high), level / w ** PINK_BETA, 0.0)
    return 2 * OU_RMS ** 2 * OU_TIME / (1 + (w * OU_TIME) ** 2) + pink


def train(pulse, phases, centers, total, free_parts=1):
    """Slices (u, dt) of a pulse train.  ``pulse`` = (u, dt) in rad/s and s, centred on ``centers``.

    One slice per free interval is exact for the response; the Monte Carlo needs ``free_parts`` > 1
    because the noise varies during free evolution.
    """
    shape, step = pulse
    width = float(np.sum(step))
    u, dt, now = [], [], 0.0
    for center, phase in zip(centers, phases):
        gap = center - 0.5 * width - now
        if gap < 0:
            raise ValueError("pulses overlap")
        c, s = np.cos(phase), np.sin(phase)
        turned = np.column_stack([c * shape[:, 0] - s * shape[:, 1],
                                  s * shape[:, 0] + c * shape[:, 1]])
        u += [np.zeros((free_parts, 2)), turned]
        dt += [np.full(free_parts, gap / free_parts), step]
        now = center + 0.5 * width
    u.append(np.zeros((free_parts, 2)))
    dt.append(np.full(free_parts, (total - now) / free_parts))
    u = np.concatenate(u)
    return np.column_stack([u, np.zeros(len(u))]), np.concatenate(dt)


def response(u, dt, errors=ERRORS):
    """Derivative of the readout <s_y> (start along x) w.r.t. a detuning in each slice: (n, m)."""
    q, cache = propagate_quaternions(u, dt, *members(errors))
    last, x, y = q[-1], np.array([1.0, 0, 0]), np.array([0.0, 1, 0])
    v, cross = last[1:], np.array([0.0, 0, 1])              # x cross y
    cot = np.empty_like(last)
    cot[0] = 2 * cross @ v
    cot[1:] = 2 * (y[:, None] * v[0] + x[:, None] * v[1]) + 2 * last[0] * cross[:, None]
    return pull_back(q, cache, cot, per_member=True)[:, 2]


def _jumps(g, dt):
    """Switching times and jumps of the piecewise-constant response density g/dt."""
    density = g / dt[:, None]
    edge = np.concatenate([[0.0], np.cumsum(dt)])
    zero = np.zeros((1, g.shape[1]))
    return edge, np.concatenate([density, zero]) - np.concatenate([zero, density])


def spectrum(g, dt, w):
    """Fourier transform of the response at nonzero angular frequencies ``w``: (len(w), m)."""
    edge, jump = _jumps(g, dt)
    return (1j / w)[:, None] * (np.exp(1j * np.outer(w, edge)) @ jump)


def spectrum_uniform(g, dt, step, count, block=128):
    """The same at the frequencies step, 2 step, ..., count step, sharing one phase table."""
    edge, jump = _jumps(g, dt)
    table = np.exp(1j * step * np.outer(np.arange(1, block + 1), edge))
    advance, shift = table[-1], np.ones(len(edge), dtype=complex)
    out = []
    for _ in range(0, count, block):
        out.append(table @ (shift[:, None] * jump))
        shift = shift * advance
    w = step * np.arange(1, count + 1)
    return w, (1j / w)[:, None] * np.concatenate(out)[:count]


def decoherence(g, dt):
    """chi of the coherence factor exp(-chi) for every member."""
    total = float(np.sum(dt))
    group = np.floor((np.cumsum(dt) - 0.5 * dt) / GRAIN).astype(int)
    group[dt > GRAIN] = -1 - np.flatnonzero(dt > GRAIN)     # long free intervals stay separate
    start = np.flatnonzero(np.diff(group, prepend=group[0] - 1))
    g, dt = np.add.reduceat(g, start, axis=0), np.add.reduceat(dt, start)
    step = 2 * np.pi / total / 6
    low = np.geomspace(PINK_BAND[0], step, 200)
    w, high = spectrum_uniform(g, dt, step, int(7.5 * OMEGA / step))
    w = np.concatenate([low[:-1], w])
    f = noise_psd(w)[:, None] * np.abs(np.concatenate([spectrum(g, dt, low[:-1]), high])) ** 2
    return np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(w)[:, None], axis=0) / (2 * np.pi)


def sensitivity(u, dt, errors=ERRORS):
    """Minimum detectable field in T/sqrt(Hz) for unit signal-to-noise ratio, and its parts."""
    g, total = response(u, dt, errors), float(np.sum(dt))
    chi = decoherence(g, dt)
    slope = abs(np.mean(np.exp(-chi) * spectrum(g, dt, np.array([OMEGA]))[0]))
    ideal = 2 / np.pi * total
    eta = np.sqrt(total + OVERHEAD) / (CONTRAST * np.exp(-total / T2_MARKOV) * GAMMA_E * slope)
    return {"eta_nT_per_rtHz": eta * 1e9, "response_retained": slope / ideal,
            "chi_mean": float(np.mean(chi))}


def bands(total):
    """Frequencies outside the main lobe: near the carrier, and everything up to 2.5 times it."""
    lobe = 2 * np.pi * 2 / total
    grid = 2 * np.pi / total / 8 * np.arange(1, int(2.5 * OMEGA * total / (2 * np.pi) * 8))
    out = np.abs(grid - OMEGA) >= lobe
    return grid[out & (np.abs(grid - OMEGA) <= 0.4 * OMEGA)], grid[out]


def rejection(u, dt):
    """Carrier response over the largest out-of-band response, in dB (power)."""
    g, total = response(u, dt), float(np.sum(dt))

    def power(w):
        return np.abs(np.mean(spectrum(g, dt, w), axis=1)) ** 2

    carrier = power(np.array([OMEGA]))[0]
    near, wide = bands(total)
    return {"near_band_dB": 10 * np.log10(carrier / np.max(power(near))),
            "full_band_dB": 10 * np.log10(carrier / np.max(power(wide))),
            "third_harmonic_dB": 10 * np.log10(carrier / power(np.array([3 * OMEGA]))[0])}


def tapered_centers(job):
    """Pulse positions that lower out-of-band response while keeping ``keep`` of the carrier.

    Ideal instantaneous pulses are assumed here: the response is a +-1 square wave whose switching
    times are the variables, with an exact gradient.  The shifts are projected so that the two
    signs last equally long; otherwise the static hyperfine detuning is not refocused.
    """
    n, keep, width = job
    total = n * H
    near, wide = bands(total)
    w = np.concatenate([np.array([OMEGA]), near, wide[wide < 0.6 * OMEGA]])
    nominal = (np.arange(n) + 0.5) * H
    sign = np.where(np.arange(n) % 2 == 0, 1.0, -1.0)
    end = (-1.0) ** n * np.exp(1j * w * total)

    def transform(t):
        e = np.exp(1j * np.outer(w, t))
        return (2 * e @ sign - 1 + end) / (1j * w), e

    def balanced(z):
        return z - sign * (sign @ z) / n

    def loss(z):
        y, e = transform(nominal + balanced(z) * H)
        p = np.abs(y) ** 2 / (2 / np.pi * total) ** 2
        dp = 2 * np.real(np.conj(y)[:, None] * 2 * sign * e) * H / (2 / np.pi * total) ** 2
        top = np.max(p[1:])
        soft = (p[1:] / top) ** 8
        side = top * np.sum(soft) ** (1 / 8)
        dside = np.sum(soft) ** (1 / 8 - 1) * (p[1:] / top) ** 7 @ dp[1:]
        lack = max(0.0, keep ** 2 - p[0])
        return (np.log(side / p[0]) + 1e3 * lack ** 2,
                balanced(dside / side - dp[0] / p[0] - 2e3 * lack * dp[0]))

    limit = 0.25 * (1 - 1.05 * width / H)                   # keeps |shift| below half a gap
    best = None
    for s in range(4):
        d = np.random.default_rng([SEED, 3, n, s]).uniform(-0.1, 0.1, n)
        for _ in range(3):
            out = minimize(loss, d, jac=True, method="L-BFGS-B", bounds=[(-limit, limit)] * n,
                           options={"maxiter": 200, "maxcor": 20})
            d = out.x
        if best is None or out.fun < best[0]:
            best = (out.fun, d)
    return nominal + balanced(best[1]) * H


def monte_carlo(job):
    """Full simulation of signal plus noise; returns the measured response of every trajectory."""
    u, dt, chunk, runs = job
    rng = np.random.default_rng([SEED, 4, chunk])
    middle = np.cumsum(dt) - 0.5 * dt
    angle = 0.05                                            # ideal signal phase in rad
    rate = angle / (2 / np.pi * np.sum(dt))
    phase = np.angle(np.mean(spectrum(response(u, dt), dt, np.array([OMEGA]))))
    tone = rate * np.cos(OMEGA * middle - phase)
    decay = np.exp(-np.diff(middle) / OU_TIME)
    kicks = rng.normal(size=(len(dt), runs))
    ou = np.empty_like(kicks)
    ou[0] = kicks[0]
    for k in range(1, len(dt)):
        ou[k] = decay[k - 1] * ou[k - 1] + np.sqrt(1 - decay[k - 1] ** 2) * kicks[k]
    # One tone per logarithmic cell, at a random place in it: with fixed tones the cells, which are
    # as wide as the comb's resonance, would bias the simulated noise at the carrier.
    cell = np.log(PINK_BAND[1] / PINK_BAND[0]) / 400
    w = PINK_BAND[0] * np.exp(cell * (np.arange(400) + rng.uniform(size=400)))
    size = np.sqrt(noise_psd_pink(w) * w * cell / np.pi)
    a, b = rng.normal(size=(2, len(w), runs)) * size[:, None]
    grid = np.outer(middle, w)
    noise = OU_RMS * ou + np.cos(grid) @ a + np.sin(grid) @ b
    values, start = [], np.array([1.0, 0, 0])
    for run_ in range(runs):
        total, out = u.copy(), []
        for direction in (1.0, -1.0):
            total[:, 2] = noise[:, run_] + direction * tone
            q, _ = propagate_quaternions(total, dt, *members())
            out.append(np.mean(quaternion_rotate(q[-1], start)[1]))
        values.append(0.5 * (out[0] - out[1]) / angle)
    return values


def noise_psd_pink(w):
    return noise_psd(w) - 2 * OU_RMS ** 2 * OU_TIME / (1 + (w * OU_TIME) ** 2)


# --------------------------------------------------------------------------- selectivity


def steady_state(theta, period, t1, t2, alternate, width=0.0, parts=64):
    """Transverse steady-state magnetisation just after each pulse of a periodic train.

    ``alternate`` flips the sign of every other pulse.  Uses the exact 4x4 Bloch maps.
    """
    if width == 0:
        c, s = np.cos(theta), np.sin(theta)
        pulse = np.array([[1, 0, 0, 0], [0, c, -s, 0], [0, s, c, 0], [0, 0, 0, 1.0]])
    else:
        a = bloch_affine(np.array([theta / width, 0.0, 0.0]), 1 / t1, 1 / t2) * (width / parts)
        pulse = np.linalg.matrix_power(expm_batch(a[None])[0], parts)
    free = expm_batch(bloch_affine(np.zeros(3), 1 / t1, 1 / t2)[None] * (period - width))[0]
    cycle = pulse @ free
    if alternate:
        cycle = np.diag([-1.0, -1.0, 1.0, 1.0]) @ cycle
    m = np.linalg.solve(np.eye(3) - cycle[:3, :3], cycle[:3, 3])
    return float(np.hypot(m[0], m[1]))


def selectivity():
    """Matched over anti-phase response of a pulsed spin, against coth(h / 2 T2)."""
    out = {"small_angle": [], "saturation": [], "finite_width": [], "finite_train": []}
    t1 = 1.0
    for ratio in (0.02, 0.1, 0.5, 2.0):                    # h / T2
        t2 = 0.5
        h = ratio * t2
        bound = 1 / np.tanh(0.5 * ratio)
        got = steady_state(1e-6, h, t1, t2, False) / steady_state(1e-6, h, t1, t2, True)
        out["small_angle"].append({"h_over_T2": ratio, "coth": bound, "measured": got,
                                   "relative_error": abs(got / bound - 1)})
    h, t2 = 0.05, 0.5
    bound, knee = 1 / np.tanh(h / (2 * t2)), h / np.sqrt(t1 * t2)
    e1, e2 = np.exp(-h / t1), np.exp(-h / t2)
    for theta in (0.01 * knee, 0.1 * knee, knee, float(np.arccos(e1)), np.pi / 4, np.pi / 2):
        got = steady_state(theta, h, t1, t2, False) / steady_state(theta, h, t1, t2, True)
        c = np.cos(theta)
        closed = (1 - (e1 - e2) * c - e1 * e2) / (1 - (e1 + e2) * c + e1 * e2)
        out["saturation"].append({"theta_over_knee": theta / knee, "theta_deg": np.degrees(theta),
                                  "measured": got, "closed_form": closed, "coth": bound})
    for duty in (0.1, 0.5, 0.9):
        got = (steady_state(1e-6, h, t1, t2, False, duty * h)
               / steady_state(1e-6, h, t1, t2, True, duty * h))
        out["finite_width"].append({"duty_cycle": duty, "measured": got, "coth": bound})
    q = np.exp(-h / t2)
    for n in (5, 11, 21, 51, 101):
        out["finite_train"].append({"pulses": n, "coth": bound,
                                    "leaky_accumulator": (1 - q ** n) / (1 - q) * (1 + q) / (1 - (-q) ** n),
                                    "phase_accumulation": float(n)})
    return out


# --------------------------------------------------------------------------- driver


def _evaluate(job):
    name, n, pulse, phases, centers, want, errors = job
    u, dt = train(pulse, phases, centers, n * H)
    row = {"pulses": n, "total_us": n * H * 1e6, "rabi_error": errors[0], **sensitivity(u, dt, errors)}
    if want:
        row.update(rejection(u, dt))
    return name, row


def run(shaped):
    """``shaped`` = (u, dt) of a robust pi pulse from the gate benchmark, in units of the peak
    Rabi frequency."""
    def scaled(pulse, parts=1):
        u, dt = pulse
        u, dt = baselines.split(u, dt, parts)
        return RABI * u, dt / RABI

    pulses = {"hard": scaled(baselines.hard(np.pi, 1.0), 16),
              "corpse_in_bb1": scaled(baselines.corpse_in_bb1(np.pi, 1.0), 12),
              "shaped": scaled(shaped)}
    width = {k: float(np.sum(v[1])) for k, v in pulses.items()}
    variants = {"cpmg_hard": ("hard", False), "xy8_hard": ("hard", True),
                "xy8_corpse_in_bb1": ("corpse_in_bb1", True), "xy8_shaped": ("shaped", True)}
    centers = {n: (np.arange(n) + 0.5) * H for n in (8, 16, 32, 64, 128, 256, 512)}
    jobs, taper = [], [(64, k, width["shaped"]) for k in (0.95, 0.9, 0.8)]
    for name, (kind, cycle) in variants.items():
        for n in centers:
            phases = np.tile(XY8, n // 8) if cycle else np.zeros(n)
            jobs.append((name, n, pulses[kind], phases, centers[n], n == 64, ERRORS))
            if kind == "hard":
                jobs.append((name + "_no_pulse_error", n, pulses[kind], phases, centers[n], False,
                             (0.0, 0.0)))
        if cycle:
            for error in (0.0, 0.1, 0.15, 0.2):
                jobs.append((name + "_error_scan", 256, pulses[kind], np.tile(XY8, 32), centers[256],
                             False, (error, HYPERFINE)))
    jobs.sort(key=lambda j: -j[1])
    positions = parallel(tapered_centers, taper)
    for (n, keep, _), where in zip(taper, positions):
        jobs.append((f"tapered_shaped_keep{keep:g}", n, pulses["shaped"], np.tile(XY8, n // 8),
                     where, True, ERRORS))
    rows = {}
    for name, row in parallel(_evaluate, jobs):
        rows.setdefault(name, []).append(row)
    for name in rows:
        rows[name].sort(key=lambda r: (r["pulses"], r["rabi_error"]))
    checks = {}
    for name, (kind, cycle) in variants.items():
        phases = np.tile(XY8, 8) if cycle else np.zeros(64)
        u, dt = train(pulses[kind], phases, centers[64], 64 * H, 8)
        values = np.concatenate(parallel(monte_carlo, [(u, dt, c, 16) for c in range(40)]))
        g = response(u, dt)
        predicted = abs(np.mean(np.exp(-decoherence(g, dt)) * spectrum(g, dt, np.array([OMEGA]))[0]))
        checks[name] = {"predicted": predicted / (2 / np.pi * 64 * H), "simulated": float(np.mean(values)),
                        "standard_error": float(np.std(values, ddof=1) / np.sqrt(len(values)))}
    best = {name: min(r, key=lambda x: x["eta_nT_per_rtHz"]) for name, r in rows.items()
            if not name.endswith("scan")}
    settings = {"signal_MHz": 0.5, "spacing_us": H * 1e6, "rabi_MHz": 25, "contrast": CONTRAST,
                "overhead_us": OVERHEAD * 1e6, "T2_markov_us": T2_MARKOV * 1e6, "seed": SEED,
                "pulse_width_ns": {k: v * 1e9 for k, v in width.items()}}
    return {"settings": settings, "trains": rows, "best": best, "monte_carlo_64_pulses": checks,
            "selectivity": selectivity()}, {f"taper_{t[1]:g}": p for t, p in zip(taper, positions)}


if __name__ == "__main__":
    from common import load_pulse

    res, _ = run(load_pulse("gates", "gate_X_exact_7pi_N64"))
    for name, rows in res["trains"].items():
        for r in rows:
            print(name, " ".join(f"{k}={v:.4g}" for k, v in r.items()))
