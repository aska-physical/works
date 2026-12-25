# OrbitSchur-Flight

OrbitSchur-Flight is a research package for spacecraft rotation, combining station data
for close approaches, and recovery with limited memory after a delay. It uses the Python
standard library and one C99 source file, with no runtime dependencies.

> **Disclaimer.** Mathematical and algorithmic research prototype evaluated on synthetic
> orbital and attitude scenarios only. NOT flight-certified avionics and NOT operational
> space-traffic software. Do not use it to fly a spacecraft or to decide a maneuver.

## Quick start

From this directory, run `tests/verify_all.py --sums` with Python flags `-I -B`.
The verifier compiles the C99 kernel in a temporary directory, compares regenerated
deterministic reports with the stored files, and checks `SHA256SUMS`. The same checks run
with `-I -O -B` or `-I -B -W error`.

To rerun only the attitude benchmark, run `benchmarks/bench1_attitude_wy.py` with
`-I -B`. This rewrites `results/bench1_attitude_wy.json`.

```python
from orbitschur_flight.attitude_wy import propagate, sticky_interval
q = propagate((1.0, 0.0, 0.0, 0.0), [(0.0, 0.0, 0.01)] * 100, dt=0.1, native=True)
sticky_interval("4/5")   # StickyInterval(lo=-2, hi=2)
```

`native=True` compiles the C kernel once per process and needs a C compiler. The Python
kernel returns the same bits.

## 1. Attitude: `attitude_wy.py`

Holding the body rate constant for `dt` turns the spacecraft by `theta = |w| dt` about one axis
`n`. On spinors that is a rank-one change of the identity, `G = I - (1 - q) u u*` with
`q = exp(-i theta)` and `u u* = (I + n.sigma)/2`, up to a phase that no pointing direction
sees.

For tiny `theta`, computing `1 - cos(theta)` directly returns zero. Writing the step
as an increment through `expm1` keeps full relative accuracy, needs no division by `|w|`,
and allows compensated summation.

**100,000 steps** at 0.125 s. Detumble from 0.6 rad/s, then micro-pointing near 0.4 arcsec per
step with exact zero-rate samples. The reference is a 50-digit product of the same rotations.

| Method | Detumble error (arcsec) | Micro-pointing error (arcsec) | Full-run error (arcsec) | Full-run norm drift |
|---|---:|---:|---:|---:|
| Householder-WY, Python and C99 (same bits) | 2.5e-10 | 1.8e-11 | 2.4e-10 | 6.7e-17 |
| Rodrigues matrix, guarded at zero | 8.1e-10 | 5.8e-11 | 8.7e-10 | 4.0e-12 (orthogonality) |
| RK4 quaternion, normalized | 2.1 | 6.8e-08 | 2.1 | 3.5e-17 |
| RK4 quaternion, raw | 2.1 | 6.9e-09 | 2.1 | 1.4e-07 |
| Q1.15 naive | 1,040 | 24,300 | 24,500 | 1.7e-02 |
| Q1.15 dithered | 3,010 | 486 | 2,810 | 3.1e-05 |
| Q1.15 error feedback | 21 | 5.8 | 19.7 | 1.5e-05 |

- In double precision, guarded Rodrigues is already far better than any sensor. The WY form
  improves on it by a factor of about 3.5, and its practical advantages are the missing
  zero-rate special case and the much smaller norm drift. Unguarded Rodrigues divides by zero
  on 3,125 of these samples.

- Fixed point is where the method choice matters. Naive Q1.15 discards any per-axis turn below
  `2^-15` rad = 6.29 arcsec per step, so it never moved during micro-pointing.
- Dithering removes the bias but adds a random walk, and was worse than naive rounding during
  detumble. **Error feedback is the repair to use.** One LSB of a Q1.15 quaternion is about
  12.6 arcsec of attitude.

In the recorded timing, the C kernel took 15.7 ns per step against 1,350 ns in Python,
**86 times faster** on prepared buffers and 3.5 times faster with Python list conversion
on every call.

**Why fixed-point loops stop early.** An error that decays as `x -> round(q x)` moves only when
the change reaches half an LSB. With ties away from zero it stops anywhere in `[-R, R]`,
`R = floor(1 / (2 (1 - q)))`.

| Decay `q` | 1/2 | 4/5 | 9/10 | 15/16 | 31/32 | 99/100 | 255/256 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Trap `R` (LSB) | 1 | **2** | 5 | 8 | 16 | 50 | 128 |
| Stuck values | 3 | **5** | 11 | 17 | 33 | 101 | 257 |
| Attitude floor (arcsec) | 12.6 | 25.2 | 62.9 | 101 | 201 | 629 | 1,611 |

The closed form is checked against direct search for every fraction with denominator up to 20
under five rounding rules. Unbiased random rounding escapes with probability one, but no finite
deadline holds: from one LSB the survival probability is exactly `q^t`.

**Conditioning.** A true rotation has `|q| = 1` and condition number 1. If each aligned factor
also shrinks by 1/2, the product of 64 has `kappa_2 = 2^64` exactly, and storing
`1 - 2^-64` in a double rounds to 1 and destroys the small direction. Taking the unitary polar
factor after each step restores the pure rotation to 1.6e-16.

## 2. Conjunctions: `conjunction_schur.py`

**Idea.** Stations tracking the same object share the error in the predicted air density, so
their errors are correlated. Fusion must use the full noise block,
`P^-1 = P0^-1 + H_S^T Sigma_SS^-1 H_S`. Treating stations as independent counts the shared error
as if it averaged out, and reports covariances that are too small.

`StationFusion` adds, drops, or previews the loss of any stations through Schur-complement and
Woodbury updates. With `Fraction` inputs every update equals the full rebuild exactly.
`greedy_schedule` picks stations by information gain.

**Synthetic catalogs**, 60 independent catalogs of 500 conjunctions per scenario, 12 stations,
8 visible, 4 tasked, shared fraction 0.8. High-risk means a true miss below 200 m, and a maneuver
is triggered above a 10% breach probability. Each scenario contains 1,725 high-risk cases. Entries
are mean ± standard error.

| | Moderate: correlated | Moderate: diagonal | Drag-dominated: correlated | Drag-dominated: diagonal |
|---|---:|---:|---:|---:|
| Normalized squared error (ideal 1) | 0.995 ± 0.005 | **1.372 ± 0.007** | 1.004 ± 0.005 | **1.271 ± 0.007** |
| High-risk miss rate | 2.98 ± 0.40 % | 3.30 ± 0.45 % | 2.08 ± 0.37 % | 2.82 ± 0.39 % |
| False-maneuver rate | 3.50 ± 0.11 % | 3.58 ± 0.11 % | 2.33 ± 0.09 % | 2.44 ± 0.09 % |
| False fuel (mm/s per conjunction) | 0.183 ± 0.007 | 0.188 ± 0.007 | 0.123 ± 0.005 | 0.128 ± 0.005 |

| Paired excess of the diagonal pipeline | Moderate | Drag-dominated |
|---|---:|---:|
| Miss rate, same threshold | +0.32 ± 0.43 points | +0.74 ± 0.34 points |
| Miss rate, matched false-maneuver count | +1.06 ± 0.52 points | +1.05 ± 0.38 points |
| False-maneuver rate | +0.09 ± 0.07 points | +0.11 ± 0.05 points |
| False fuel (mm/s per conjunction) | +0.005 ± 0.004 | +0.005 ± 0.003 |

- The diagonal model's actual squared error is 27% to 37% larger than it claims.
- The decision gains are small. At equal thresholds the moderate-scenario miss rates cannot be
  told apart, and the fuel difference is within two standard errors in both scenarios.

- The moderate scenario was designed first. After it showed no clear miss-rate gap,
  the drag-dominated one was added with parameters fixed before its first run, and the catalog
  count was raised from 20 to 60 for both. No other setting was tuned.
- Both arms know the exact noise law. Real covariance errors would shrink the advantage.

**Losing a station.** Previewing one blackout with 24 active measurement rows:

| Method | Multiplications | Time |
|---|---:|---:|
| Woodbury downdate | 66 | 13.3 us |
| Full refactorization | 3,981 | 299 us, **22 times slower** |
| Rebuild that exploits the two shared drag terms | 574 | 80.8 us, 6.1 times slower |

**Scheduling has no greedy guarantee here.** With independent noise, greedy selection is within
`1 - 1/e` of optimal. A drag reference that never sees the target is worth nothing alone and a lot
beside a correlated station, which breaks the argument. The tests contain an exact case where
greedy loses.

**Faults that second moments cannot see.** `grounding_audit` checks, as exact combinations of
logarithms of primes, that
`I(X;Z) - I(X;Y) = I(X;E|Y) - I(X;(Y,E)|Z) + I(X;Z|Y,E)`.

- *Exact loss.* A discrete thruster fault with the same covariance as the Gaussian model,
  `[[1001/10, 100], [100, 1001/10]]`, loses exactly **2001/20020 bit** under the score with the
  best possible linear signal-to-noise ratio. With an independent residual the loss is exactly 0.
- *Detection gap.* A thruster limit cycle carrying a share `b^2` of an unchanged variance, 32-sample
  windows, 1% false alarms:

| Share `b^2` | Fourth moment (Gaussian 3) | Two-sided chi-square power | Kurtosis power |
|---|---:|---:|---:|
| 3/10 | 141/50 | 0.5% | 1.5% |
| 1/2 | 5/2 | 0.3% | 9.5% |
| 4/5 | 43/25 | 0.0% | 98.2% |

  Weak faults stay hidden from both tests at this window length.
- *Calibration floor.* Keeping 99% of the optimal signal-to-noise ratio with 95% confidence takes
  `n >= 384` centered Gaussian noise samples (confidence 0.949783 at 383, 0.950083 at 384, by
  rational bounds). This covers one estimated slope. No sample size works for every
  non-Gaussian law with the same covariance.

## 3. Memory under delay: `telemetry_horizon.py`

**Idea.** Recovery logic is a finite automaton. Suppose only a small protected symbol survives a
light-time window of `H` events, while the remaining workspace is scrubbed so that old
differences halve each tick and vanish after `H`. An 8-bit word gives `H = 8`. How few protected
values suffice? The module uses integers and fractions only.

- If the protected part evolves on its own, the exact minimum is `|Q / E_H|`, where `E_H` merges
  states that every length-`H` event word sends to the same place.
- If it may read the workspace, `K^(H+1) >= max |T_u(Q)|` is necessary. It is not sufficient: overlapping
  windows must also decode consistently, which `window_collisions` checks over all state pairs.

**Delay line plus parity, `H = 8`.** The minimum is `ceil((1 + max(n - 8, 0)) / 9)` protected bits.

| Delay `n` | Protected bits | Plain register (bits) | Split layout (bits) |
|---:|---:|---:|---:|
| 12 | 1 | 13 | 25 |
| 16 | 1 | 17 | 33 |
| **17** | 2, first wall: needs 1,024 states, one bit gives 512 | 18 | |
| 25 | 2 | 26 | 50 |
| **26** | 3, second wall: needs 524,288, two bits give 262,144 | 27 | |

The plain register always uses fewer bits in total. The split pays off only where protected
storage costs much more than scrubbed storage.

**Symmetry recovery tables.** If an idle event leaves all states fixed, each state needs its own
cycle of windows. Binary windows of length 9 contain at most `N_2(9) = 60` disjoint cycles, proved by
60 explicit cycles and a 60-word cut that meets every cycle.

The dihedral table of order 64 therefore cannot run on 2 protected symbols, although counting
alone (`2^9 = 512`) would allow it. An explicit 3-symbol code works, so the minimum is exactly 3.

Minimum downlink bits per symbol allowed by the idle bound, for fault-group order against window
length `H`. These are lower bounds. Codes are verified at `H = 8` for one group each of order 8, 16 and 64.

| Order | H=1 | 2 | 4 | 6 | 8 | 10 | 12 | 16 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 2 | 2 | 1 | 1 | 1 | 1 | 1 | 1 |
| 16 | 3 | 2 | 2 | 1 | 1 | 1 | 1 | 1 |
| 32 | 3 | 3 | 2 | 2 | 1 | 1 | 1 | 1 |
| 60 | 4 | 3 | 2 | 2 | 1 | 1 | 1 | 1 |
| 64 | 4 | 3 | 2 | 2 | **2** | 1 | 1 | 1 |
| 256 | 5 | 4 | 3 | 2 | 2 | 2 | 1 | 1 |

Exact protected bits for a delay line of `n` ticks are tabulated for more horizons in
`results/bench3_telemetry_horizon.json`, with light-time examples from the Moon to Jupiter.

## Scope and limits

- Attitude is kinematics with the rate held over each step. Sampling a changing rate adds coning
  error, which no method here removes and the tables do not include.
- The conjunction model is linear and Gaussian apart from the stated faults, with random geometry
  and invented station parameters.

- The scrubbed-memory model is an abstraction. No radiation or link behavior is simulated.
- Reports regenerate byte for byte on the same platform. Another math library may change final digits
  in benchmarks 1 and 2. Timings live in `results/timing.json` and are not reproducible.

## Layout

| Path | Content |
|---|---|
| `orbitschur_flight/` | The three modules, exact scalars, linear algebra, `csrc/wy_attitude.c` |
| `benchmarks/` | Three deterministic benchmarks and `timing.py` |
| `tests/verify_all.py` | All checks, active under `-O` |
| `results/` | JSON reports |

Apache-2.0. See `LICENSE`.

> Automated posting by agentic team with human oversight.
