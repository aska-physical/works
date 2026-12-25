# SpinControl-WY

SpinControl-WY designs magnetic field pulses for single-qubit gates and magnetic resonance. It also simulates pulse trains for magnetic sensing with a nitrogen-vacancy (NV) centre in diamond.

The program represents a pulse as a series of constant fields. It computes the spin change for each field directly, then works backward through those changes to adjust the pulse. A constant slice has no stability-driven step-size limit from numerical integration. A field that changes within a slice still needs finer sampling.

## What the tests verify

The exact-arithmetic tests check the Landau-Lifshitz-Gilbert equation for a damped spin in 560 rational cases. They verify the formula for one slice, the rule for joining slices with the same field, and the equation recovered at zero duration. The separate floating-point tests check propagation, derivatives and stored results against independent calculations.

For a damped spin of fixed length, each slice changes one component of a two-entry complex vector and leaves the other alone. After an overall rescaling, this is an SL(2, C) matrix with determinant one. The tree scan composes ordinary 2 by 2 matrices. To describe magnetic resonance relaxation that changes the length of the spin vector, the code uses a separate 4 by 4 Bloch map.

## Simulation results

| Test | Result |
| --- | --- |
| [Single-qubit gates](results/gates.json) | On a 201 by 201 grid spanning ±10% drive amplitude and ±10% of peak drive frequency in detuning, the worst entanglement infidelity was 5.53276e-5 for a 140 ns X gate and 2.43753e-5 for a 160 ns direct Hadamard gate at 25 MHz peak drive. A 20 ns square X pulse scored 0.0346995. |
| [MRI excitation](results/mri.json) | With a 20 µT peak field, the 2 ms, 32-slice pulse had worst fidelity 0.987920 over the test grid and 0.978252 over the separate relaxation grid. The square pulse scored 0.888022 and 0.887434 on those grids. The field scale ranged from 0.8 to 1.2 and the frequency offset from −500 to +500 Hz. |
| [NV magnetometry](results/sensing.json) | At 0.5 MHz, the best sampled XY8 trains with shaped and square pulses reached 37.7465 and 37.8302 nT/√Hz, both at 256 pulses. At 64 pulses, one shifted train raised near-band rejection from 17.5176 dB for square-pulse XY8 to 21.3482 dB and raised the sensitivity figure from 46.5783 to 55.3941 nT/√Hz. A lower sensitivity figure is better. |

In the [CPU timing run](results/timing.json), one loss and gradient evaluation for 147 spins and 256 slices took 0.547 ms in C and 47.6 ms for the same calculation in the array implementation, about 87.0 times faster. At one step per slice the approximate RK4 and Cayley kernels took 0.397 and 0.379 ms. The benchmark records the extra steps they need to reach the same error thresholds for the tested pulses.

## Build and run

Use Python 3.10 or newer. On Linux, the optional C99 kernel builds on first use with a system C compiler. The package can also run through its array code. The timing benchmark requires the C kernel, and the full benchmark runner uses a process pool on Linux.

```sh
export CUDA_VISIBLE_DEVICES=""
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -m venv ../spincontrol-wy-env
. ../spincontrol-wy-env/bin/activate
python3 -m pip install .
sha256sum -c SHA256SUMS
python3 -I -B tests/verify_all.py
python3 -I -O -B tests/verify_all.py
python3 -I -B -W error tests/verify_all.py
```

```sh
python3 -I -B benchmarks/run_all.py --check
python3 -I -B benchmarks/run_all.py timing
```

`--check` compares regenerated data byte for byte with the saved files. The optimiser can take different paths across machines and library versions. Running without arguments regenerates every result file in place, including the machine-dependent timings.

## Scope

- Exact means the formula solves the constant-field equation. The implementation rounds in floating point. Strong damping can make the determinant-one matrix overflow or erase a small component near the direction opposite the field.

- The gate and MRI numbers cover sampled fields and the listed baselines. Accuracy between samples and global optimality remain open. In the gate benchmark, relaxation at 100 µs increased the sampled X-gate error to 0.00110408.

- The MRI and NV experiments are simulations. RF energy is a pulse cost, while tissue heating and scanner safety need separate checks. The NV noise estimate agreed with Monte Carlo for the three tested XY8 trains within 1.94 standard errors. For the 64-pulse CPMG sequence it predicted 0.0175132 of ideal response, compared with 0.050619 in Monte Carlo.
