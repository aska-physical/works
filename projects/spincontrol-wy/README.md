# SpinControl-WY

SpinControl-WY designs pulses for single-qubit gates and magnetic resonance. It also simulates pulse trains for magnetic sensing with a nitrogen-vacancy (NV) centre in diamond.

The program splits a pulse into intervals of constant field. It solves for the spin at the end of each interval, then works backward to find how each field changes the final result. This gives the optimiser a gradient. A constant interval has no integration step size limit for stability. A changing field still needs to be sampled.

For a damped spin of fixed length, two complex numbers encode the spin direction. In a basis aligned with the field, the field scales and rotates one component and leaves the other fixed. This rank-one update becomes an SL(2, C) matrix after rescaling to determinant one. The tree scan multiplies ordinary 2 by 2 matrices. Relaxation that changes the spin length uses a 4 by 4 Bloch map.

## What the tests verify

The tests use fractions to check the fixed-length spin formula in 560 cases. They check the spin after one interval, the rule for joining two intervals with the same field, and the derivative at zero duration against the Landau-Lifshitz-Gilbert equation. Floating-point tests compare propagation, gradients and saved results with independent calculations.

## Simulation results

- At 25 MHz peak drive, the 140 ns X and 160 ns direct Hadamard gates had worst entanglement infidelities of 5.53276e-5 and 2.43753e-5. A 20 ns square X pulse scored 0.0346995. The 201 by 201 grid spans ±10% drive amplitude and frequency offsets of ±10% of the peak drive frequency. [Gate results](results/gates.json)

- At 20 µT peak field, the 2 ms, 32-slice MRI excitation pulse had worst fidelity 0.987920, with 0.978252 on a separate grid with relaxation. The square pulse scored 0.888022 and 0.887434 on those grids. The field scale ranged from 0.8 to 1.2 and the frequency offset from −500 to +500 Hz. [MRI results](results/mri.json)

- At 0.5 MHz, the best sampled XY8 trains reached 37.7465 nT/√Hz with shaped pulses and 37.8302 nT/√Hz with square pulses, both at 256 pulses. At 64 pulses, a shifted train with shaped pulses gave 21.3482 dB of near-band rejection and 55.3941 nT/√Hz. Square-pulse XY8 gave 17.5176 dB and 46.5783 nT/√Hz. Lower sensitivity figures are better. [NV results](results/sensing.json)

For 147 spins and 256 slices, one loss and gradient evaluation took 0.549 ms in C and 51.5 ms in the array implementation on one CPU thread, a 93.8× speedup. At one step per slice, the approximate RK4 and Cayley C paths took 0.398 and 0.376 ms. The timing table estimates their cost at matched error from the measured substep counts. [Timing results](results/timing.json)

## Build and run

Run these commands from the `spincontrol-wy` directory with Python 3.10 or newer. On Linux, the optional C99 kernel builds on first use with a system C compiler. The array implementation works without a compiler. The timing benchmark requires the C kernel.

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
python3 -I -B benchmarks/timing.py
```

`--check` compares six regenerated files byte for byte with the saved files. The optimiser can take different paths across machines and library versions. Running `benchmarks/run_all.py` without arguments rewrites all seven result files. The timing script above prints its results.

## Scope

- Exact refers to the constant-field formula. The implementation rounds in floating point. Strong damping can make the determinant-one matrix overflow or erase a small component near the direction opposite the field.

- The gate and MRI numbers cover sampled fields and the listed baselines. Accuracy between samples and global optimality remain open. In the 100 µs relaxation test, the 140 ns X gate's worst error over the nine sampled points was 0.00110408.

- The MRI and NV results come from simulations. The MRI energy measure integrates squared field strength over time. Tissue heating and scanner safety require separate validation.

- The NV noise estimate agreed with Monte Carlo within 1.94 standard errors for the three tested XY8 trains. For the 64-pulse CPMG train, it predicted 0.0175132 of ideal response and Monte Carlo gave 0.050619.
