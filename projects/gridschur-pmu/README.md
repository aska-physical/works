# GridSchur-PMU

GridSchur-PMU helps power engineers screen line outages and decide where to place phasor measurement units (PMUs). It also tests whether those sensors detect simulated false readings when ordinary noise is shared across buses.

The outage screen solves the grid once, then updates the flows by solving a small system for each set of one, two or three removed lines. A set can split the grid into separate islands. For sets that split the grid or overload a line, the cascade simulation balances supply and demand within each island and repeats the calculation as additional lines trip.

The sensor planner picks one site at a time by reducing uncertainty about the signals of interest after accounting for shared noise. This is a greedy search using a $D_s$-optimal design criterion. The detector uses the same noise model when scoring deviations in the readings.

## Results

The flow comparison uses independent sparse solves in the same DC power-flow model. Error is the maximum absolute flow difference for outages that leave the grid connected, in per unit on a 100 MVA base. Graph search checks the separate islanding flag for every triple, including triples outside the flow sample.

| Grid | Outage sets checked | Max flow error (per unit) | Triples audited | Islanding mismatches |
| --- | ---: | ---: | ---: | ---: |
| IEEE 14 | 1,350 | 1.15e-14 | 1,140 | 0 |
| IEEE 30 | 5,861 | 1.82e-14 | 10,660 | 0 |
| IEEE 57 | 8,240 | 1.69e-14 | 82,160 | 0 |
| IEEE 118 | 22,391 | 6.79e-14 | 1,055,240 | 0 |
| Synthetic 500 | 10,750 | 7.57e-14 | 70,031,500 | 0 |

The rational tests cover 2,656 outages on small graphs. They check that the update and a full rebuild give identical flows when the grid stays connected, and that the determinant identifies splits. The IEEE 14 test checks all 210 single and double outages against rational arithmetic.

The 500-bus timing run screened all 70,031,500 triples in 3.51 seconds with up to eight CPU threads. The one-thread screen took 13.18 seconds and ran 94.5 times as fast as refactoring every outage with the compiled solver. A separate run simulated cascades for the 24,004,513 flagged triples in 124.18 seconds after screening.

The table compares the sum of a score based on eight grid modes with the sum of initial line loadings. Recall here is the share of the ranked top 1% that reaches the true severity cutoff by worst surviving line loading. IEEE 118 uses every pair and triple. The 500-bus grid uses every pair and one million sampled triples.

| Grid | N-2 recall, mode score / base loading | N-3 recall, mode score / base loading |
| --- | ---: | ---: |
| IEEE 118 | 67.10% / 10.32% | 34.49% / 16.23% |
| Synthetic 500 | 4.92% / 8.72% | 6.35% / 7.89% |

The sensor benchmark compares sites chosen with the shared noise model and sites chosen assuming independent noise. Both sets are evaluated with the same shared noise model. The table uses a weight of 0.9 on the correlated noise component. Detection rates are calculated for simulated false-data injection at a 1% false-alarm rate.

| Grid | PMUs | Information with shared / independent planning (nats) | Detection with shared / independent planning |
| --- | ---: | ---: | ---: |
| IEEE 14 | 5 | 2.816 / 2.816 | 78.43% / 78.43% |
| IEEE 30 | 8 | 4.798 / 3.786 | 89.60% / 76.04% |
| IEEE 57 | 10 | 5.600 / 5.320 | 84.80% / 84.17% |
| IEEE 118 | 16 | 8.389 / 8.096 | 85.73% / 84.58% |
| Synthetic 500 | 40 | 14.775 / 13.549 | 78.75% / 70.19% |

The benchmark report gives the timing baselines, demand-shed recall and sensor results at other noise levels. [Benchmark report](results/RESULTS.md)

## Build and run

From this directory on Linux, use Python 3.10 or later and a C99 compiler. OpenMP support enables parallel screens. The package builds the C kernels in a temporary directory on first use. Cascade simulation and the full triple audit require the C kernels.

```sh
export CUDA_VISIBLE_DEVICES=""
grid_env=$(mktemp -d)
python3 -m venv "$grid_env"
. "$grid_env/bin/activate"
sha256sum -c SHA256SUMS
python3 -I -B -m pip install .
for suite in tests/exact.py tests/verify_all.py; do
  python3 -I -B "$suite"
  python3 -I -O -B "$suite"
  python3 -I -B -W error "$suite"
done
```

Run the benchmark commands from the same directory. They update the JSON files in `results/`, so re-run measurements in a separate copy to preserve the release checksums. Run the timing commands by themselves. Pass a bus count of 14, 30, 57, 118 or 500 to `accuracy`, `throughput` and `pmu`.

```sh
python3 -I -B benchmarks/run_benchmarks.py accuracy 118
python3 -I -B benchmarks/run_benchmarks.py throughput 500
python3 -I -B benchmarks/run_benchmarks.py cascade3 500
python3 -I -B benchmarks/run_benchmarks.py recall 118 2
python3 -I -B benchmarks/run_benchmarks.py recall 500 3
python3 -I -B benchmarks/run_benchmarks.py pmu 30
python3 -I -B benchmarks/run_benchmarks.py report
```

## Scope

- The Schur update solves a linear DC approximation at one operating point. Full AC power flow, reactive power, frequency dynamics and relay timing are outside the model. The cascade trips lines above 1.2 times their ratings simultaneously and rebalances generation and demand proportionally within islands.

- The 500-bus case uses generated regions, connections and line ratings. The ratings were chosen to cover non-islanding single outages at the benchmark operating point. The timings and cascade outcomes apply to this test case.

- The placement search is greedy, with a global optimum checked only for the five-sensor IEEE 30 case. Detection rates apply to five modeled disturbance patterns and assumed Gaussian noise. The measurements come from test cases and simulated readings.

The code is under the Apache 2.0 license. The IEEE test data carry separate terms and attribution. [Data notice](NOTICE.md)
