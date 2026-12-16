# When a physical sign changes in storage

Eliminate one bus and a positive grid Jacobian can become indefinite in storage. Change one network parameter and the full matrix loses the sign while the reduction keeps it. Both effects occur in the same three-bus family in binary16, binary32 and binary64. Exact elimination actually improves or preserves the spectral condition number.

The distinction is consequential for other physical calculations. A critically damped mode has a double pole and still decays. A covariance can pass Cholesky after the smallest admissible shift and still give more than twice the correct squared distance.

* [Voltage fold and sharp scalar margins](GRIDS.md) derives the physical branch, two exact storage thresholds and a fixed-path solver threshold.
* [Damped swing modes](SWING.md) separates the Jordan splitting from the Euler, RK4 and implicit midpoint stability tests.
* [Rotated covariances](COVARIANCE.md) derives the first storage failure, the minimum representable shift and rational bounds on the cost of repair.

## Results

All signs below compare against rational input data. The variables are normalised. Precision $p$ includes the leading bit and $u=2^{-p}$. A matrix is accepted only for strict positivity.

### Grid

Each entry is **false alarms / false acceptances** in 300 cases per row. A singular fold is counted with the low branch for the strict positivity test. Each row has 120 positive, 60 singular and 120 indefinite physical inputs. Storage refers to the exact sign of the dyadics delivered to the solver. For the assembled path those entries already include a solve and product.

| Format | Path | Storage | Cholesky | Smallest eigenvalue |
|---|---|---:|---:|---:|
| FP16 | Full | 31 / 37 | 31 / 37 | 31 / 37 |
| | Reduced | 27 / 54 | 27 / 54 | 27 / 54 |
| | Assembled | 29 / 47 | 29 / 47 | 29 / 47 |
| FP32 | Full | 30 / 46 | 39 / 42 | 35 / 52 |
| | Reduced | 30 / 57 | 42 / 32 | 43 / 32 |
| | Assembled | 31 / 57 | 39 / 42 | 31 / 56 |
| FP64 | Full | 29 / 57 | 35 / 48 | 32 / 58 |
| | Reduced | 26 / 53 | 41 / 32 | 38 / 34 |
| | Assembled | 32 / 53 | 32 / 51 | 33 / 49 |

The library paths use lower POTRF and `eigvalsh(driver="evd")`, hence SSYEVD or DSYEVD. There is no native half LAPACK driver here. Half inputs are stored in binary16 and factored or diagonalised in binary32. The separate unblocked **native binary16** Cholesky loop produced 16 / 81, 37 / 36 and 36 / 42 in the three paths. The half assembly solves in single, rounds the solution to half, then uses half arrays for the product and subtraction. Internal matrix-product accumulation is implementation dependent.

The measured POTRF threshold moved away from the exact storage threshold on 0 / 0, 54 / 43 and 48 / 45 of 60 full / reduced networks in the three precisions. The largest absolute movements were respectively $(0,0)$, $(48u,24u)$ and $(56u,32u)$ in the input diagonal coordinate.

[incidence.json](incidence.json) lists the endpoint pairs of the IEEE 14, 30 and 57 bus multigraphs in MATPOWER `case14`, `case_ieee30` and `case57` branch order. These are 20, 41 and 80 edges with parallel circuits retained. The case headers credit the [University of Washington archive](https://labs.ece.uw.edu/pstca/). Only incidence is used. Bus 1 is slack. For each graph integer seeds 7001 through 7020 generate synthetic susceptances from 1 through 7. The final two vertices form the boundary. Probe $h-t=0,\pm2^{\lfloor\log_2 t\rfloor-p}/8,\pm g/4$. This is a lossless single-demand family on standard topologies. It does not reproduce benchmark loads, tap settings or measured collapse rates.

### Swing

The numbers count disagreements with strict decay of the exact method, **rounded map / native arithmetic**. Each candidate step matrix is classified as an exact rational matrix after readback. An unstable classification here concerns a numerical step.

| Format | Euler / 33 | RK4 / 33 | Midpoint / 256 |
|---|---:|---:|---:|
| FP16 | 0 / 0 | 6 / 7 | 0 / 0 |
| FP32 | 0 / 0 | 7 / 2 | 7 / 16 |
| FP64 | 0 / 0 | 6 / 4 | 2 / 16 |

### Covariance

For each precision, 20 independently seeded frames are reused in 3D and coupled 6D. Of 120 first-onset scans, **one** fell in $(2^p,2^{p+1}]$, 63 occurred later and 56 had no positive-variance loss. No scan recovered after losing the sign. Four probes per frame and dimension give 160 model comparisons per format.

| Format | Onset in window / later / absent | Stored non-PD | POTRF failures | EVD alarms | Native assembly non-PD | Positive shifts | Joint cut later than PD |
|---|---:|---:|---:|---:|---:|---:|---:|
| FP16 | 1 / 24 / 15 | 61 | 61 | 61 | 51 | 74 | 40 |
| FP32 | 0 / 22 / 18 | 29 | 41 | 50 | 41 | 45 | 30 |
| FP64 | 0 / 17 / 23 | 7 | 17 | 22 | 14 | 18 | 14 |

All 97 one-round losses gave a **negative** squared distance on the weak-axis probe. The native half loop rejected 63 raw probes. The minimum machine shift left zero Cholesky failures in 480 cases, including the additional half loop. All 480 retained factors were nonsingular. The four stress levels span very different regimes. At the two nominal axis ratios alone the storage losses were 48, 22 and 0 out of 80 per precision.

Maximum absolute relative errors in squared distance on the weak axis are rounded here. The first column includes cases where zero was already the minimum. The last column concerns the model represented by the stored frame and standard deviations, before arithmetic in the solve.

| Format | Minimum-shift policy | Positive shifts only | Retained factors |
|---|---:|---:|---:|
| FP16 | 6.9881 | 1.0000 | 0.026443 |
| FP32 | 16.9355 | 1.1323 | 1.610e−7 |
| FP64 | 3.7523 | 0.9475 | 1.989e−16 |

The improvement on this direction need not persist on another. For instance the largest all-direction upper bound on the factor distance ratio exceeds 94,000 in half precision. The shift is a feasibility repair. Neither method certifies a collision probability.

## Replay

From this folder the independent checks use only the Python standard library.

```sh
set -eo pipefail
sha256sum -c SHA256SUMS
python3 -I -B verify.py --check certificate.json
python3 -I -B -W error verify.py | cmp - certificate.json
```

The first invocation checks canonical bytes against a fresh summary and digest of the archived panel. The second also recomputes 180 grid thresholds, the critical step brackets, all 966 pairs of ideal and once-rounded stability decisions, 120 orbital onsets and 480 exact storage repair boundaries with [reference.py](reference.py). It derives the grid cuts from determinants, constructs IEEE events by integer ranks and traverses the orbital cells in reverse. The archive and experiment share the incidence list and seed definitions.

For the numerical run use `bash check.sh` with NumPy and SciPy. The recorded environment used Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1 with one CPU thread. This regenerates both JSON outputs and runs hostile controls and source mutations in four isolated interpreter modes. The full archive comparison is intentionally sensitive to differences in LAPACK, matrix multiplication or the processor. Hosted checks run the portable exact replay. No case files are fetched.

[panel.json](panel.json) is keyed by significand precision. Fractions are strings.

* `grid.cuts` contains bus count, seed, $t$, $T_M-t$, $T_S-t$. `ladder` contains bus count, seed, both POTRF cuts relative to $t$, then both relative to storage. `synthetic` records the two networks, normalised drifts and triples of storage, POTRF and EVD acceptance in low-full, low-reduced, high-full, high-reduced order.
* `swing` records exact brackets and bit strings in ideal, once-rounded and native order. Midpoint events are damping, inclusion bit and new stability bit as damping decreases.
* `pos` and `state` contain onset rows with seed, first condition number or `None`, inclusion, losses and recoveries. Probe rows contain seed, radial variance, stored positivity, POTRF success, raw squared distance, pure and joint cuts as infimum and inclusion pairs, least joint machine shift and the two bias triples. Each triple gives the exact radial ratio, lower bound and upper bound.
