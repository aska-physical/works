# Exact geometrical optics certificates

This repository checks Snell refraction, Fermat's least-time crossing, polarization, ray transfer and mirror aberration. Python verifies rational witnesses and polynomial identities. An independent C11 program checks batched integer calculations against direct ray tracing.

## Run the checks

```sh
make check
```

Use Linux, Python 3.10 or newer, Make, `sha256sum` and a C11 compiler with address and undefined-behavior sanitizers. The timing and rounding checks use a monotonic clock and IEEE binary32. The SIMD builds on x86-64 require function target attributes and CPU feature builtins. No downloads or third-party Python packages are needed.

`make check` sets `OMP_NUM_THREADS=1`. It checks the SHA-256 manifest, regenerates all data in memory, runs the Python programs under `-I -B`, `-I -O -B` and `-I -B -W error`, runs the sanitized executable, then verifies and times the optimized kernels. `make python`, `make sanitize` and `make bench` run individual stages. `make clean` removes the binaries.

## Exact checks

[Proofs and sign conventions](PROOFS.md) give the derivations, global inequalities and domain restrictions. The seven [datasets](data/) contain 1,481 distinct rows.

| File | Rows | Conditions checked |
| --- | ---: | --- |
| `fermat.jsonl` | 145 | Pythagorean legs, signed and squared stationarity, optical path, positive curvature |
| `snell.jsonl` | 360 | Unit incidence, transmitted sine and cosine squared, 68 total internal reflections, 3 critical crossings from higher index |
| `brewster.jsonl` | 132 | Perpendicular outgoing directions, zero p reflection and nonzero s reflection at unequal indices |
| `trains.jsonl` | 264 | 24 trains at each length from 2 through 12, determinant, two output rays, weighted wedge and projected spans |
| `lenses.jsonl` | 180 | Thin-lens imaging, signed magnification and a separate thick-lens power calculation in air |
| `cavities.jsonl` | 256 | Round-trip trace, both boundaries, 104 unstable cases with exact growth checks |
| `mirrors.jsonl` | 144 | Spherical intercept and longitudinal error, parabolic focus by vector reflection |

Rational values are reduced strings such as `"3/5"` and `"2"`. Flags are integers. Matrices are row-major `[A,B,C,D]`. A ray is `[height,angle]`. A train lists `["P",distance]`, `["L",focal_length]`, `["K",radius]` or `["R",next_index,radius]` in encounter order.

- [generate.py](generate.py) constructs the data and manifest. Run `python3 -I -B generate.py` to rewrite them or add `--check` to compare bytes.
- [verify.py](verify.py) parses the files independently with `int` and `Fraction`. It traces basis rays in reduced coordinates and checks each prefix. It corrupts every reported output component in every row and tests invalid inputs, for 8,991 rejected cases per mode.
- [identities.py](identities.py) expands 18 denominator-cleared identities over integer coefficients and checks that 18 altered formulas leave nonzero residuals.

A near-critical witness uses $n_1/n_2=4456/4449$ and $\sin\theta_1=5720/5729$. The exact transmitted cosine squared is $50976641/649654507399041>0$. Rounding the divisions, squares and product separately in binary32 gives $\sin^2\theta_t=1+2^{-23}$. The native check reproduces the resulting `sqrtf` NaN.

## Native verification and timing

[native/check.c](native/check.c) builds its own deterministic corpus of 2,816 mixed trains, 256 cavities and 3,072 ray cases. It traces physical basis rays with reduced integer fractions. The [kernels](native/engine.c) cascade scaled matrices in $(y,n\theta)$, convert back to $(y,\theta)$ and evaluate the determinant, wedge and trace. The ray kernels test Snell, the critical threshold, Brewster orthogonality, Fresnel numerators and the parabolic focus.

Runtime CPU detection enables scalar, AVX2 and AVX-512F paths as available. The [vector kernels](native/kernels.inc) widen signed 32-bit factors to 64-bit products in four or eight lanes. The bounds in `check.c` apply to this closed corpus. Each implementation must match all 58,368 reference words bit for bit and detect 1,245 faults, including input changes, 64 bit positions in each output field and two boundary transitions.

`make bench` reports median nanoseconds per row over seven samples of 1,024 full passes and speedup over scalar. The timed loops exclude data construction, verification and fault injection. The output is checked again after timing. Results depend on the host.

The determinant is $n_{\rm in}/n_{\rm out}$ in angle coordinates and 1 in reduced coordinates. The compression bound concerns occupied phase space. The cavity flag includes marginal endpoints where linear drift is possible. A spherical intercept follows the ray after one reflection. These qualifications matter when applying the certificates to a physical system.

[Apache License 2.0](LICENSE)
