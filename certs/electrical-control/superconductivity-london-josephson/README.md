# London screening, fluxoid quantization and Josephson interference

This repository checks 607 superconductivity certificates using rational and
integer arithmetic. The [derivations](PROOFS.md) give the general arguments
and identify the physical assumptions. Each JSONL row supplies an exact test
case with inputs and witnesses.

## Run the checks

```sh
make check
```

Use a Linux environment with Python 3.10 or later, Make, `sha256sum`, `diff`, `awk`,
and a C11 compiler with address and undefined-behavior sanitizers. The x86
build needs function target attributes and CPU feature detection. No Python
packages or network access are required. The build sets `OMP_NUM_THREADS=1`.

The command checks [SHA256SUMS](SHA256SUMS), regenerates all seven files in a
temporary directory and compares bytes. It runs the Python suite with
`-I -B`, `-I -O -B` and `-I -B -W error`, then checks native kernels, runs
sanitizers and prints median timings. Use `make regen` to replace the fixtures
and their hashes. Use `make bench` to repeat the timing run.

| Dataset | Rows | Checks |
| --- | ---: | --- |
| [Slab](data/slab.jsonl) | 76 | 2,174 interior stencils, 2,250 edge currents, two flux measures and the normal limit |
| [GL](data/gl.jsonl) | 55 | Field ordering, Type-I gap, equality and Type-II cases |
| [Lower field](data/lower.jsonl) | 36 | Vortex Gibbs balance given a line energy and flux quantum |
| [Junction](data/junction.jsonl) | 135 | DC current, washboard slope, static obstruction, signed AC frequency |
| [SQUID](data/squid.jsonl) | 147 | Phase addition, critical-current envelope, symmetric null and asymmetric residual |
| [Ring](data/ring.jsonl) | 144 | Fluxoid winding, nearest branches, degeneracy and Little–Parks periodicity |
| [Binary32](data/binary32.jsonl) | 14 | Exact rounding cells for each recorded operation |

Rationals are reduced strings such as `"3/5"` and `"2"`. Mesh sizes and
winding indices are integers. `generate.py` and `generate_limits.py` produce
the records. The standalone verifiers import no producer code. They check
the equations, domains, canonical encodings, uniqueness and branch coverage.
[Mutation tests](tests/mutations.py) inject 6,723 faults after parsing,
independently of the file hashes.

## Scope of the certificates

* For a fixed material and mesh, both slab flux ratios strictly decrease
  with thickness and tend to zero. The interior mean also tends to zero
  whenever $Nh/\lambda_L$ diverges. With fixed $N$, the trapezoid retains
  its boundary contribution $1/N$ even in the strong-screening limit.
* In single-component bulk GL theory, $H_{c2}^2/H_c^2=2\kappa^2$. A polynomial
  square completion checks the change of interface-energy sign at
  $\kappa^2=1/2$. The lower field requires a separate vortex energy input.
* Rational phase coordinates encode sine and cosine. The tilted energy keeps
  the unwrapped angle symbolic. Overcritical bias excludes every real static
  phase. A positive resistive shunt with negligible capacitance gives the
  running-state bound.
* Direct binary32 rounding preserves the sign at $I_b/I_c=1\pm10^{-5}$.
  At those same exact ratios, offset subtraction can erase or reverse the
  sign. Direct rounding loses the distinction at $1\pm10^{-8}$.

## Native verifier

The [C11 engine](native/README.md) checks bounded, denominator-cleared
`int64_t` batches. It compares scalar, AVX2 and AVX-512F results with an
independent integer reference on each supported path. Runtime dispatch uses
the widest available path for stream input. The [cross-check](tests/crosscheck.py)
replays representable slab triples, all GL and SQUID cases, and signed
boundary values. The full rational verifier also covers arbitrarily large
field denominators in the fixtures.

For example, the first slab has scaled fields $(5,4,5)$ and $h^2/\lambda_L^2=1/2$.
With $\kappa^2=1/2$ the residual and classification are both zero.

```sh
printf 'L 5 4 5 1 2 1 2\n' | build/verify --stream
```

License [Apache-2.0](LICENSE).
