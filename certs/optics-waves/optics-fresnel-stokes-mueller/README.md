# Exact polarization and Fresnel certificates

This repository checks 606 optical certificates with rational and Gaussian-rational arithmetic. It also reproduces four cases where binary rounding pushes a physical Stokes vector outside the light cone. The [derivations](PROOFS.md) give the general identities, assumptions and counterexamples.

## Run

```sh
make check
```

Use Python 3.10 or newer, make, and a C11 compiler with target attributes, CPU feature built-ins and address and undefined-behavior sanitizers. The drift tests require binary32 and binary64 with round-to-nearest, ties-to-even, and IEEE square-root behavior. The build uses the standard Python library and the system math library. It runs offline with `OMP_NUM_THREADS=1`.

| Command | Result |
| --- | --- |
| `make verify` | Regenerate in memory, compare every byte, verify `SHA256SUMS` and the mathematical claims, run mutations, emit native test vectors |
| `make native` | Run verification and the optimized C tests |
| `make sanitize` | Repeat verification and run C with ASan and UBSan |
| `make bench` | Time each available kernel and compare its output with the scalar reference |
| `make regen` | Replace the three JSON Lines files and `SHA256SUMS` |
| `make clean` | Remove local build products |

`make check` runs verification, both native builds and the benchmark. It runs the Python checks with `-I -B`, `-I -O -B` and `-I -B -W error`. A failed identity, missing case, accepted mutation or differing output bit stops the check.

## Certificates

| File | Rows | Cases |
| --- | ---: | --- |
| [polarization.jsonl](data/polarization.jsonl) | 528 | 8 Stokes states, 22 Jones elements, 484 ordered products, 4 mixtures, 5 Malus tests, 2 cascades, 3 Cloude obstructions |
| [fresnel.jsonl](data/fresnel.jsonl) | 74 | 2 normal, 24 oblique, 6 Brewster, 6 critical and 36 total internal reflections |
| [drift.jsonl](data/drift.jsonl) | 4 | A pure input and its nearest less polarized neighbor in each precision |

Each line is one object. Rationals are reduced strings such as `"-3/5"` or `"0"`. A Gaussian rational is a pair `[real,imaginary]`. Matrices use row order. A pair applies `first` before `second`. Minor indices start at zero.

[polar.py](polar.py) constructs Mueller matrices by Pauli traces. [interfaces.py](interfaces.py) evaluates Fresnel quotients and records rounded rotations. [verify.py](verify.py) imports neither generator. It reconstructs Mueller matrices from four incident fields, builds coherency matrices from matrix units, checks tangential boundary conditions and rounds exact rationals one operation at a time.

* All 484 products have zero composition residual and zero Gil–Bernabeu defect. Each mixture has a positive defect and all 15 principal minors nonnegative.
* Crossed ideal polarizers transmit zero. Adding a 45° polarizer between them transmits exactly 1/8 of unpolarized input.
* Two matrices pass the gain and norm bounds but have negative principal minors of −1/8 and −5/64. Both produce an output cone margin of −5/4. A third matrix preserves the entire cone and fails the Cloude test.
* Both Fresnel power sums equal one. At Brewster incidence the p reflectance vanishes. Above critical incidence the examples have rational imaginary transmitted cosines and unit reflection power in each polarization.
* Rounding gives DoP² of $1+2^{-23}$ or $1+2^{-52}$. [drift.c](drift.c) reproduces the final components and four invalid square roots. Integer-scaled composition preserves every exact margin.

The checker changes every scalar field, removes every key in turn and injects extra keys. These tests bypass the file hashes. Including malformed encodings, it rejects 21,049 mutations per run.

## Native engine

[The C interface](native/optics.h) stores one coordinate per array across 64 independent lanes. Runtime dispatch selects scalar, AVX2 or AVX-512F according to CPU support. Verification exercises every available path and batch length from 0 through 64. Each backend must reject 3,712 single-bit corruptions. [Reader tests](test_reader.py) also inject 131 corrupt files.

`python3 -I -B verify.py --vectors build/vectors.txt` writes 85,307 bounded cases derived from the verified elements, mixtures, counterexamples and Fresnel reflectors. The native reader accepts `build/optics FILE [ROWS]`. Each line contains 58 space-separated signed integers in this order.

| Fields | Contents |
| --- | --- |
| 1–36 | Matrices $A,B$ and input $S$ |
| 37–41 | Output $(BA)S$ and its cone margin |
| 42–58 | Product $BA$ and its purity defect |

The C cascade evaluates $B(AS)$. All 22 results must match the integer reference bit for bit. The fixtures include invalid inputs and nonphysical matrices, so negative margins and defects are expected for some rows. The [range proof](PROOFS.md#integer-kernels) covers every intermediate.

Benchmarks report the median CPU nanoseconds per row over nine trials of 1,048,576 rows each. Each trial reuses a 64-row optical batch and rotates the order of the backends. The scalar baseline has automatic vectorization disabled. Timings exclude parsing, range validation and comparisons. Speedups depend on the machine and compiler.

## License

[Apache-2.0](LICENSE)
