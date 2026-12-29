# Reproducing the checks

Use a little-endian x86-64 machine with AVX2 and AVX-512F enabled, a C11 compiler supporting the target attributes and intrinsics in the source, address and undefined behaviour sanitisers, Make and Python 3.11 or later. The reference uses the standard library. A missing instruction set stops verification. Both vector paths must run.

From the repository root run

```sh
OMP_NUM_THREADS=1 make check
```

This rebuilds the batch, compares all published bytes, runs the optimised and sanitised binaries, reproduces the rounding error, tests corrupt inputs and altered implementations, then measures the kernels. No network connection is needed. The shorter `make test` checks agreement without the mutation and timing runs. Use `make bench` for timings alone after rebuilding and verifying the input. Use `make clean` to remove the generated files.

## Exact reference

`oracle.py` computes the mathematical results with integers and rational numbers. It neither invokes native code nor reads its source. The native kernels independently clear denominators. The only data they receive are the input columns. The reader keeps the reference answers separate for comparison.

```sh
python3 -I -B oracle.py
python3 -I -O -B oracle.py
python3 -I -B -W error oracle.py
```

Each invocation reconstructs all six certificates and the SHA-256 manifest in memory and compares them with the files on disk. JSON numbers are integers and rational values are reduced strings. The batch certificate includes the digest of the complete binary table. The build also compares the table itself byte for byte between modes. `make regenerate` deliberately replaces the six JSON files and `SHA256SUMS`. A normal check never rewrites the published results.

## Batch format

`build/verify build/batch.bin` reads eight ASCII bytes `CHVOR001`, a little-endian unsigned 32-bit count from 1 to 1,048,576 and twenty columns of that many little-endian 32-bit words each. All inputs are positive integers. The final column holds the expected masks in 0 to 2047. The reader checks every bound and rejects trailing data. A malformed file returns 2, a wrong result returns 1 and an unavailable instruction set returns 3.

| Columns in file order | Upper bound | Meaning |
|---|---:|---|
| Vc, Ac, Vr, Ar | 450 | Casting and riser volume and cooling area |
| eta, beta | 10,000 | Available feed and shrinkage in ten-thousandths |
| V1, A1, Vn, An | 450 | Distal section and neck volume and cooling area |
| D, H | 100 | Cylinder diameter and height |
| side | 4 | Wall loss in quarters |
| ends | 2 | Number of fully cooling ends |
| B, time | 10,000 | Mould constant and time threshold |
| L, W, t | 20 | Rectangular box dimensions |

Each row combines a feeding path, a cylinder and a box. The geometry examples are independent of the four volume and area pairs. They exercise the shape comparisons without implying that every row describes a real component.

| Bit | True when |
|---:|---|
| 0 | The riser meets the 6/5 modulus margin |
| 1 | The volume ratio is on the positive branch and the freezing ratio meets the Caine curve |
| 2 | The available liquid covers contraction in casting and riser |
| 3 | The distal modulus is below the casting modulus |
| 4 | The casting modulus is below the neck modulus |
| 5 | The neck modulus is below the riser modulus |
| 6 | The cylinder has its optimum aspect ratio |
| 7 | The cylinder is taller than its optimum at that diameter |
| 8 | The casting takes at least the specified time to freeze |
| 9 | The box freezes before an equal-volume cube |
| 10 | The box modulus reaches at least nine tenths of the thin plate limit |

Bits 0 to 5 all set means that the three feeding tests and the three path comparisons hold. Bits 6 and 7 exclude each other. Bit 10 implies bit 9 as a cube reaches only a third of the plate limit. If either bit 0 or bit 1 holds, the riser modulus exceeds the casting modulus, so at least one of bits 4 and 5 must hold. There are therefore at most 13 patterns on bits 0, 1, 4 and 5. The three independent bits 2, 3 and 8, the three cylinder outcomes and the three box outcomes give at most 13 × 8 × 3 × 3 = 936 masks. The reference checks that all occur.

The first rows include ties, extrema, the rounding case, the Caine pole and both sides of it. A small Cartesian product exercises the decision patterns. The remaining rows draw their columns deterministically from a hashed counter, with complete grids of 80,000 cylinder inputs and 8,000 boxes embedded in that sequence. In addition to the 262,143 rows, the harness checks every suffix length from 0 to 96. Each column has its own allocation, so the end of a suffix is also the end of the allocation. Each call starts with an impossible output pattern to expose skipped stores.

## Lane bounds

Put p = Vr × Ac, q = Vc × Ar and y = 20Vr − Vc. Bit 1 checks y > 0 and (p − q)y ≥ 2Vc q. This follows by clearing the [positive denominators](PROOFS.md). Both p and q are at most 202,500, and the absolute value of y is below 9,000. The left product is bounded by 1,822,500,000 and the right by 182,250,000. The volume balance reaches at most 9,000,000. The quadratic time products reach 10,000 × 450² = 2,025,000,000. In the box comparison the two sides are bounded by 27 × 8,000² and 1,200³, both 1,728,000,000. The remaining products are smaller. All intermediate integers fit signed 32-bit lanes.

## Fault tests

- The reference suite rejects 159 malformed inputs. It injects 28 source mutations, 12 individually rehashed certificate changes and one manifest change. A source mutation must violate a checked identity, change the reconstructed bytes or disagree with an expected mask.
- Both native builds reject 87 malformed tables and eleven false answers. Each build compiles 44 mutations separately, covering every bit on all three paths as well as arithmetic and tail handling. Only a numerical mismatch counts as a kill. Build failures, crashes and sanitiser diagnostics fail the suite.
- The mutation counts apply to these named changes. The tests do not exhaust all possible program faults.

## CPU time

The benchmark times one thread with the C process clock. Each trial warms up each path, rotates the execution order and verifies the result outside the timed interval. Each path processes the full table 33 times per trial. A separate measurement repeats a 384-row block 21,846 times, moving the block between trials. The compiler builds the kernels separately from the harness with automatic vectorisation disabled so the scalar baseline stays scalar. Input decoding, allocation, reference generation and printing are outside the interval.

Seven trials on one machine gave these medians in nanoseconds per row. Speedups divide the scalar median by the corresponding vector median.

| Working set | Scalar | AVX2 | AVX-512F | AVX2 speedup | AVX-512F speedup |
|---|---:|---:|---:|---:|---:|
| 262,143 rows | 14.2817 | 3.8908 | 3.4962 | 3.67× | 4.08× |
| 384 rows | 13.8363 | 3.1102 | 1.7617 | 4.45× | 7.85× |

Memory traffic, clock frequency and other activity affect these measurements. The checks require exact answers on every run.
