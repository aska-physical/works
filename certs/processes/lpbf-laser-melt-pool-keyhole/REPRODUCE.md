# Reproducing the results

The full check runs on x86-64 Linux with AVX2 and AVX-512F enabled, a current GCC toolchain with the address and undefined behaviour sanitisers, Make and Python 3.10 or later. There are no third-party Python dependencies. The native program checks for both instruction sets before calling the kernels. The oracle can run on its own.

```sh
OMP_NUM_THREADS=1 make check
```

The check compares the five certificates and `SHA256SUMS` byte for byte with freshly calculated values. It runs the oracle in isolation, with optimisation and with warnings treated as errors. For a read-only check of the certificate set alone, use the following commands from the repository root.

```sh
python3 -I -B oracle.py
python3 -I -O -B oracle.py
python3 -I -B -W error oracle.py
```

Use `make regenerate` to replace the records intentionally. Rational values are reduced strings with a slash between numerator and denominator, or integers written as strings when the denominator is one. Each certificate has a digest in the manifest. [The batch certificate](certificates/batch.json) also records the digest of the full binary table, built locally from scratch.

## Batch format

The first eight bytes are the ASCII characters `LPBFv001`. An unsigned 32-bit row count follows, from 1 to 1,048,576. Next come the thirteen [input columns](PROOFS.md), then the expected output column. Each is a contiguous array of that many unsigned 32-bit words. All words use little-endian byte order. Padding, trailing bytes and out-of-domain values are rejected. To check a table after building, run `build/verify path-to-table`.

| Mask value | Meaning when set |
| ---: | --- |
| 1 | Keyhole threshold exceeded |
| 2 | Insufficient overlap |
| 4 | Balling threshold exceeded |
| 8 | None of the three defect bits set |
| 16 | Depth exceeds half the width |
| 32 | Estimated cooling rate exceeds one million K/s |

The oracle generates 439 directed cases, then derives the remaining inputs from consecutive counter digests. It computes expected masks with unbounded integers and bounds on π. Every directed row and a regular sample of the rest also pass through a rational calculation in SI units. All 32 valid masks occur. The native code reads only input columns inside the kernels. There is no common implementation, generated code or table of thermal thresholds shared with the oracle.

## Failure tests

Both builds compare full words, protect both ends of the output and repeat the comparison for suffix lengths 0 through 63 and the 16 lengths immediately below the full count. Each input column ends at a separate allocation boundary. The suffix tests vary alignment and cover every remainder for eight and sixteen lanes.

The [negative tests](tests/reject.py) exercise 98 invalid oracle inputs, 65 malformed tables and three validly encoded false answers. The [mutation list](tests/mutate.py) changes 18 Python expressions, ten certificate claims, the manifest and 24 native expressions. Each altered certificate gets a matching digest. A native fault must compile and produce a measured bit discrepancy in both the optimised and sanitised runs. The campaign includes changes of either sign by one unit in the thermal denominator, swapped lanes, lost tails and a signed overlap comparison. The score applies to this finite list.

## Timing

`OMP_NUM_THREADS=1 make benchmark` repeats the timed portion after rebuilding and checking the table. The three methods visit every row in 512-row blocks. Each block stays in cache for 65 passes. Calls contribute a sampled result to a volatile accumulator. All final outputs are checked after each trial. Timing covers the kernels and loop overhead, excluding allocation, file access, oracle generation and verification.

The benchmark rotates the order over seven single-threaded trials and uses process CPU time. Automatic vectorisation is disabled for all three methods. The two vector implementations use explicit intrinsics. The reported speedup is the scalar median divided by the respective vector median. These figures measure repeated computation on resident blocks. Streaming a table from storage involves other costs.

A release run on x86-64, in CPU nanoseconds per row, gave the following results. Trial order runs from left to right within each row. The medians will vary with the host.

| Method | 1 | 2 | 3 | 4 | 5 | 6 | 7 | Median | Speedup |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Scalar | 5.013 | 5.039 | 4.962 | 4.915 | 4.966 | 4.948 | 4.925 | 4.962 | 1.00× |
| AVX2 | 1.186 | 1.198 | 1.168 | 1.143 | 1.167 | 1.117 | 1.200 | 1.168 | 4.25× |
| AVX-512F | 0.801 | 0.809 | 0.806 | 0.825 | 0.783 | 0.803 | 0.801 | 0.803 | 6.18× |
