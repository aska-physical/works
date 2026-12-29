# Reproducing the checks

Use a little-endian x86-64 system with AVX2 and AVX-512F enabled, a C11
compiler with the corresponding intrinsics and address and undefined
behaviour sanitisers, Python 3.10 or later, GNU Make, diff, cmp and
sha256sum. The build uses GCC by default. It requires no downloads or
third-party Python packages. From the repository root run

```sh
OMP_NUM_THREADS=1 make check
```

The native runner returns an error if either instruction set is absent.
On other processors the mathematical checks can be run separately with
`make exact`. The other targets are `make native` for the table and native
suite, `make bench` for a checked timing run, `make regenerate` to replace
the five certificates and their manifest, and `make clean` to remove
build products.

## Independent calculations

* [The constructor](../oracle.py) marches the pressure from both ends
  and rounds binary32 significands by integer division. Each certificate
  uses canonical reduced fractions written as strings. The manifest binds
  the exact bytes, including the final line feed.
* [The checker](../verify.py) imports no constructor code. It checks
  the prescribed inputs, the resultant forces, separately integrated
  powers, the elastic compatibility equation and rounding intervals.
* [The batch oracle](../batch.py) evaluates the [27 statements](batch.md)
  as rational comparisons. The native code implements independently
  cleared identities. No formula source or generated arithmetic is
  shared across the language boundary. The native suite covers the
  bounded two-cell problem. The six-cell profile and full rounding trace
  are checked separately in arbitrary precision.

The build runs the scripts in each of the following modes.

```text
python3 -I -B
python3 -I -O -B
python3 -I -B -W error
```

It regenerates the certificates in a separate directory, compares their
bytes and the manifest, then rebuilds the 65,549-row table in each mode
against a [fixed digest](../native/table.sha256). Six fixed probes cover
boundary cases and matched passes. The remaining rows use a deterministic
sequence of geometry, material and claim variations. Each predicate takes
both truth values. The complete batch and every tested tail must match
the reference in both builds.

## Fault injection

[The mathematical tests](../tests.py) change each certificate leaf in turn
and submit it directly to the independent law checks, bypassing the
manifest. They also load separate edited copies of the constructor,
checker and batch oracle. A changed source must fail an equation check
or alter a known probe result. Syntax errors abort the suite.

[The native tests](../native/test.py) rebuild each changed translation
unit in isolation, link it with the unchanged objects, then run it
against the full table. A kill requires a reported word mismatch in
the intended kernel. A compilation failure, crash or sanitiser report
fails the test. The counts describe the specified edits.

| Test | Result |
| --- | ---: |
| Changed certificate leaves | 355/355 rejected |
| Changed Python sources | 35/35 detected |
| Invalid mathematical and format inputs | 65/65 rejected |
| Changed native kernels in each build | 36/36 detected |
| Malformed native tables in each build | 69/69 rejected |

The native suite also rejects a bad option and a corrupted reference
mask. Both builds use strict C11 with warnings treated as errors.
The optimised build uses `-O3`. The sanitised build uses `-O1` with
address and undefined behaviour checks and recovery disabled.

## Timing

The [runner](../native/main.c) uses process CPU time on one thread.
It rotates the order of the three kernels, warms each one immediately
before timing and checks the final output after each trial. Each of the
seven trials per kernel covers 64 complete passes over the same table.
File handling, input validation, reference generation and comparison
are outside the timed interval. Automatic vectorisation is disabled for
the scalar loop. The two packed loops use explicit intrinsics.

One run gave the following medians. The speed ratio divides the scalar
median by the corresponding packed median. Timing varies with the
processor, memory system and clock frequency.

| Kernel | CPU nanoseconds per row | Speed ratio |
| --- | ---: | ---: |
| Scalar | 31.873 | 1.00× |
| AVX2 | 6.983 | 4.56× |
| AVX-512F | 3.837 | 8.31× |
