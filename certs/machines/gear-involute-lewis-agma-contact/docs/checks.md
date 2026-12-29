# Reproducing the checks

The complete run needs an x86-64 machine with AVX2 and AVX-512F enabled by the operating system, a C11 compiler with the corresponding intrinsics and address and undefined behaviour sanitisers, Python 3.10 or newer, GNU Make 4.3 or newer and a SHA-256 checksum utility. The Python code uses the standard library. No downloads or network access are needed.

From the repository root, run

```sh
OMP_NUM_THREADS=1 make check
```

The default target runs the following checks. Each can also be run by name.

| Target | Check |
| --- | --- |
| `exact` | Regenerate the certificates and both tables in each isolated mode, verify all witness equations, compare canonical bytes and run the Python mutation suite. |
| `native` | Compare each result word with the oracle in optimised and sanitised builds. Check small tables and malformed files. |
| `mutations` | Compile and exercise the native mutants in a temporary tree. |
| `benchmark` | Verify all three engines again and measure seven CPU-time trials each. |

For the pure mathematical certificates and table digests, the standalone command is `python3 -I -B verify.py`. The other two modes add `-O` or `-W error`. Each rebuilds all three JSON documents and the checksum manifest in memory. The checks require the stored files to match byte for byte. The `regenerate` target deliberately rewrites them. The `clean` target removes the disposable build directory.

## What gets compared

The reference uses arbitrary precision integers, rational arithmetic and integer square roots. It supplies operands and expected bits through a [binary table](format.md). The native implementations neither call the reference nor read the expected bits inside the kernels. They use bounded integer products and comparisons. The scalar translation unit has automatic vectorisation disabled. The two vector builds use explicit intrinsics in groups of eight and sixteen lanes. Each finishes any residual rows with the scalar routine.

The 65,551 mixed rows include all 11,115 combinations of the two tooth counts and three operating angles. They also include exact stress equalities, bad proofs of otherwise plausible geometry, relative rest, pressure angle errors and unbalanced loads. Every decision takes both truth values. The 29,629 additional rows comprise 8,194 combinations of endpoint values, 1,275 combinations of tooth sum and planet count and 20,160 coaxial layouts. The two full tables exercise 3,045,760 output bits per engine per build, before counting any repeated checks.

For each table the driver checks every prefix and suffix length from 0 to 47. It complements all expected output bits before each call and checks guard words at both ends. Short files also exercise strides of 1, 7, 8, 15, 16, 17, 33, 63, 64 and 65. The tests require the correct status and diagnostic for each of 80 invalid files per build, including both sides of all 35 input ranges. The Python checks reject 29 invalid mathematical examples and 15 malformed documents or manifests.

## Fault injection

The Python suite changes every one of the 223 certificate leaves in turn. It also imports 27 edited copies of the source, exercising the witness identities, negative cases and sample decisions. An ambiguous replacement or a failure to load the module stops the test.

The native suite makes 18 scalar edits and 12 vector edits. It compiles each vector edit for both widths and requires a mismatch from **each** affected engine. This gives 42 cases per build from 30 distinct source edits. Each mutant must compile, run and produce a wrong bit. A crash, a compilation error or a sanitiser diagnostic fails the test. All injected cases were detected. The result describes these particular edits.

## Timing

One trial consists of 62 calls on 65,551 mixed rows, or 4,064,162 row evaluations. The driver rotates the order of the engines, warms each immediately before timing and reads the process CPU clock. Timing includes the final partial vector and output stores. It excludes input generation, validation and the comparison of results after each trial. All three kernels receive the same columns and write the same number of words. There are no worker threads.

One local run gave these times in milliseconds. Clock frequency, competing work and cache behaviour affect the ratios.

| Engine | Seven trials in execution order | Median | Relative speed |
| --- | --- | ---: | ---: |
| Scalar | 178.644, 170.328, 173.978, 186.626, 180.684, 183.534, 179.854 | 179.854 | 1.000× |
| AVX2 | 35.334, 41.257, 42.192, 35.424, 42.139, 39.234, 48.829 | 41.257 | 4.359× |
| AVX-512F | 22.192, 22.121, 21.683, 22.355, 23.269, 22.583, 25.879 | 22.355 | 8.045× |

The full benchmark and mutation run require both instruction sets. The `verify` subcommand of a built driver can also check a table on a machine with fewer instruction sets and reports any skipped engine.
