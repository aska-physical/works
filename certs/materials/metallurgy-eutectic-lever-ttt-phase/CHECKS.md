# Reproducing the results

From the repository root, run

```sh
OMP_NUM_THREADS=1 make check
```

The full check runs offline on little-endian x86-64 with AVX2 and AVX-512F
enabled by the processor and operating system. It requires Python 3.10 or
later with its standard library, GNU Make, sha256sum and a C11 compiler
supporting the x86 intrinsics, processor feature detection and sanitiser
flags in [the build rules](native/rules.mk). A missing instruction set fails
the full check. The rational certificates can be checked separately on other
processors.

| Target | Work performed |
|---|---|
| `make python-check` | Check digests, regenerate in memory, verify the proofs and test mutations |
| `make native-check` | Generate reference rows, build both binaries, check exact results and run native mutations |
| `make benchmark` | Check all paths and measure seven trials per path |
| `make regenerate` | Replace the seven certificate tables and their manifest, then verify them |
| `make clean` | Remove the local build directory |

## Exact certificates

[The generator](generate.py) and [the verifier](verify.py) each run in all
three isolated modes.

```text
python3 -I -B
python3 -I -O -B
python3 -I -B -W error
```

The default generator invocation compares all bytes, including the freshly
constructed [manifest](SHA256SUMS). Each UTF-8 line is a JSON object with
sorted keys and a final newline. Fractions are reduced strings with positive
denominators. An integral fraction such as 7 appears as `"7"`. Counts,
temperatures, binary words and inclusive time bounds use JSON integers.
The binary32 table uses unit mass fractions. The diagram and freezing tables
use mass percentages.

The verifier shares the input specification and serialisation format with the
generator. It checks prescribed coverage, both mass balances, the signs of
the fractions, every deposition step and the two strength branches. For
binary32 the writer rounds rational significands. The reader checks the
distance to the neighbouring representable value and the even bit on ties.

| Table | Examples | Counterexamples |
|---|---:|---:|
| [Invariant states](data/invariants.jsonl) | 4 | 0 |
| [Phase and constituent balances](data/partitions.jsonl) | 28 | 0 |
| [Outside a tie line](data/outside.jsonl) | 0 | 6 |
| [Solidification histories](data/solidification.jsonl) | 8 | 0 |
| [Grain sizes](data/strength.jsonl) | 10 | 3 |
| [Isothermal holds](data/holds.jsonl) | 5 | 0 |
| [Binary32 traces](data/binary32.jsonl) | 0 | 2 |
| **Total** | **55** | **11** |

Each row counts once, regardless of the number of intermediate steps. The
[nine general results](theorems.py) are counted separately. Their algebraic
checks collect like terms in multivariate integer polynomials. For sign
checks, positive variables represent the gaps specified in the
[derivations](METALLURGY.md).

## Fault detection

- Each verifier run changes 864 individual values and tries a missing row,
  an extra row and reversed order in each table. All 885 tests bypass the
  digest check and submit the changed data directly to the mathematical
  verifier.
- [Twelve source mutations](test_oracle.py) change one operation at a time in
  temporary copies of the generators. Each must finish normally and produce
  parseable data that the corresponding verifier rejects. These tests also
  exercise the difference between truncation and nearest-even rounding.
- The native build inserts [eight faults](native/mutations.py) separately
  into each of three implementations. Each changed kernel must disagree with
  the independent rational oracle in both builds. Compilation failures and
  crashes fail the run.

The counts report distinct injected faults. Repeating a test under another
interpreter mode does not increase the count.

## Native execution

The scalar translation disables automatic vectorisation with
`-fno-tree-vectorize`. The vector translations use `-mavx2` and `-mavx512f`
separately. Strict C11 diagnostics are fatal. AddressSanitizer and
UndefinedBehaviorSanitizer cover all three paths in the instrumented build.
An optimised build repeats the oracle and bit comparisons before timing.

The [kernel contract](native/README.md) gives the input bounds and the
denominator of each scaled result. Each of the 8,197 synthetic states
combines independent phase, freezing and grain-size inputs. The native
freezing test covers one complete mass-conserving step per state. The
rational histories cover repeated steps through the eutectic.

Each timing sample comprises 1,024 full batches. Only the kernel calls
are timed with the C process CPU clock. The order rotates, all timed
outputs are checked after each sample and speedups are ratios of the
seven-trial medians. Timings depend on the processor, compiler and load.
