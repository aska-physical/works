# Verification and audit

## Canonical file

[The corpus](../data/certificates.txt) is ASCII with one record per LF-terminated
line. Each row starts with a lowercase tag followed by rational numbers, separated
by single spaces. There are no headers, blank lines or comments. The limit is
4,096 bytes per line including LF and 68 numbers per record. Integers use decimal
digits and an optional minus sign. Zero is `0`. A noninteger is reduced, with
a positive denominator greater than one. Leading zeros, negative zero and
scientific notation are invalid. Matrices are row-major.

Both parsers bound each magnitude by $2^{127}-1$. Python uses unbounded
intermediates. C cancels common factors before multiplication and checks signed
addition, multiplication and negation for overflow. A result outside the C
arithmetic domain triggers rejection even if a later cancellation could have
made a final result small. The fixed corpus fits this domain.

The [motor](motors.md), [linkage](linkages.md) and [singularity](singular.md)
notes define every field. To reproduce the serialization after building, run

```sh
python3 -I -B python/generate.py > build/regenerated.txt
cmp data/certificates.txt build/regenerated.txt
```

The generator uses Python constructions. Neither verifier runs the generator
or compares records to a regenerated list. Each independently parses values,
reconstructs the relevant geometry, checks algebraic witnesses and computes
SHA-256. The final digest pin fixes order and membership, including the choice
of examples among many possible valid solutions. Changing the corpus requires
reviewing the example set, counts and both pins. The manifest covers every
tracked file other than `SHA256SUMS` itself.

## Test matrix

`make check` runs the full corpus and all three batch sizes in each Python mode.

```text
python3 -I -B
python3 -I -O -B
python3 -I -B -W error
python3 -I -O -B -W error
```

C builds use `-std=c11 -Wall -Wextra -Werror` with either `-O3` or
`-O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all -fno-omit-frame-pointer -no-pie`.
For each size, each build runs with automatic dispatch and again with
`--scalar`. The harness compares complete outputs against Python and checks a
pinned batch hash. C also compares against a checked wide-integer oracle.
An unsupported CPU runs scalar throughout.

The boundary suite has 36 corpus cases, eight arithmetic cases and seven
invalid batch sizes. It covers encoding, truncation, duplicate and missing
records, a repeated Bennett parameter, reordered rows, integer limits, pivot
swaps, cross cancellation, zero divisors and singular inversion. The kernel
additionally probes its motor input bounds at startup.

## Mutations

`make test` runs `tests/mutate.py` after the positive and boundary checks.
It changes each of 2,579 numeric fields separately by $+1$ and $-1$.
The resulting 5,158 canonical rows are checked without the file hash,
tag counts or original rows. Python calls the production record verifier.
Both C probes link the production parser and algebra objects with a
recoverable error handler, allowing the suite to continue after rejection.
An accepted row fails the run. The three runs count each distinct edit once.

The harness then changes one expression at a time in a temporary copy under
`build/`. C edits compile with both sanitizers. The tests require a named
algebraic rejection or a specific batch mismatch. For deliberately weakened
guards, a targeted invalid row must pass the weakened check and reach the
final fingerprint comparison. The original must reject at the guard. Compile
failures, unexpected exceptions and sanitizer diagnostics fail the audit.

| Mutant class | Killed on the AVX-512F test host |
| --- | ---: |
| Serialized rows | 5,158 / 5,158 |
| Python source | 14 / 14 |
| C source | 17 / 17 |
| Total distinct edits | 5,189 / 5,189 |

Only the vector instruction mutation is skipped on a scalar host. The kill
rate describes this specified set of edits. It cannot establish the absence
of other implementation errors.

The Makefile sets `OMP_NUM_THREADS=1` and clears `CUDA_VISIBLE_DEVICES`.
The Linux harness checks the maximum single-process resident set against
250 MiB. It reads its own `VmHWM` and the largest child `ru_maxrss` in KiB,
including the compilers used for mutations. The process image reading avoids
inheriting a prior executable's peak across `exec`. This metric is a high
water mark per process. The harness runs subprocesses sequentially.
