# Reproducing a verification

## Stream format

Both command-line programs accept a path. A stream is printable ASCII with
one LF after every line, including the last. The first line has the form
`certs 1 COUNT`, with a positive decimal count up to 100000. Each remaining
line contains a tag, inputs and outputs separated by single spaces.
Lines have at most 65536 bytes before LF. Input keys (tag and all input
tokens) occur in strictly increasing ASCII order. Each input can occur once.

Integers have ordinary decimal form without leading zeros, plus sign or
negative zero. Non-integers have the form `n/d`, with coprime numerator and
denominator and $d>1$. Both parsers restrict magnitudes of serialized integers
to $2^{127}-1$. The field orders are given in the
[Bloch](bloch.md), [SSH](ssh.md), [frame](frames.md) and
[elasticity](elastic.md) notes. For example, this complete stream verifies
that the 3D upper stability endpoint has zero volumetric compliance.

```text
certs 1 1
stable 3 1/2 0 3/2 0
```

The final zero is the correct verdict. Substituting a one would make this
record invalid. False stability and out-of-bracket trials are useful
negative controls when they have the correct verdicts.

To issue a file containing a different model input, run the following from
the repository root after building the C program.

```sh
python3 -I -B - <<'PY' > build/example.txt
from fractions import Fraction
import sys
sys.path.insert(0, "python")
from verify import render
print("certs 1 1")
print(*render("chain", (1, 2, 1, 1, Fraction(3, 2), 6)))
PY
python3 -I -B python/verify.py build/example.txt
build/verify build/example.txt
```

To reproduce the full stream use
`python3 -I -B python/verify.py --generate > build/rebuilt.txt` and
`cmp build/rebuilt.txt corpus/certificates.txt`. A verifier accepts any
well-formed collection of supported true records. The release digest binds
the particular collection shipped here. A digest is emitted only after
checking the count, every witness, ordering and end of file. It provides
integrity against a known reference. There is no signing key.

## Independent implementations

Python computes an entire canonical output string and compares it to the
suffix of the record. C parses each output as it checks the corresponding
quantity. The C binary runs without Python, generated tables or a digest
allowlist. The shared data are the text records. Examples of independent
calculations include polynomial convolution versus propagation of basis
states, the SSH site matrix versus the squared singular-value problem,
and a signed permutation expansion versus multilinearity for the Kagome
determinant.

C reduces fractions, cancels factors before products and checks additions
and multiplications using compiler overflow intrinsics. The most negative
signed value is excluded to keep negation defined. Continued fractions
allow comparisons without a potentially overflowing cross product. Python
has unbounded intermediate integers. C rejects a computation if any
required intermediate exceeds its supported range, even when a later
cancellation would have produced a small result. The included corpus is
within range for both implementations.

## Tests and audit

| Command | Check |
|---|---|
| `make unit` | 49 tests including small analytic examples, kernel checks, malformed values and C SHA-256 padding at all 64 length residues |
| `make parity` | Exact regeneration, six complete verification runs and three full sweep streams |
| `make mutate` | Arithmetic boundaries and 707 distinct mutation cases |
| `make demo` | Isolated binary64 contrast for the two-mass example |
| `make bench` | Timed command-line checks and memory limit |
| `make manifest` | File digests for every tracked file except the manifest itself |

The four Python invocations use `-I -B`, `-I -O -B`, `-I -B -W error`
and `-I -O -B -W error`. Both C builds use
`-std=c11 -O3 -Wall -Wextra -Werror`. The sanitizer build adds
`-fsanitize=address,undefined -fno-omit-frame-pointer`, disables recovery
and uses a non-PIE executable. Both sweep binaries and the Python reference
produce the same 16,384 rows. The 8,190 pass points, four edges and
8,190 stop points together hash to

```text
b5ffbcafaf7fa60c45463768dd68f4f366c0022e2c1710f81a31af22e7aa9a5f
```

The arithmetic probe compares operations on 90,000 pairs of small rational
inputs with direct integer formulas, then exercises nine rejection paths.
The mutation suite has the following breakdown.

| Change | Killed | Required observation |
|---|---:|---|
| Record inputs, outputs or length | 626/626 | Rejection in Python and both C builds |
| Framing, encoding and domain boundaries | 35/35 | Rejection in Python and both C builds |
| Python source | 21/21 | Changed verdict on the specified stream |
| C source including arithmetic guards | 25/25 | Changed verdict under ASan and UBSan |

A witness is changed on every record in a single-record stream. Targeted
changes include the two kernel families, a false finite SSH energy, wall
residuals, HS bounds and strict thermodynamic limits. Each source edit
in [the mutation list](../tools/mutants.py) must match exactly once.
The harness changes a temporary copy and recompiles C mutants at `-O0`
with sanitizers. A weakened guard must accept the specified invalid input.
A false predicate on the valid corpus must cause a clean rejection.
Compilation failure, timeout, abnormal exit and sanitizer output fail the
audit. The 100% rate refers to this finite set of mutations.

## Benchmark snapshot

One local run used an Intel Core i9-11900H, x86-64 Linux, Python 3.14.8
and GCC 16.2.1. The environment set `OMP_NUM_THREADS=1` and
`CUDA_VISIBLE_DEVICES=""`. The [driver](../tools/benchmark.py) times whole
commands with a monotonic nanosecond clock, including startup and output
to a temporary file. It compares the output bytes after stopping the clock.
The order alternates between implementations. Each command gets one
warmup and three timed runs.

| Workload | Python median (ns) | C median (ns) | Ratio | Python / C peak RSS (KiB) |
|---|---:|---:|---:|---:|
| Verify 570 records | 213237099 | 7738515 | 27.56× | 17968 / 17496 |
| Sweep 16384 points | 630616260 | 5650543 | 111.60× | 21012 / 21012 |

The verification samples in nanoseconds were
`236822013 211991208 213237099` for Python and
`9776180 7600925 7738515` for C. The corresponding sweep samples were
`630616260 666363477 484148567` and `4659517 5719750 5650543`.
Linux `wait4` reports the peak resident set per spawned process, which
can include memory inherited at launch. Each run, including warmups,
must stay below 250 MiB. Timings depend on the machine and its load.
