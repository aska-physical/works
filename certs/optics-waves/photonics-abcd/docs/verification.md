# Verification protocol

## Encoding and digest

A file has at least one ASCII line. A line consists of an uppercase tag
and 1 to 256 numeric fields separated by single spaces, terminated by LF.
The maximum line length including LF is 32,768 bytes. Each field is a
decimal integer or a reduced fraction with positive denominator greater
than one. The only permitted sign is a leading minus on a nonzero
numerator. Leading zeros and explicit unit denominators are invalid.

The two command-line programs accept one or more files. They process
records in order, validate the spelling and mathematical witness, then
hash the exact line including its LF. On success, stdout contains the
lowercase SHA-256 of the concatenation, two spaces, the decimal record
count and LF. On error they exit nonzero without publishing a partial
digest. The tag determines what success means. In particular a
`REJECT` record proves that its Mueller matrix fails the stated criterion.

A single valid record is useful on its own. A valid subset or a different
ordering has its own digest. Compare the digest with the published
value when checking the whole corpus. `make parity` also regenerates
the expected rows in memory, checks their order and counts, verifies the
sweep boundaries independently and compares the six implementations
and modes against `hashlib`. The file manifest covers source, tests,
documentation and data. Neither checksum authenticates a publisher.

## Arithmetic limits

Every input numerator and denominator has absolute value at most
$2^{127}-1$. Python uses unbounded integers for intermediate values.
The C rational kernel reduces before multiplication, uses a common
denominator for addition and compares via continued fractions.
Signed sums and products that could exceed the range use compiler
overflow intrinsics. The excluded signed minimum keeps negation safe.

The C stack path uses up to 96 base-$10^9$ digits per signed magnitude.
Each digit product and carry uses checked 128-bit intermediates.
Multiplication reserves the sum of operand widths. Overflow, zero
divisors and insufficient capacity reject a computation. A valid input
beyond C's capacity may still verify in Python. The full published corpus
fits both implementations. SHA-256 separately uses its specified
unsigned 32-bit modular arithmetic.

## Reproduction

The Linux test driver uses CPython, GCC with `__int128` and sanitizer
support, GNU Make and `sha256sum`. No package installation is needed.
The two C executables are built from the same C sources. The fast build
uses `-std=c11 -O3 -Wall -Wextra -Werror`. The diagnostic build uses the
same language and warning flags with `-O1 -g -fsanitize=address,undefined
-fno-omit-frame-pointer -fno-sanitize-recover=all -no-pie`. The commands
for the Python modes are

```sh
python3 -I -B python/verify.py data/certificates.txt data/sweep.txt
python3 -I -O -B python/verify.py data/certificates.txt data/sweep.txt
python3 -I -B -W error python/verify.py data/certificates.txt data/sweep.txt
python3 -I -O -B -W error python/verify.py data/certificates.txt data/sweep.txt
```

`make hashcheck` compares 3,628 messages and chunking patterns per C
build to the Python standard library. It covers both sides of the padding
boundary and checks rejection of a message too long for the bit counter.

## Adversarial audit

`make audit` tests each damaged file independently in Python and both C
builds. The 3,330 inputs have distinct byte strings.

| Operation | Count |
| --- | ---: |
| Add one to each numeric field in each certificate in turn | 2,958 |
| Same change on nine sweep points around both band edges, the stability boundary and the endpoints | 72 |
| Remove one final field or append a zero field | 262 |
| Change spelling, framing, encoding or field limits | 33 |
| Exercise arithmetic range, accumulator capacity and division guards | 5 |

For the source tests, the harness makes 16 separate changes in each
language, always starting from a fresh copy. It recompiles each C change
with sanitizers and runs each Python change under optimization. Each
probe must produce the intended verdict on unchanged sources and the
opposite verdict on the changed source. Probes include false Snell data
with consistent field amplitudes, an indefinite LDL factorization with
one negative pivot and a zero vector offered as a strict negative
direction. Compiler errors, abnormal exits and sanitizer diagnostics
fail the audit. The kill fraction refers to these specified mutations.
It makes no claim about all possible defects.

## Timing and memory

`make benchmark` alternates Python and optimized C over five fresh
processes per language per workload. It checks the output of every run
and compares median elapsed nanoseconds, including startup, parsing,
mathematics and hashing. The two implementations use different proof
strategies. In particular Python also walks the two aperiodic ray orbits
explicitly. See [the cavity derivation](cavity.md). Linux peak RSS uses
the maximum individual process high-water mark reported by
`getrusage`, in KiB. The drivers set `OMP_NUM_THREADS=1` and
`CUDA_VISIBLE_DEVICES=""` and require peak RSS below 250 MiB.
