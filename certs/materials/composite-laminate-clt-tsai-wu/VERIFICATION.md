# Reproducing the verification

The checks run offline. The complete build needs Python 3.10 or later
with its standard library, GNU Make, GNU sha256sum and an x86-64 C11
compiler supporting the flags in [native/Makefile](native/Makefile).
Use GCC with the address and undefined behaviour sanitiser runtimes.
Both AVX2 and AVX-512F must be available to the process. The driver
fails if either instruction set is missing.

```sh
OMP_NUM_THREADS=1 make check
```

The root build fixes the thread count at one. To repeat just the
rational checks, run `make python`. For just the native checks and
cross-check, run `make native`. Use `make clean` to remove generated
native files. The check target leaves the published evidence untouched.
Only `make generate` deliberately replaces it.

## Evidence

The [manifest](SHA256SUMS) covers 15 canonical JSON records. Each
record contains integer leaves or reduced rational strings of the form
`numerator/denominator` with positive denominator. A fraction equal to
an integer retains denominator one. Keys are sorted and files end with
one line feed. The reader rejects extra files, links, non-canonical
bytes, decimal literals, non-finite tokens, duplicate keys and booleans.

The build checks the manifest and repeats all four steps under
`python3 -I -B`, `python3 -I -O -B` and `python3 -I -B -W error`.

1. [Generate](generate.py) every record and the manifest in memory
   and require byte equality with the checked-in files.
2. [Verify](verify.py) the decoded mathematical claims. The
   [mechanics notes](MECHANICS.md) describe the independent calculations.
3. [Test](tests/regression.py) malformed input, angle transformations,
   reflection of stacks, odd ply counts, both signs of the interaction
   coefficient and 1,960 positive-root isolations.
4. [Inject faults](mutate.py) after decoding. Each of 1,120 numeric
   fields is increased by one in isolation and restored. Fourteen
   separate source edits change the producer in temporary module
   namespaces. The verifier checks each result without digest checks.
   Unchanged inputs must pass before mutation and the original records
   must still pass afterwards.

## Native calculations

The [integer grid](native/README.md) has its own material constants,
strengths and prescribed deformations. The native driver tests the
integer kernels against [rational matrix calculations](native/vectors.py)
on every schedule. The [second manifest](native/SHA256SUMS) pins the
regenerated input and reference stream. A [separate test](tests/native_bridge.py)
also converts one complete row from each block of 64 schedules to the
general MPa and mm formulation. It checks all stiffness, stress, index
and threshold results on these 64 rows.

All C translation units use strict C11 diagnostics with warnings treated
as errors. Separate objects select `-fno-tree-vectorize`, `-mavx2` and
`-mavx512f`. The build repeats verification with ASan and UBSan, then
compiles and tests twelve single-path mutations. A successful run
requires zero differing bits for unchanged code and rejection of every
injected fault. This measures agreement on the stated corpus and
detection of these specific faults.

The seven-trial timing includes stiffness assembly, recovery and failure
evaluation. The driver prints every process clock reading, the median in
milliseconds and the scalar median divided by each path's median.
Timings depend on the machine and are excluded from the certificate
digests.

## Trying a different lay-up

The following example starts at the lower surface. It solves a free
cooling problem, then recovers the local stress on that surface. Run
it from the project root with bytecode writing disabled. All inputs
must be integers or fractions.

```python
from fractions import Fraction as F
from clt import Material, Ply, assemble, interfaces, inverse, matvec, recover

lamina = Material(160000, 8000, F(7, 25), 4500, F(-1, 2000000), F(3, 100000))
plies = [Ply(lamina, angle, F(1, 8)) for angle in (0, 90)]
stiffness, thermal = assemble(plies, -120)
state = matvec(inverse(stiffness), thermal)
bottom = interfaces(plies)[0]
print(state[3:])
print(recover(plies[0], bottom, state, -120))
```

A pair such as `(2, 1)` in place of an angle uses direction cosines
3/5 and 4/5. To apply external forces and moments, add their six
components to the thermal vector before multiplying by the compliance.
