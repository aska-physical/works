# Reproducing the checks

Run the following from the repository root on an x86-64 system with AVX2
and AVX-512F. The build uses Python 3.10 or later with its standard library,
GNU Make, a C11 compiler supporting the flags in the
[native build](../native/Makefile), the address and undefined behaviour
sanitiser runtimes, and `sha256sum`. The tests run offline.

```sh
OMP_NUM_THREADS=1 make check
```

For the rational calculations alone, use `make exact`. The full check
requires both instruction sets and fails if either is absent. It removes
the native build directory on success. Use `make native` to keep the
executables for inspection and `make clean` to remove them.

## Worked calculation

From the repository root, the following calculation uses a limiting current
density of 1/10 A/m², a cathode of 100 cm² and an anode of 1 cm².

```python
from fractions import Fraction as Q
from corrosion import faraday, limiting, protection

current, density = limiting(Q(1, 10), Q(1, 100), Q(1, 10000))
mass_rate, depth_rate = faraday(current, Q(1, 10000), Q(55845, 10**6), 2, 7870)
required, hours = protection(Q(1, 2), 87600, 2000, Q(4, 5), 28)
print(current, density, required, hours)
```

The output is `1/1000 10 219/8 89600`, in A, A/m², kg and hours respectively.
The two rates are in kg/s and m/s. The protection budget is a separate
calculation at the specified load. Pass integer or fractional quantities
directly. Construct decimal fractions from strings to preserve their values.

## Evidence and checks

Each row groups distinct statements. Repeated samples, changes of units and
test inputs do not add to the totals. The general arguments are in the
[engineering notes](engineering.md), [slope derivation](stern.md) and
[rounding analysis](cancellation.md). The executable verifiers check the
identities, inequalities and bounds for the recorded cases.

| Evidence | Theorems | Counterexamples |
| --- | ---: | ---: |
| [Tafel branches, Evans crossing and Faraday loss](../certificates/evans.json) | 3 | 1 |
| [Stern–Geary derivative, inverse product and symmetry](../certificates/stern.json) | 3 | 0 |
| [Diffusion plateau and time to fixed depth](../certificates/galvanic.json) | 2 | 1 |
| [Passive window](../certificates/passivation.json) | 1 | 2 |
| [Required mass and available service time](../certificates/protection.json) | 2 | 2 |
| [Binary32 cancellation](../certificates/binary32.json) | 0 | 1 |
| **Total** | **11** | **7** |

The [generator](../generate.py) reconstructs the six records, the Evans
diagram and the complete [checksum list](../SHA256SUMS) in memory. Each
byte must match the tracked file. The [verifier](../verify.py) parses the
records separately and checks the equations without referring to the
digests. JSON numbers must be integers. Rational fields use reduced
fraction strings. Duplicate keys and non-canonical encodings fail.

The generator, verifier, [boundary tests](../tests.py) and
[mutation tests](../mutate.py) run in each of the following modes.

```text
python3 -I -B
python3 -I -O -B
python3 -I -B -W error
```

The build then checks the hashes against the files on disc. Only
`make regenerate` deliberately replaces the records, plot and checksum
list. Review those changes before accepting new evidence.

## Mutation and native tests

The Python suite changes 24 source expressions in temporary modules. Each
must produce a different, complete record. The unchanged mathematical
verifier must reject it. The suite also changes every leaf in turn, including
a one-bit flip in each hexadecimal word. All 265 field changes and 24
source changes must be detected in each mode. Equivalent mutations or
generator failures stop the run.

The [native checks](../native/README.md) use independent SI calculations
for the input table and require all six pairwise comparisons between the
oracle and three compiled paths to give zero differing bits. The test
corpus includes illustrative metal properties, synthetic combinations,
equalities at both potential thresholds and extreme integer products.
The result covers these cases and the stated integer domain. It supplies
no empirical validation of the material data.

The compiler builds 30 single-fault variants. All must report a numerical
mismatch on the changed path. Detection rates refer to these enumerated
tests. The last step measures seven CPU-time trials per path using one
thread. Timing results depend on the processor and cache behaviour and
are excluded from the certificates.
