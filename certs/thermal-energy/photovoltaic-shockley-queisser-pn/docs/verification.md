# Reproducing the certificates

Start in the repository root. The rational checks require Python 3.10 or
later, its standard library, Make and `sha256sum`. The full run also needs
an x86-64 machine with AVX2 and AVX-512F enabled by the operating system,
GCC with its address and undefined behaviour sanitisers, and standard
Unix shell utilities. No package installation or network access is part of
the check.

```sh
OMP_NUM_THREADS=1 make check
```

| Target | Work performed |
| --- | --- |
| `make exact` | Regenerate in memory, verify each stored certificate, compare the files and manifest byte for byte and check the digests. |
| `make mutations` | Challenge each mathematical checker with changed formulae and certificate values. |
| `make native` | Generate integer reference rows, build and test three instruction paths, inject faults, then time the unmodified builds. |
| `make bench` | Verify the optimised paths and run the seven-trial timing comparison. |
| `make regenerate` | Replace the verified certificates, plot and manifest on disk, then check the result in all three modes. |
| `make clean` | Remove temporary inputs and compiled products. |

## Arithmetic and scope

[The certificate driver](../certificates.py) runs the generator and verifier
together under `python3 -I -B`, `python3 -I -O -B` and
`python3 -I -B -W error`. It loads the three proof files by location.
It rejects optional assertion statements and inexact numeric literals.
Integers are JSON integers. Fractions are reduced strings of the form
`numerator/denominator`, with a positive denominator even for whole numbers.
Re-encoding must reproduce the original bytes, including the final newline.

| Proof and data | Theorems | Counterexamples | Independent check |
| --- | ---: | ---: | --- |
| [Junction](../diode.py) · [data](../certificates/diode.json) | 6 | 1 | Clear the implicit current balance, compare all power candidates, check chord slopes and bound smooth peaks by tangents. |
| [Spectrum and strings](../optics.py) · [data](../certificates/optics.json) | 7 | 3 | Remove bins in energy order, check which current limit binds, and enforce current conservation and diode conduction conditions. |
| [Precision](../precision.py) · [data](../certificates/precision.json) | 1 | 1 | Test adjacent binary32 midpoints and compare exact differences in picoamperes per square centimetre. |

The mathematical arguments in the accompanying notes give the general
results. The executable checks validate their rational witnesses and bounds.
The [plot](../plot.py) uses the stored junction samples and the exact
tenfold resistance pair. Linear current segments give quadratic power
segments. Only the displayed coordinates and labels are rounded.

## What counts as detection?

[The mutation suite](../mutations.py) first accepts each unchanged
certificate. It then makes 16 separate changes to generator formulae.
Each altered generator must complete and its output must fail at the
specified mathematical check. The suite also tests 31 targeted changes
and increments each of the 839 numeric fields individually. These tests
call the mathematical verifiers directly, without comparing hashes or
regenerating the expected bytes. All 886 challenges must be rejected.

[The reference generator](../vectors.py) builds a separate 16-bin spectrum
and includes every integer bandgap from 0 to 5,000 meV. It solves terminal
current in amperes per square centimetre using fractions, then converts to
the integer scales in the [kernel specification](../native/README.md).
A subset of 2,800 rows holds the junction voltage and thermal scale fixed.
Other rows test the algebra at independently supplied inputs.

Each of the three builds must agree with the reference on all 98,292
output words and leave the unused part of every short buffer untouched.
The check repeats with both sanitisers enabled. A further 31 bad input
tables must fail validation. Nine separately compiled kernel mutations
must produce a numerical discrepancy on the altered path. A crash or
compilation failure fails the suite. The mutation counts cover these
specific tests.

The benchmark reports CPU ticks and speed-ups relative to the scalar
median. The process uses one thread and rotates the order of the three
paths between trials. Timing excludes table generation, validation and
result comparisons. Speed-ups vary with processor and compiler.
