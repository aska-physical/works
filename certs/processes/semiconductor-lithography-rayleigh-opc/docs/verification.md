# Reproducing the checks

Use a Linux x86-64 system with AVX2 and AVX-512F, Python 3.10 or newer,
a C11 compiler supporting the flags in the [native build](../native/Makefile),
the address and undefined behaviour sanitisers, GNU Make, a POSIX shell,
`awk`, `grep` and `sha256sum`. The checks run offline using only the
standard libraries. From the repository root run

```sh
OMP_NUM_THREADS=1 make check
```

The full run fails if either instruction set is unavailable. To check
the proof files and their mutations on another architecture, run
`make python`. Use `make clean` to remove the native build directory.

## Certificate files

[The driver](../certificates.py) runs the generator and mathematical
checker for each domain. Each dataset is a JSON array with a descriptive
name, a claim type and a data object for each claim. Rational values
are reduced strings, including whole numbers in rational fields. Counts,
coordinates, flags and binary words are integers. The reader rejects
non-integral numbers, duplicate fields and non-canonical encodings.

| Dataset | Theorems | Counterexamples | Scope |
| --- | ---: | ---: | --- |
| [Optics](../data/optics.json) | 4 | 1 | 15 Rayleigh settings, 55 pupil cases and 7 interface traces |
| [Patterns](../data/patterns.json) | 3 | 2 | Phase cancellation, two-mask assignment, spacers and two odd cycles |
| [Imaging](../data/imaging.json) | 2 | 1 | Line ends, isolated and dense widths, and a threshold tie |

The algebraic arguments and finite examples are distinguished in the
[optics](optics.md), [patterning](patterns.md) and [imaging](imaging.md)
notes. A theorem count refers to a checked claim under its stated
assumptions. Individual samples and enumerated graphs do not add to it.

Each of the following commands checks the mathematics of the stored
claims, regenerates all three datasets in memory, reconstructs
[SHA256SUMS](../SHA256SUMS) and requires byte equality.

```sh
python3 -I -B certificates.py
python3 -I -O -B certificates.py
python3 -I -B -W error certificates.py
```

The separate `make data` target rewrites the verified files and their
manifest after an intentional change to the examples. The normal check
leaves them untouched.

## Independent checks and injected faults

* [Python mutations](../mutate.py) change each of 1,234 values in turn
  and test 14 edits to generator formulas in temporary copies. Detection
  uses the original mathematical checker with no hash or replay check.
  A source edit must generate a complete record and trigger the intended
  diagnostic.
* The [C reference](../native/reference.c) uses a direct stencil, a
  double loop over pupil pairs, integer ceilings and floors for the
  process window and individual edge comparisons. It checks 8,195 rows
  against [three kernels](../native/kernel.c), with a second run under
  both sanitisers. Each run also covers lengths 0 through 31 starting
  at column three. Guards before and after the output must stay intact.
* On each path the comparison must detect a change at every bit position
  of every output field. This gives 576 distinct single-bit faults.
  [Nine separately compiled changes](../native/mutations.sh) cover the
  three paths. Only an error in the intended field and implementation
  counts as a detection.
* [Cross-checks](../crosscheck.py) send another 4,099 process cases through
  the [native interface](../native/FORMAT.md) and compare all six results
  with rational calculations. They also test all 376 colourings of the
  five layouts and 212 sites across the stored contours. Two passes of
  the three-tap stencil give the five-tap response exactly. Every final
  intensity is a multiple of $1/4096$, so the unit-dose integer threshold
  $\lceil4096T/D\rceil$ preserves the exact decision even for the
  binary32 example.

## Timing

`make bench` repeats the seven-trial benchmark. Each trial measures 1,024
passes over 8,195 complete rows using the process CPU clock. The order
rotates among scalar, AVX2 and AVX-512F. Each vector speed-up is the
scalar median divided by the corresponding vector median. It describes
the combined workload on that machine. The scalar translation unit
disables automatic vectorisation. Each vector unit targets its stated
instruction set and uses scalar code for the final incomplete group.
