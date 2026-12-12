# Reproducing the checks

Use Python 3.10 or newer with its standard library, GNU Make, a C11 compiler with the supplied x86 intrinsic and sanitiser options, a POSIX shell, a directory comparison utility and a SHA-256 checksum utility. The full run needs an x86-64 processor with both AVX2 and AVX-512F available to the operating system. Missing instruction sets fail the full check. The certificate target alone is processor independent. No network connection or downloaded data is needed.

Run the following from the repository root.

```sh
OMP_NUM_THREADS=1 make check
```

The build sets the thread count to one. Use `make clean` to remove the generated binaries and test vectors. The full check never rewrites the committed evidence.

| Target | Work performed |
| --- | --- |
| `make certificates` | Generate in a fresh directory, compare every byte, verify the circuits and polynomial identities, test rounding and domain boundaries, and check [SHA256SUMS](data/SHA256SUMS). |
| `make mutations` | Inject 28 changes into temporary copies of Python sources, then change each of 736 bits in the quartz record in turn. |
| `make native-check` | Build the three C11 paths, check their outputs, repeat under both sanitisers, test 15 compiled mutations and time each path. |
| `make regenerate` | Deliberately replace the four data files and their manifest after changing the specifications. |

The certificate target runs the generator, verifier, quartz checks and boundary tests under each of `python3 -I -B`, `python3 -I -O -B` and `python3 -I -B -W error`. To check the committed evidence directly, run `python3 -I -B verify.py`.

## Try a design

Use integers or fractions in one coherent system of units. The following lossless example has series and parallel squared angular frequencies 1 and 2. Its series load cancels at 3/2. Adding a resistance of 1/3 leaves this point inductive.

```python
from fractions import Fraction
from bvd import Resonator, material

ideal = Resonator(Lm=1, Cm=1, C0=1)
s = ideal.load_squared(CL=1)
device = Resonator(Lm=1, Cm=1, C0=1, Rm=Fraction(1, 3))
point = device.at_squared(s)
print(s, point.inductive, point.impedance[1])  # 3/2 True 1/5
print(device.inductive_witness())             # 13/9
print(material(2, 8, -3))                    # (Fraction(9, 16), True)
```

The [oracle](bvd.py) accepts squared angular frequency in radians squared per second squared for SI components. The admittance pair is $(\operatorname{Re}Y,\operatorname{Im}Y/\omega)$ and the impedance pair is $(\operatorname{Re}Z,\omega\operatorname{Im}Z)$. A missing pair (`None`) denotes the singular quantity. The boolean `inductive` is false at a pole. A missing frequency from `inductive_witness` means there is no point with positive reactance.

The series, parallel and load formulae refer to the lossless reference. For a lossy component, construct the reference with the same inductance and capacitances and zero resistance before calling `load_squared`. The finite merit calculation requires positive resistance.

## What the checks establish

* [The generator](generate.py) serialises fractions as reduced strings. It writes the common monomial coefficients from the factored sides of 44 identities in twelve groups. [The verifier](verify.py) checks both sides against these coefficients and replays the sign charts. [The proofs](THEORY.md) give the domain arguments. No frequency grid is used to infer a universal result.
* The generator uses cleared expressions for port values. The verifier instead inverts the series arm in the basis $(1,j\omega)$, adds the shunt and inverts again. It checks all 83 frequency points in three configurations apiece, together with the load law, six material cases and four counterexamples. [The inputs](examples.py) are illustrative designs and exact boundary cases.
* [Source mutations](mutate.py) must run to completion and produce evidence which the unmodified verifier rejects. No checksum participates in those decisions. Transcript changes are tested directly against the rounding cells. The [native mutations](native/mutations.py) must compile and produce a numerical mismatch in the intended path. A crash or failed build fails the suite. Coverage percentages refer only to the listed injections.
* The [native grid](native/README.md) has narrower input limits than the rational oracle. The test compares every output bit with the independent rational vectors and every pair of paths. The scalar translation unit uses `-fno-tree-vectorize`. Separate optimised and instrumented builds exercise real vector code. The latter enables both AddressSanitizer and UndefinedBehaviorSanitizer.
* The reported speedup is the median scalar process CPU time divided by the median time for that vector path. Each median uses seven trials. Timings vary with hardware and load. Floating-point arithmetic is confined to formatting benchmark results.
