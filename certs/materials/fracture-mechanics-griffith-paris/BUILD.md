# Reproduction and inspection

The full run requires an x86-64 system with AVX2 and AVX-512F enabled, a C11 compiler supporting the flags and intrinsics in the [native build](native/Makefile), address and undefined behaviour sanitisers, Python 3.10 or later, GNU Make and the standard GNU file utilities. All dependencies of the Python code are in the standard library. The checks run offline.

```sh
OMP_NUM_THREADS=1 make check
```

| Target | Work |
| --- | --- |
| `proof` | Regenerate and verify the JSON in all three isolated modes, check symbolic identities, test invalid inputs and inject Python faults |
| `hashes` | Recompute the sorted manifest and compare it byte for byte, then verify every file digest |
| `native` | Build optimised and sanitised kernels, compare all output bits against exact arithmetic and compile native mutations |
| `bench` | Report seven CPU-time readings per path and their medians with speedups relative to scalar |
| `clean` | Remove the build directory |
| `regenerate` | Deliberately replace the certificate and manifest after reviewing a source change |

The full run fails if either vector instruction set is missing. The proof target works independently of the native code. The manifest covers all regular files except itself, version control metadata and build products. Keep local output in the build directory.

## A constant-amplitude inspection

Run the following from the repository root in a bytecode-disabled interpreter. Here stress is in MPa, length in metres and $C$ in metres per cycle per $(\mathrm{MPa}\sqrt{\mathrm{m}})^4$. These values illustrate the arithmetic. They are synthetic and carry no material qualification.

```python
from fractions import Fraction as Q
from oracle import inspection

result = inspection(
    m=4, C=Q(1, 10**11), Y=Q(6, 5), minimum=20, maximum=100,
    a0=Q(1, 10000), toughness2_over_pi=144, threshold2_over_pi=Q(1, 2),
)
print(result)
```

This example supplies $K_{Ic}^2/\pi$ and $\Delta K_{\rm th}^2/\pi$ so equality can be tested exactly. The peak gives $a_c=144/120^2=1/100$ m. At the initial flaw the effective squared range divided by $\pi$ is $576/625$, above the assumed threshold of $1/2$. The result is `propagating` with

$$
N=\frac{13427734375}{1152\pi^2},\qquad
1181001.684470\le N\le1181001.684471.
$$

Setting the scaled threshold to $576/625$ changes the state to `arrested`. If the initial length is already at or above $a_c$, `critical or above` takes precedence. Neither case returns a finite Paris integral. This idealised extrapolation assumes the growth law throughout the interval, including the approach to fracture.

The independent `paris` function accepts a prescribed pair of lengths. In its output, `scaled_life` represents $N\pi^{m/2}$. Multiply the coefficient by the natural logarithm of the argument for $m=2$, or by the first square root minus the last for $m=3$. For $m=4$ the coefficient alone gives the scaled result. The keys `cycles_lower` and `cycles_upper` bound unscaled cycles.

## Exactness and test coverage

The generator and verifier run with `-I -B`, `-I -O -B` and `-I -B -W error`. Rational strings in the certificate are reduced fractions or integers. The verifier rejects duplicate fields, inexact numbers, changes of type and unexpected fields. It checks the published cases, while the callable oracle accepts other exact inputs.

The identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ and alternating partial sums enclose $\pi$ between consecutive multiples of $10^{-15}$. Squaring rational endpoints bounds roots. For $x\ge1$, set $z=(x-1)/(x+1)$. After $n$ terms of $2\sum_{j\ge0} z^{2j+1}/(2j+1)$ the remainder is at most $2z^{2n+1}/((2n+1)(1-z^2))$. The generator reduces the logarithm by powers of two. The verifier bounds the example directly. Bounds on cycles round outwards to a grid of one millionth of a cycle.

The native test compares 16,387 deterministic records against an independent rational calculation. Short batches exercise every vector remainder. Malformed records must fail before output. A mutation counts only if the altered program builds and runs and its changed result is detected. The Python suite injects 21 source changes and separately alters each certificate field. The native suite injects 12 source changes and recomputes the differing bit counts by exclusive OR. These counts describe the specified cases and faults.
