# Exact yield certificates for 3D elastoplasticity

This repository checks the von Mises and Tresca yield envelopes, Drucker stability
and the Prandtl–Reuss return for small-strain, isotropic, perfectly plastic solids.
The rational certificates use positive yield strength and shear modulus.
Radial returns cover plastic trials with rational equivalent stress.

## Run

Use x86-64 Linux, Python 3.10 or later, Make, `sha256sum` and a C11 compiler
with the target attributes, intrinsics and sanitizer runtimes used by `gcc`.
Python uses only the standard library.

```sh
make check
```

The check sets `OMP_NUM_THREADS=1`, reproduces five JSONL files byte for byte,
checks [SHA256SUMS](SHA256SUMS) and runs every Python check with `-I -B`,
`-I -O -B` and `-I -B -W error`. It also builds and runs the native verifier
under ASan and UBSan, then times the optimized kernels.

| Command | Effect |
| --- | --- |
| `make python-check` | Run the three modes, including native input corruption tests |
| `make sanitize` | Run instrumented kernels, fault injections and parser tests |
| `make bench` | Verify and time all supported kernels |
| `make regen` | Replace the five tables and their checksums deterministically |
| `make clean` | Remove the build directory |

## What the checks establish

[Derivations and arithmetic bounds](PROOFS.md) give the general arguments.
[Coefficient comparisons](python/identities.py) check 11 polynomial identities
over the integers. The [generator](python/generate.py) and
[verifier](python/verify.py) share no project code. The generator works with
six rational components. The verifier expands full matrices and clears
denominators before testing inequalities.

| Table in `data/` | Rows | Checks |
| --- | ---: | --- |
| `invariants.jsonl` | 128 | Orthogonal split, pressure shifts, proper rational rotations, Lode discriminant |
| `envelope.jsonl` | 128 | Ordered gaps, both sharp bounds and both yield decisions |
| `convexity.jsonl` | 128 | Cauchy–Schwarz, convex combinations and Jensen slack |
| `return.jsonl` | 128 | Radial correction, consistency, supporting planes and positive work |
| `batches.jsonl` | 4,099 | Ten integer results per row for the native kernels |

Rational fields use reduced `[numerator,denominator]` pairs with positive
denominators. Decisions are booleans. Symmetric tensors use
`xx yy zz xy yz zx` with tensor shear components. Rotations use three rows.
The return check also compares all 8,128 pairs after scaling each yield
surface to unit strength.

At unit strength, the principal stresses $(11/20,0,-11/20)$ give squared
von Mises stress $363/400$ and squared Tresca stress $121/100$.
[Counterexamples](python/obstructions.py) show two explicit tangent steps
leaving the cylinder and six false yield decisions in binary32 at pressure
100,000. A tilted flow has positive work and violates maximum dissipation.

## Native verification and timing

Each batch row contains three integer tensors $A,B,C$ followed by strength $Y$
and ten expected integers. Components lie in $[-32,32]$ and $1\le Y\le128$.
The native parser enforces these limits before arithmetic. Write
$D(X,Z)=3\,\mathrm{dev}(X):\mathrm{dev}(Z)$.

| Output positions | Values |
| --- | --- |
| 1–3 | $3\,\mathrm{tr}(A)$, $6J_2(A)$, $27J_3(A)$ |
| 4–5 | Inclusive von Mises and Tresca admissibility, each 0 or 1 |
| 6–8 | $D(A,B)$, $D(A,C)$, $D(A-B,C)$ |
| 9–10 | Signs of outputs 7 and 8, each in $\{-1,0,1\}$ |

For a returned stress $A$, comparator $B$ and plastic increment $C$, the
last two signs test work and the supporting-plane inequality. The table
includes 48 associated flows, a tilted flow and all nine sign pairs.

The [integer oracle](python/batches.py) checks Tresca using seven principal
minors of a commutator Gram matrix. The C kernels use a spectral cubic.
Runtime CPU detection selects AVX-512F, AVX2 or scalar and checks every
available path against the oracle. The scalar kernel uses trace subtraction.
Both vector widths specialize one cyclic-difference kernel.

Each check rejects 4,992 rational field changes, 11 coefficient faults and
62 corrupt input streams. Each native path also tests 19 changed inputs and
110 one-bit result faults. Eight prefix lengths cover all vector remainders
and guard the untouched output suffix.

Timing reports median nanoseconds per row over nine samples of 256 full
batches per path. The order rotates each sample. Parsing, warmup and result
checks sit outside the timed region. Scalar auto-vectorization is disabled.
Speedups are ratios of observed medians on the current host.

## License

[Apache-2.0](LICENSE)
